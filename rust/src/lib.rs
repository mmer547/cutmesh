//! Fast geometry queries for cutmesh: closest point / inside test / signed distance on
//! a triangulated surface, and closest point on a set of segments (feature edges).
//!
//! Each query runs over the points in parallel (rayon) with the GIL released.  The
//! results reproduce the Python implementation in cutmesh/geometry.py:
//! - `inside` uses the same +x ray parity, perturbation and hit test (identical bits),
//! - `closest` is exact (branch and bound on a BVH), the same closest point formula.

use numpy::{IntoPyArray, PyArray1, PyArray2, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2, PyReadonlyArray3};
use pyo3::prelude::*;
use rayon::prelude::*;

mod cut;
mod dcut;
mod merge;
mod layers;
mod octree;
mod wallmerge;
mod contact;
mod sortutil;
mod csr;
mod faceops;
mod featclip;
mod fhook;
mod quality;
mod sampling;
mod centroids;
mod cylinder;
mod nearest;
mod ptcache;

pub(crate) type V3 = [f64; 3];

#[inline]
pub(crate) fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
#[inline]
pub(crate) fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline]
fn axpy(a: V3, s: f64, b: V3) -> V3 {
    [a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]]
}
#[inline]
fn dist2(a: V3, b: V3) -> f64 {
    let d = sub(a, b);
    dot(d, d)
}

// ------------------------------------------------------------------------- BVH
#[derive(Clone, Copy)]
struct Node {
    lo: V3,
    hi: V3,
    // leaf: count > 0, prims[start..start+count]; inner: children start, start+1... (left, right)
    start: u32,
    count: u32,
    right: u32,
}

struct Bvh {
    nodes: Vec<Node>,
    prims: Vec<u32>,
}

const LEAF: usize = 4;

impl Bvh {
    fn build(lo: &[V3], hi: &[V3]) -> Bvh {
        let n = lo.len();
        let cen: Vec<V3> = (0..n)
            .map(|i| [0.5 * (lo[i][0] + hi[i][0]), 0.5 * (lo[i][1] + hi[i][1]), 0.5 * (lo[i][2] + hi[i][2])])
            .collect();
        let mut prims: Vec<u32> = (0..n as u32).collect();
        let mut nodes = Vec::with_capacity(2 * n / LEAF + 1);
        if n > 0 {
            Self::split(&mut nodes, &mut prims, 0, n, lo, hi, &cen);
        }
        Bvh { nodes, prims }
    }

    fn split(nodes: &mut Vec<Node>, prims: &mut [u32], s: usize, e: usize, lo: &[V3], hi: &[V3], cen: &[V3]) -> usize {
        let mut blo = [f64::INFINITY; 3];
        let mut bhi = [f64::NEG_INFINITY; 3];
        let mut clo = [f64::INFINITY; 3];
        let mut chi = [f64::NEG_INFINITY; 3];
        for &p in &prims[s..e] {
            let p = p as usize;
            for k in 0..3 {
                blo[k] = blo[k].min(lo[p][k]);
                bhi[k] = bhi[k].max(hi[p][k]);
                clo[k] = clo[k].min(cen[p][k]);
                chi[k] = chi[k].max(cen[p][k]);
            }
        }
        let id = nodes.len();
        nodes.push(Node { lo: blo, hi: bhi, start: s as u32, count: (e - s) as u32, right: 0 });
        let ext = [chi[0] - clo[0], chi[1] - clo[1], chi[2] - clo[2]];
        let ax = if ext[0] >= ext[1] && ext[0] >= ext[2] { 0 } else if ext[1] >= ext[2] { 1 } else { 2 };
        if e - s <= LEAF || ext[ax] <= 0.0 {
            return id;
        }
        let m = (s + e) / 2;
        prims[s..e].select_nth_unstable_by(m - s, |a, b| {
            cen[*a as usize][ax].partial_cmp(&cen[*b as usize][ax]).unwrap()
        });
        Self::split(nodes, prims, s, m, lo, hi, cen);
        let r = Self::split(nodes, prims, m, e, lo, hi, cen);
        nodes[id].count = 0;
        nodes[id].start = (id + 1) as u32;
        nodes[id].right = r as u32;
        id
    }

    /// closest primitive: f(prim) -> (distance^2, closest point)
    fn closest<F: Fn(usize) -> (f64, V3)>(&self, p: V3, f: F) -> (f64, V3, usize) {
        let mut best = (f64::INFINITY, [0.0; 3], 0usize);
        if self.nodes.is_empty() {
            return best;
        }
        let mut stack: Stk<(u32, f64)> = Stk::new();
        stack.push((0, box_d2(&self.nodes[0], p)));
        while let Some((ni, bd)) = stack.pop() {
            if bd >= best.0 {
                continue;
            }
            let nd = &self.nodes[ni as usize];
            if nd.count > 0 {
                for &q in &self.prims[nd.start as usize..(nd.start + nd.count) as usize] {
                    let (d2, cp) = f(q as usize);
                    if d2 < best.0 {
                        best = (d2, cp, q as usize);
                    }
                }
            } else {
                let (a, b) = (nd.start, nd.right);
                let (da, db) = (box_d2(&self.nodes[a as usize], p), box_d2(&self.nodes[b as usize], p));
                // nearer child popped first
                if da <= db {
                    stack.push((b, db));
                    stack.push((a, da));
                } else {
                    stack.push((a, da));
                    stack.push((b, db));
                }
            }
        }
        best
    }
}

impl Bvh {
    /// squared distance to the closest primitive if below r2 (else infinity): closest()
    /// with r2 as the first bound, so the nodes farther than that are never opened
    fn closest_below<F: Fn(usize) -> f64>(&self, p: V3, r2: f64, f: F) -> f64 {
        let mut best = r2;
        let mut found = false;
        if self.nodes.is_empty() {
            return f64::INFINITY;
        }
        let mut stack: Stk<(u32, f64)> = Stk::new();
        stack.push((0, box_d2(&self.nodes[0], p)));
        while let Some((ni, bd)) = stack.pop() {
            if bd >= best {
                continue;
            }
            let nd = &self.nodes[ni as usize];
            if nd.count > 0 {
                for &q in &self.prims[nd.start as usize..(nd.start + nd.count) as usize] {
                    let d2 = f(q as usize);
                    if d2 < best {
                        best = d2;
                        found = true;
                    }
                }
            } else {
                let (a, b) = (nd.start, nd.right);
                let (da, db) = (box_d2(&self.nodes[a as usize], p), box_d2(&self.nodes[b as usize], p));
                if da <= db {
                    stack.push((b, db));
                    stack.push((a, da));
                } else {
                    stack.push((a, da));
                    stack.push((b, db));
                }
            }
        }
        if found { best } else { f64::INFINITY }
    }
}

/// a LIFO stack for tree traversals: 64 entries inline (no allocation per query), the
/// rest (deeper trees) in a vector
pub(crate) struct Stk<T: Copy> {
    a: [std::mem::MaybeUninit<T>; 64],
    n: usize,
    spill: Vec<T>,
}

impl<T: Copy> Stk<T> {
    #[inline]
    pub(crate) fn new() -> Self {
        Stk { a: [std::mem::MaybeUninit::uninit(); 64], n: 0, spill: Vec::new() }
    }
    #[inline]
    pub(crate) fn push(&mut self, x: T) {
        if self.n < 64 {
            self.a[self.n] = std::mem::MaybeUninit::new(x);
            self.n += 1;
        } else {
            self.spill.push(x);
        }
    }
    #[inline]
    pub(crate) fn pop(&mut self) -> Option<T> {
        if let Some(x) = self.spill.pop() {
            return Some(x);
        }
        if self.n == 0 {
            return None;
        }
        self.n -= 1;
        // entries below n were written by push
        Some(unsafe { self.a[self.n].assume_init() })
    }
}

impl Bvh {
    /// primitives whose centre (given by `centre`) lies within r of p, ascending
    fn within<F: Fn(usize) -> V3>(&self, p: V3, r: f64, centre: F, out: &mut Vec<usize>) {
        if self.nodes.is_empty() {
            return;
        }
        let r2 = r * r;
        let mut stack: Stk<u32> = Stk::new();
        stack.push(0);
        while let Some(ni) = stack.pop() {
            let n = &self.nodes[ni as usize];
            if box_d2(n, p) > r2 {
                continue;
            }
            if n.count > 0 {
                for &q in &self.prims[n.start as usize..(n.start + n.count) as usize] {
                    if dist2(centre(q as usize), p) <= r2 {
                        out.push(q as usize);
                    }
                }
            } else {
                stack.push(n.start);
                stack.push(n.right);
            }
        }
        out.sort_unstable();
    }
}

#[inline]
fn box_d2(n: &Node, p: V3) -> f64 {
    let mut d = 0.0;
    for k in 0..3 {
        let v = if p[k] < n.lo[k] { n.lo[k] - p[k] } else if p[k] > n.hi[k] { p[k] - n.hi[k] } else { 0.0 };
        d += v * v;
    }
    d
}

// ------------------------------------------------------------------------- primitives
/// closest point on triangle abc (Ericson, Real-Time Collision Detection 5.1.5),
/// same case order as closest_point_triangles() in geometry.py
fn closest_tri(p: V3, a: V3, b: V3, c: V3) -> V3 {
    let ab = sub(b, a);
    let ac = sub(c, a);
    let ap = sub(p, a);
    let d1 = dot(ab, ap);
    let d2 = dot(ac, ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return a;
    }
    let bp = sub(p, b);
    let d3 = dot(ab, bp);
    let d4 = dot(ac, bp);
    if d3 >= 0.0 && d4 <= d3 {
        return b;
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let den = d1 - d3;
        let t = d1 / if den != 0.0 { den } else { 1.0 };
        return axpy(a, t, ab);
    }
    let cp = sub(p, c);
    let d5 = dot(ab, cp);
    let d6 = dot(ac, cp);
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let den = d2 - d6;
        let t = d2 / if den != 0.0 { den } else { 1.0 };
        return axpy(a, t, ac);
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let e = (d4 - d3) + (d5 - d6);
        let t = (d4 - d3) / if e != 0.0 { e } else { 1.0 };
        return axpy(b, t, sub(c, b));
    }
    let den = va + vb + vc;
    let den = if den.abs() > 0.0 { den } else { 1.0 };
    let v = vb / den;
    let w = vc / den;
    axpy(axpy(a, v, ab), w, ac)
}

fn closest_seg(p: V3, a: V3, b: V3) -> V3 {
    let ab = sub(b, a);
    let l2 = dot(ab, ab);
    let t = (dot(sub(p, a), ab) / l2.max(1e-300)).clamp(0.0, 1.0);
    axpy(a, t, ab)
}

#[inline]
fn cr(u: V3, v: V3, w: V3) -> f64 {
    // 2D cross in (y, z) of (v - u) x (w - u), as in Surface.inside()
    (v[1] - u[1]) * (w[2] - u[2]) - (v[2] - u[2]) * (w[1] - u[1])
}


/// parameter t in [0, 1] where segment p + t (q - p) crosses triangle abc (Moller-Trumbore)
fn seg_tri(p: V3, d: V3, a: V3, b: V3, c: V3) -> Option<f64> {
    let e1 = sub(b, a);
    let e2 = sub(c, a);
    let pv = cross(d, e2);
    let det = dot(e1, pv);
    if det.abs() < 1e-300 {
        return None;
    }
    let inv = 1.0 / det;
    let tv = sub(p, a);
    // small tolerances: crossings through an edge or at a segment end (a wall on a
    // vertex plane of the mesh) must not slip between triangles or off the segment;
    // the caller merges repeated crossings
    const TOL: f64 = 1e-9;
    let u = dot(tv, pv) * inv;
    if !(-TOL..=1.0 + TOL).contains(&u) {
        return None;
    }
    let qv = cross(tv, e1);
    let v = dot(d, qv) * inv;
    if v < -TOL || u + v > 1.0 + TOL {
        return None;
    }
    let t = dot(e2, qv) * inv;
    if (-TOL..=1.0 + TOL).contains(&t) { Some(t.clamp(0.0, 1.0)) } else { None }
}

/// segment p -> p + d against a box grown by tol (slab test); the tolerance keeps
/// segments running along a face of the box (a wall on a mesh plane) from slipping out
fn seg_box(p: V3, d: V3, n: &Node, tol: f64) -> bool {
    let (mut t0, mut t1) = (0.0f64, 1.0f64);
    for k in 0..3 {
        let (lo, hi) = (n.lo[k] - tol, n.hi[k] + tol);
        if d[k].abs() < 1e-300 {
            if p[k] < lo || p[k] > hi {
                return false;
            }
        } else {
            let inv = 1.0 / d[k];
            let (mut a, mut b) = ((lo - p[k]) * inv, (hi - p[k]) * inv);
            if a > b {
                std::mem::swap(&mut a, &mut b);
            }
            t0 = t0.max(a);
            t1 = t1.min(b);
            if t0 > t1 {
                return false;
            }
        }
    }
    true
}

// ------------------------------------------------------------------------- helpers
pub(crate) fn points(p: &PyReadonlyArray2<f64>) -> PyResult<Vec<V3>> {
    let a = p.as_array();
    if a.ncols() != 3 {
        return Err(pyo3::exceptions::PyValueError::new_err("points must have shape (n, 3)"));
    }
    if numpy::PyUntypedArrayMethods::is_c_contiguous(&**p) {
        // rows of three in memory order: one copy (a Fortran-ordered array is not)
        return Ok(p.as_slice()?.as_chunks::<3>().0.to_vec());
    }
    Ok(a.outer_iter().map(|r| [r[0], r[1], r[2]]).collect())
}

/// the rows of an (n, 3) array: borrowed when C-contiguous (no copy), else copied
pub(crate) fn points_ref<'a>(p: &'a PyReadonlyArray2<f64>) -> PyResult<std::borrow::Cow<'a, [V3]>> {
    if p.as_array().ncols() == 3 && numpy::PyUntypedArrayMethods::is_c_contiguous(&**p) {
        return Ok(std::borrow::Cow::Borrowed(p.as_slice()?.as_chunks::<3>().0));
    }
    Ok(std::borrow::Cow::Owned(points(p)?))
}

pub(crate) fn vec3_array<'py>(py: Python<'py>, v: Vec<V3>) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let n = v.len();
    // [f64; 3] rows are laid out as 3n floats: reinterpret, no copy
    let mut v = std::mem::ManuallyDrop::new(v);
    let flat: Vec<f64> = unsafe { Vec::from_raw_parts(v.as_mut_ptr() as *mut f64, 3 * n, 3 * v.capacity()) };
    flat.into_pyarray(py).reshape([n, 3])
}

// ------------------------------------------------------------------------- TriMesh
/// Triangulated closed surface: TriMesh(tris[n, 3, 3])
#[pyclass(frozen)]
struct TriMesh {
    t: Vec<[V3; 3]>,
    bvh: Bvh,
    pert: V3,
    tol: f64,
    yz: YzGrid,
    /// the sides by a flood fill from a point (cutmesh/flood.py), once set_flood is called
    flood: std::sync::OnceLock<Flood>,
}

/// FloodSign of cutmesh/flood.py: the leaves of its octree by level and key, and their
/// states (0 blocked: near the surface, 1 inside, 2 outside)
struct Flood {
    o: V3,
    hk: f64,
    n: [i64; 3],
    k: u32,
    maps: Vec<cut::FxMap<i64, u32>>,
    lev: Vec<u8>,
    state: Vec<u8>,
    orient: i8,
    exclusive: bool,
}

const FLOOD_STEPS: usize = 4;

/// exclusive: the diagonals too, 12 along the edges of a cube then 8 to its corners
/// (flood._DIAG, the same order)
static FLOOD_DIAG: std::sync::LazyLock<Vec<V3>> = std::sync::LazyLock::new(|| {
    let mut v: Vec<[f64; 3]> = Vec::new();
    for want in [2, 3] {
        for a in [-1.0f64, 0.0, 1.0] {
            for b in [-1.0f64, 0.0, 1.0] {
                for c in [-1.0f64, 0.0, 1.0] {
                    let n = (a != 0.0) as i32 + (b != 0.0) as i32 + (c != 0.0) as i32;
                    if n == want {
                        let l = (a * a + b * b + c * c).sqrt();
                        v.push([a / l, b / l, c / l]);
                    }
                }
            }
        }
    }
    v
});
const FLOOD_DEGENERATE: f64 = 1e-7;
const FLOOD_ON_SURFACE: f64 = 1e-8;

impl Flood {
    /// the leaf holding p (FloodSign.locate)
    fn locate(&self, p: V3) -> Option<u32> {
        let kk = self.k;
        let mut q = [0i64; 3];
        for a in 0..3 {
            let f = ((p[a] - self.o[a]) / self.hk).floor();
            let nk = (self.n[a] << kk) as f64;
            if !(f >= 0.0 && f < nk) {
                return None;
            }
            q[a] = f as i64;
        }
        for c in (0..=kk).rev() {
            let s = kk - c;
            let (q0, q1, q2) = (q[0] >> s, q[1] >> s, q[2] >> s);
            let key = (q0 * (self.n[1] << c) + q1) * (self.n[2] << c) + q2;
            if let Some(&i) = self.maps[c as usize].get(&key) {
                return Some(i);
            }
        }
        None
    }

    fn state_at(&self, p: V3) -> u8 {
        match self.locate(p) {
            Some(i) => self.state[i as usize],
            None => 2,
        }
    }
}

/// the BVH's leaves by their (y, z) boxes on a grid: the leaves a +x ray from q can
/// reach are those of q's cell whose box passes the BVH's own test (an ancestor's box
/// contains its leaves' boxes, so the BVH tests exactly those leaves).  Not built
/// (n = [0, 0]: inside() walks the BVH) where the leaves overlap so much in (y, z) that
/// the registrations would exceed 64 per leaf or per cell (e.g. many solids in a row
/// along x).
struct YzGrid {
    o: [f64; 2],
    cs: [f64; 2],
    n: [usize; 2],
    start: Vec<u32>,
    leaves: Vec<u32>,
}

impl YzGrid {
    fn build(nodes: &[Node]) -> YzGrid {
        let leaf: Vec<u32> = (0..nodes.len() as u32).filter(|&i| nodes[i as usize].count > 0).collect();
        let mut lo = [f64::INFINITY; 2];
        let mut hi = [f64::NEG_INFINITY; 2];
        for &l in &leaf {
            let nd = &nodes[l as usize];
            for k in 0..2 {
                lo[k] = lo[k].min(nd.lo[k + 1]);
                hi[k] = hi[k].max(nd.hi[k + 1]);
            }
        }
        // cells per axis: about two per leaf on a side, halved while the registrations
        // (counted before anything is allocated) exceed 64 per leaf; no grid when even a
        // coarse one would, or when its cells hold more than 64 leaves on average (leaves
        // overlapping in (y, z), e.g. solids in a row along x)
        let grid = |m: usize| {
            let (mut o, mut cs, mut n) = (lo, [1.0f64; 2], [1usize; 2]);
            for k in 0..2 {
                let e = hi[k] - lo[k];
                if e.is_finite() && e > 0.0 {
                    n[k] = m.min(4096);
                    cs[k] = e / n[k] as f64;
                } else {
                    o[k] = if lo[k].is_finite() { lo[k] } else { 0.0 };
                }
            }
            YzGrid { o, cs, n, start: Vec::new(), leaves: Vec::new() }
        };
        let range = |g: &YzGrid, nd: &Node| {
            let (a0, a1) = (g.idx(0, nd.lo[1]), g.idx(0, nd.hi[1]));
            let (b0, b1) = (g.idx(1, nd.lo[2]), g.idx(1, nd.hi[2]));
            (a0, a1, b0, b1)
        };
        let total = |g: &YzGrid| -> u64 {
            leaf.iter()
                .map(|&l| {
                    let (a0, a1, b0, b1) = range(g, &nodes[l as usize]);
                    ((a1 - a0 + 1) * (b1 - b0 + 1)) as u64
                })
                .sum()
        };
        let mut m = ((leaf.len() as f64).sqrt() * 2.0).ceil().max(1.0) as usize;
        let g = loop {
            let g = grid(m);
            if leaf.is_empty() || m < 4 {
                return YzGrid { n: [0, 0], ..g };
            }
            let (t, cells) = (total(&g), (g.n[0] * g.n[1]) as u64);
            if t <= 64 * leaf.len() as u64 {
                if t <= 64 * cells {
                    break g;
                }
                // fits, but a cell holds too many leaves to beat the BVH: coarser will not help
                return YzGrid { n: [0, 0], ..g };
            }
            m /= 2;
        };
        let n = g.n;
        let range = |nd: &Node| range(&g, nd);
        let mut cnt = vec![0u32; n[0] * n[1] + 1];
        for &l in &leaf {
            let (a0, a1, b0, b1) = range(&nodes[l as usize]);
            for a in a0..=a1 {
                for b in b0..=b1 {
                    cnt[a * n[1] + b + 1] += 1;
                }
            }
        }
        for c in 0..n[0] * n[1] {
            cnt[c + 1] += cnt[c];
        }
        let mut fill = cnt.clone();
        let mut leaves = vec![0u32; cnt[n[0] * n[1]] as usize];
        for &l in &leaf {
            let (a0, a1, b0, b1) = range(&nodes[l as usize]);
            for a in a0..=a1 {
                for b in b0..=b1 {
                    let c = a * n[1] + b;
                    leaves[fill[c] as usize] = l;
                    fill[c] += 1;
                }
            }
        }
        YzGrid { start: cnt, leaves, ..g }
    }

    /// the cell along axis k (0: y, 1: z) of coordinate x, clamped (monotonic in x, so
    /// a box holding x is registered in x's cell)
    #[inline]
    fn idx(&self, k: usize, x: f64) -> usize {
        let f = ((x - self.o[k]) / self.cs[k]).floor();
        if f.is_nan() || f < 0.0 { 0 } else { (f as usize).min(self.n[k] - 1) }
    }
}

impl TriMesh {
    /// the triangles within distance rad of q (sorted ids)
    pub(crate) fn near_one(&self, q: V3, rad: f64) -> Vec<i64> {
        let mut out: Vec<i64> = Vec::new();
        if self.bvh.nodes.is_empty() || !(rad >= 0.0) {
            return out;
        }
        let r2 = rad * rad;
        let mut stack: Stk<u32> = Stk::new();
        stack.push(0);
        while let Some(ni) = stack.pop() {
            let n = &self.bvh.nodes[ni as usize];
            if box_d2(n, q) > r2 {
                continue;
            }
            if n.count > 0 {
                for &i in &self.bvh.prims[n.start as usize..(n.start + n.count) as usize] {
                    let [a, b, c] = self.t[i as usize];
                    if dist2(closest_tri(q, a, b, c), q) <= r2 {
                        out.push(i as i64);
                    }
                }
            } else {
                stack.push(n.start);
                stack.push(n.right);
            }
        }
        out.sort_unstable();
        out
    }

    /// diagnose.through_wall's test of one line a -> b: its samples outside, the closest
    /// triangles at the first and the last of them, opposite normals -> the midpoint
    /// the cell-centre -> face-centre lines through a wall (through_wall_cells): their
    /// midpoints and lengths
    #[allow(clippy::too_many_arguments)]
    fn wall_lines_of_cells(&self, cc: &[V3], ff: &[V3], ow: &[i64], nb: &[i64], fr: &[f64], nrm: &[V3],
                           samples: usize, cos_opposite: f64) -> Vec<(V3, f64, usize)> {
        let ts: Vec<f64> = (0..samples).map(|k| (k as f64 + 0.5) / samples as f64).collect();
        let res: Vec<Option<(V3, f64, usize)>> = (0..ow.len() + nb.len())
            .into_par_iter()
            .filter_map(|i| {
                let (cell, f) = if i < ow.len() { (ow[i] as usize, i) } else { (nb[i - ow.len()] as usize, i - ow.len()) };
                let (a, b) = (cc[cell], ff[f]);
                let d = sub(b, a);
                let full = ((d[0] * d[0] + d[1] * d[1]) + d[2] * d[2]).sqrt();
                if full >= fr[cell] { Some(self.wall_line(a, b, &ts, nrm, cos_opposite).map(|m| (m, full, i))) } else { None }
            })
            .collect();
        res.into_iter().flatten().collect()
    }

    /// the midpoint of the line a -> b if it runs through a wall: the normals at its first and
    /// last sample in the solid opposite, or a wall crossed between two samples
    fn wall_line(&self, a: V3, b: V3, ts: &[f64], nrm: &[V3], cos_opposite: f64) -> Option<V3> {
        if self.wall_sampled(a, b, ts, nrm, cos_opposite) || self.wall_crossed(a, b, nrm, cos_opposite) {
            Some([0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])])
        } else {
            None
        }
    }

    /// a -> b enters the solid and leaves it at the next crossing, the normals opposite: a wall
    /// however thin (one thinner than the distance of the samples falls between them)
    fn wall_crossed(&self, a: V3, b: V3, nrm: &[V3], cos_opposite: f64) -> bool {
        let d = sub(b, a);
        let mut hits: Vec<(f64, i64)> = Vec::new();
        self.visit_segment_hits(a, d, |t, i| hits.push((t, i)));
        if hits.len() < 2 {
            return false;
        }
        hits.sort_by(|x, y| x.partial_cmp(y).unwrap());
        let dot = |u: V3, v: V3| (u[0] * v[0] + u[2] * v[2]) + u[1] * v[1];
        // the last crossing into the solid (the crossings of the triangles sharing an edge or a
        // vertex are at one point; outward normals)
        let mut enter: Option<(f64, V3)> = None;
        for &(t, i) in &hits {
            let n = nrm[i as usize];
            if dot(n, d) > 0.0 {
                enter = Some((t, n));
            } else if let Some((t0, n0)) = enter {
                if t - t0 > 1e-9 {
                    if dot(n0, n) < cos_opposite {
                        return true;
                    }
                    enter = None;
                }
            }
        }
        false
    }

    fn wall_sampled(&self, a: V3, b: V3, ts: &[f64], nrm: &[V3], cos_opposite: f64) -> bool {
        let samples = ts.len();
        let d = sub(b, a);
        let q = |t: f64| [a[0] + t * d[0], a[1] + t * d[1], a[2] + t * d[2]];
        let Some(first) = ts.iter().position(|&t| !self.inside_one(q(t))) else { return false };
        let last = (first..samples).rev().find(|&k| !self.inside_one(q(ts[k]))).unwrap_or(first);
        let t1 = self.closest_one(q(ts[first])).2;
        let t2 = self.closest_one(q(ts[last])).2;
        let (n1, n2) = (nrm[t1], nrm[t2]);
        let c = (n1[0] * n2[0] + n1[2] * n2[2]) + n1[1] * n2[1]; // np.einsum order
        c < cos_opposite
    }

    /// signed distance of one point (negative inside), as sdf()
    pub(crate) fn sdf_one(&self, q: V3) -> f64 {
        let d = self.closest_one(q).0.sqrt();
        if self.inside_one(q) { -d } else { d }
    }

    fn closest_one(&self, p: V3) -> (f64, V3, usize) {
        self.bvh.closest(p, |i| {
            let [a, b, c] = self.t[i];
            let q = closest_tri(p, a, b, c);
            (dist2(p, q), q)
        })
    }

    fn visit_segment_hits(&self, p: V3, d: V3, mut hit: impl FnMut(f64, i64)) {
        if self.bvh.nodes.is_empty() {
            return;
        }
        let mut stack: Stk<u32> = Stk::new();
        stack.push(0);
        while let Some(ni) = stack.pop() {
            let n = &self.bvh.nodes[ni as usize];
            if !seg_box(p, d, n, self.tol) {
                continue;
            }
            if n.count > 0 {
                for &i in &self.bvh.prims[n.start as usize..(n.start + n.count) as usize] {
                    let [ta, tb, tc] = self.t[i as usize];
                    if let Some(t) = seg_tri(p, d, ta, tb, tc) {
                        hit(t, i as i64);
                    }
                }
            } else {
                stack.push(n.start);
                stack.push(n.right);
            }
        }
    }

    fn inside_one(&self, p: V3) -> bool {
        if let Some(f) = self.flood.get() {
            return self.flood_inside(f, p);
        }
        self.parity_inside(p)
    }

    /// FloodSign.inside of one point: the label of its leaf, or (near the surface) of a free
    /// leaf a few cells away, flipped by the crossings on the way
    fn flood_inside(&self, f: &Flood, p: V3) -> bool {
        let leaf = match f.locate(p) {
            Some(i) => i as usize,
            None => return false,
        };
        match f.state[leaf] {
            1 => return true,
            2 => return false,
            _ => {}
        }
        // moved as the parity moves it; a point on the surface takes the parity's side
        // (FloodSign.inside)
        let q = [p[0] + self.pert[0], p[1] + self.pert[1], p[2] + self.pert[2]];
        let (_, cp, ti) = self.closest_one(q);
        let u = sub(q, cp);
        let nu = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
        let s = f.hk * (1u64 << (f.k - f.lev[leaf] as u32)) as f64;
        if nu <= FLOOD_ON_SURFACE * s && !f.exclusive {
            return self.parity_inside(p);
        }
        let nn = nu.max(1e-300);
        let du = [u[0] / nn, u[1] / nn, u[2] / nn];
        let mut dirs: Vec<V3> = vec![du, [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, -1.0, 0.0],
                                     [0.0, 0.0, 1.0], [0.0, 0.0, -1.0]];
        if f.exclusive {
            dirs.extend_from_slice(&FLOOD_DIAG[..]);
        }
        // near a closed hole (state 3) every direction, else the first with a side (exclusive:
        // the first without a crossing; FloodSign.inside)
        let hole = f.state[leaf] == 3;
        let (mut first, mut n_in, mut n_out, mut z_in, mut z_out) = (None, 0, 0, 0, 0);
        for d in dirs.iter() {
            for k in 1..=FLOOD_STEPS {
                let ks = k as f64 * s;
                let r = [q[0] + d[0] * ks, q[1] + d[1] * ks, q[2] + d[2] * ks];
                let st = f.state_at(r);
                if st != 1 && st != 2 {
                    continue;
                }
                if let Some(cnt) = self.crossing_count(q, r) {
                    let side = (st == 1) != (cnt % 2 == 1);
                    if !hole && (!f.exclusive || cnt == 0) {
                        return side;
                    }
                    first.get_or_insert(side);
                    if side { n_in += 1 } else { n_out += 1 }
                    if cnt == 0 {
                        if side { z_in += 1 } else { z_out += 1 }
                    }
                    break;
                }
            }
        }
        if hole && f.exclusive && first.is_some() {
            // the side most ways without a crossing take (else most ways); a tie outside
            return if z_in + z_out > 0 { z_in > z_out } else { n_in > n_out };
        }
        if hole && !f.exclusive && f.orient != 0 && (first.is_none() || (n_in > 0 && n_out > 0)) {
            // the ways disagree (one went through the hole): the side of the closest
            // triangle's plane (FloodSign.inside)
            let [a, b, c] = self.t[ti];
            let nrm = cross(sub(b, a), sub(c, a));
            return (f.orient as f64) * dot(u, nrm) < 0.0;
        }
        match first {
            Some(v) => v,
            None => self.parity_inside(p),
        }
    }

    /// number of crossings of the segment a -> b; None if it passes through an edge or a
    /// corner of a triangle (FloodSign._crossings)
    fn crossing_count(&self, a: V3, b: V3) -> Option<u32> {
        let d = sub(b, a);
        let mut cnt = 0u32;
        let mut bad = false;
        self.visit_segment_hits(a, d, |t, i| {
            cnt += 1;
            let [t0, t1, t2] = self.t[i as usize];
            let x = [a[0] + t * d[0], a[1] + t * d[1], a[2] + t * d[2]];
            let v0 = sub(t1, t0);
            let v1 = sub(t2, t0);
            let w = sub(x, t0);
            let d00 = dot(v0, v0);
            let d01 = dot(v0, v1);
            let d11 = dot(v1, v1);
            let d20 = dot(w, v0);
            let d21 = dot(w, v1);
            let den = d00 * d11 - d01 * d01;
            let den = if den != 0.0 { den } else { 1.0 };
            let bv = (d11 * d20 - d01 * d21) / den;
            let bw = (d00 * d21 - d01 * d20) / den;
            if bv.min(bw).min(1.0 - bv - bw) < FLOOD_DEGENERATE {
                bad = true;
            }
        });
        if bad { None } else { Some(cnt) }
    }

    /// parity of +x ray crossings (the side without a flood)
    fn parity_inside(&self, p: V3) -> bool {
        if self.yz.n[0] == 0 {
            return self.inside_one_bvh(p); // no grid (leaves overlapping too much)
        }
        let q = [p[0] + self.pert[0], p[1] + self.pert[1], p[2] + self.pert[2]];
        let mut parity = false;
        if self.bvh.nodes.is_empty() {
            return false;
        }
        let g = &self.yz;
        let c = g.idx(0, q[1]) * g.n[1] + g.idx(1, q[2]);
        for &ni in &g.leaves[g.start[c] as usize..g.start[c + 1] as usize] {
            let n = &self.bvh.nodes[ni as usize];
            if q[1] < n.lo[1] || q[1] > n.hi[1] || q[2] < n.lo[2] || q[2] > n.hi[2] || n.hi[0] < q[0] {
                continue;
            }
            for &i in &self.bvh.prims[n.start as usize..(n.start + n.count) as usize] {
                let [a, b, c] = self.t[i as usize];
                let w0 = cr(a, b, q);
                let w1 = cr(b, c, q);
                let w2 = cr(c, a, q);
                let hit = (w0 > 0.0 && w1 > 0.0 && w2 > 0.0) || (w0 < 0.0 && w1 < 0.0 && w2 < 0.0);
                if hit {
                    let sw = w0 + w1 + w2;
                    let sw = if sw != 0.0 { sw } else { 1.0 };
                    let x = (w1 * a[0] + w2 * b[0] + w0 * c[0]) / sw;
                    if x > q[0] {
                        parity = !parity;
                    }
                }
            }
        }
        parity
    }

    /// inside_one by the BVH traversal (the reference for the grid)
    fn inside_one_bvh(&self, p: V3) -> bool {
        let q = [p[0] + self.pert[0], p[1] + self.pert[1], p[2] + self.pert[2]];
        let mut parity = false;
        if self.bvh.nodes.is_empty() {
            return false;
        }
        let mut stack: Stk<u32> = Stk::new();
        stack.push(0);
        while let Some(ni) = stack.pop() {
            let n = &self.bvh.nodes[ni as usize];
            if q[1] < n.lo[1] || q[1] > n.hi[1] || q[2] < n.lo[2] || q[2] > n.hi[2] || n.hi[0] < q[0] {
                continue;
            }
            if n.count > 0 {
                for &i in &self.bvh.prims[n.start as usize..(n.start + n.count) as usize] {
                    let [a, b, c] = self.t[i as usize];
                    let w0 = cr(a, b, q);
                    let w1 = cr(b, c, q);
                    let w2 = cr(c, a, q);
                    let hit = (w0 > 0.0 && w1 > 0.0 && w2 > 0.0) || (w0 < 0.0 && w1 < 0.0 && w2 < 0.0);
                    if hit {
                        let sw = w0 + w1 + w2;
                        let sw = if sw != 0.0 { sw } else { 1.0 };
                        let x = (w1 * a[0] + w2 * b[0] + w0 * c[0]) / sw;
                        if x > q[0] {
                            parity = !parity;
                        }
                    }
                }
            } else {
                stack.push(n.start);
                stack.push(n.right);
            }
        }
        parity
    }
}

#[pymethods]
impl TriMesh {
    #[new]
    fn new(tris: PyReadonlyArray3<f64>) -> PyResult<Self> {
        let a = tris.as_array();
        if a.shape()[1] != 3 || a.shape()[2] != 3 {
            return Err(pyo3::exceptions::PyValueError::new_err("tris must have shape (n, 3, 3)"));
        }
        let t: Vec<[V3; 3]> = a
            .outer_iter()
            .map(|m| [[m[[0, 0]], m[[0, 1]], m[[0, 2]]], [m[[1, 0]], m[[1, 1]], m[[1, 2]]], [m[[2, 0]], m[[2, 1]], m[[2, 2]]]])
            .collect();
        let mut lo = Vec::with_capacity(t.len());
        let mut hi = Vec::with_capacity(t.len());
        let mut blo = [f64::INFINITY; 3];
        let mut bhi = [f64::NEG_INFINITY; 3];
        for tri in &t {
            let mut l = [f64::INFINITY; 3];
            let mut h = [f64::NEG_INFINITY; 3];
            for v in tri {
                for k in 0..3 {
                    l[k] = l[k].min(v[k]);
                    h[k] = h[k].max(v[k]);
                }
            }
            for k in 0..3 {
                blo[k] = blo[k].min(l[k]);
                bhi[k] = bhi[k].max(h[k]);
            }
            lo.push(l);
            hi.push(h);
        }
        // the same perturbation of the ray origin as Surface.inside()
        let d = sub(bhi, blo);
        let len = dot(d, d).sqrt();
        let pert = [len * 0.0, len * 3.14159265e-7, len * 2.71828183e-7];
        let bvh = Bvh::build(&lo, &hi);
        let yz = YzGrid::build(&bvh.nodes);
        Ok(TriMesh { t, bvh, pert, tol: 1e-9 * len, yz, flood: std::sync::OnceLock::new() })
    }

    /// Index the centroids of Surface.build_search's longest-edge subdivision; None when
    /// there would be more than max_centres.
    fn centroid_search(&self, py: Python<'_>, spacing: f64, max_centres: usize)
        -> PyResult<Option<centroids::CentroidSearch>> {
        if spacing == 0.0 {
            return Err(pyo3::exceptions::PyValueError::new_err("search spacing must be nonzero"));
        }
        py.detach(|| centroids::CentroidSearch::build(&self.t, spacing, max_centres))
    }

    /// The same vertices, centroids and original triangle IDs as Surface.samples.
    fn samples<'py>(&self, py: Python<'py>, selected: PyReadonlyArray1<'py, i64>, spacing: f64)
        -> PyResult<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray1<i64>>)> {
        let selected = selected.as_array().to_vec();
        if selected.iter().any(|&i| i as usize >= self.t.len()) {
            return Err(pyo3::exceptions::PyValueError::new_err("triangle id out of range"));
        }
        let (p, ids) = py.detach(|| sampling::samples(&self.t, &selected, spacing));
        Ok((vec3_array(py, p)?, ids.into_pyarray(py)))
    }

    /// Centroids of the longest-edge bisection of the selected triangles (every edge <=
    /// spacing), with their triangle ids: the points of
    /// geometry.subdivide_triangles(tris[selected], spacing)[0].mean(1), grouped by triangle
    /// in the order of `selected` (autoGapRefinement)
    fn interior_samples<'py>(&self, py: Python<'py>, selected: PyReadonlyArray1<'py, i64>, spacing: f64)
        -> PyResult<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray1<i64>>)> {
        let selected = selected.as_array().to_vec();
        if selected.iter().any(|&i| i < 0 || i as usize >= self.t.len()) {
            return Err(pyo3::exceptions::PyValueError::new_err("triangle id out of range"));
        }
        if !(spacing > 0.0) {
            return Err(pyo3::exceptions::PyValueError::new_err("sample spacing must be positive"));
        }
        let (p, ids) = py.detach(|| sampling::interior_samples(&self.t, &selected, spacing));
        Ok((vec3_array(py, p)?, ids.into_pyarray(py)))
    }

    /// samples() triangle by triangle, in parallel: the same points and triangle ids in
    /// another order (for callers that use the point set only)
    fn samples_by_triangle<'py>(&self, py: Python<'py>, selected: PyReadonlyArray1<'py, i64>, spacing: f64)
        -> PyResult<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray1<i64>>)> {
        let selected = selected.as_array().to_vec();
        if selected.iter().any(|&i| i < 0 || i as usize >= self.t.len()) {
            return Err(pyo3::exceptions::PyValueError::new_err("triangle id out of range"));
        }
        let (p, ids) = py.detach(|| sampling::samples_by_triangle(&self.t, &selected, spacing));
        Ok((vec3_array(py, p)?, ids.into_pyarray(py)))
    }

    /// (closest points[n, 3], distances[n], triangle ids[n])
    fn closest<'py>(
        &self,
        py: Python<'py>,
        p: PyReadonlyArray2<'py, f64>,
    ) -> PyResult<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<i64>>)> {
        let pts = points(&p)?;
        let res: Vec<(f64, V3, usize)> = py.detach(|| pts.par_iter().map(|&q| self.closest_one(q)).collect());
        let d: Vec<f64> = res.iter().map(|r| r.0.sqrt()).collect();
        let id: Vec<i64> = res.iter().map(|r| r.2 as i64).collect();
        let cp: Vec<V3> = res.into_iter().map(|r| r.1).collect();
        Ok((vec3_array(py, cp)?, d.into_pyarray(py), id.into_pyarray(py)))
    }

    /// mesher's side_width for the points p (cell sizes hk): the nearest surface point cp at
    /// distance d; where d > 0.01 hk (off), the unit direction (p - cp) / d and the first
    /// t * hk of ts where cp + (t hk) dir has inside() != inside_side (else inf).
    /// Returns (off, cp, dir, width) for all the points, as the NumPy code rounds them.
    fn side_width<'py>(
        &self,
        py: Python<'py>,
        p: PyReadonlyArray2<'py, f64>,
        hk: PyReadonlyArray1<'py, f64>,
        ts: Vec<f64>,
        inside_side: bool,
    ) -> PyResult<(Bound<'py, PyArray1<bool>>, Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<f64>>, Bound<'py, PyArray1<f64>>)> {
        let pts = points_ref(&p)?;
        let hk = hk.as_slice()?;
        if hk.len() != pts.len() {
            return Err(pyo3::exceptions::PyValueError::new_err("p and hk differ in length"));
        }
        let res: Vec<(bool, V3, V3, f64)> = py.detach(|| {
            pts.par_iter()
                .zip(hk.par_iter())
                .map(|(&q, &h)| {
                    let (d2, cp, _) = self.closest_one(q);
                    let d = d2.sqrt();
                    if !(d > 0.01 * h) {
                        return (false, cp, [0.0; 3], f64::INFINITY);
                    }
                    let m = if d >= 1e-300 { d } else { 1e-300 };
                    let dir = [(q[0] - cp[0]) / m, (q[1] - cp[1]) / m, (q[2] - cp[2]) / m];
                    let mut w = f64::INFINITY;
                    for &t in &ts {
                        let s = t * h;
                        let x = [cp[0] + s * dir[0], cp[1] + s * dir[1], cp[2] + s * dir[2]];
                        if self.inside_one(x) != inside_side {
                            w = s;
                            break;
                        }
                    }
                    (true, cp, dir, w)
                })
                .collect()
        });
        let off: Vec<bool> = res.iter().map(|r| r.0).collect();
        let w: Vec<f64> = res.iter().map(|r| r.3).collect();
        let cp: Vec<V3> = res.iter().map(|r| r.1).collect();
        let dir: Vec<V3> = res.into_iter().map(|r| r.2).collect();
        Ok((off.into_pyarray(py), vec3_array(py, cp)?, vec3_array(py, dir)?, w.into_pyarray(py)))
    }

    /// whether inside() uses the (y, z) grid (else the BVH traversal)
    fn inside_grid(&self) -> bool {
        self.yz.n[0] > 0
    }

    /// inside() by the BVH traversal instead of the (y, z) grid (for the tests)
    fn inside_bvh<'py>(&self, py: Python<'py>, p: PyReadonlyArray2<'py, f64>) -> PyResult<Bound<'py, PyArray1<bool>>> {
        let pts = points(&p)?;
        let r: Vec<bool> = py.detach(|| pts.par_iter().map(|&q| self.inside_one_bvh(q)).collect());
        Ok(r.into_pyarray(py))
    }

    /// distance_below(p[n, 3], r) -> d[n]: the distance to the surface where it is below
    /// r, infinity elsewhere (a KD-tree query of points on the surface with
    /// distance_upper_bound = r, without the points)
    fn distance_below<'py>(&self, py: Python<'py>, p: PyReadonlyArray2<'py, f64>, r: f64) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let pts = points_ref(&p)?;
        let r2 = r * r;
        let d: Vec<f64> = py.detach(|| {
            pts.par_iter()
                .map(|&q| {
                    self.bvh
                        .closest_below(q, r2, |i| {
                            let [a, b, c] = self.t[i];
                            dist2(q, closest_tri(q, a, b, c))
                        })
                        .sqrt()
                })
                .collect()
        });
        Ok(d.into_pyarray(py))
    }

    /// distance_below_each(p[n, 3], r[n]) -> d[n]: distance_below with a radius per point
    fn distance_below_each<'py>(
        &self,
        py: Python<'py>,
        p: PyReadonlyArray2<'py, f64>,
        r: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let pts = points_ref(&p)?;
        let r = r.as_slice()?;
        if r.len() != pts.len() {
            return Err(pyo3::exceptions::PyValueError::new_err("p and r differ in length"));
        }
        let d: Vec<f64> = py.detach(|| {
            pts.par_iter()
                .zip(r.par_iter())
                .map(|(&q, &ri)| {
                    self.bvh
                        .closest_below(q, ri * ri, |i| {
                            let [a, b, c] = self.t[i];
                            dist2(q, closest_tri(q, a, b, c))
                        })
                        .sqrt()
                })
                .collect()
        });
        Ok(d.into_pyarray(py))
    }

    /// sdf() through a PointCache: points asked before (the same bits) are not computed again
    fn sdf_cached<'py>(
        &self,
        py: Python<'py>,
        p: PyReadonlyArray2<'py, f64>,
        cache: &Bound<'py, ptcache::PointCache>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let pts = points_ref(&p)?;
        let mut c = cache.borrow_mut();
        let map = &mut c.map;
        let r: Vec<f64> = py.detach(|| {
            ptcache::cached_eval(map, &pts, |q| self.sdf_one(q).to_bits()).into_iter().map(f64::from_bits).collect()
        });
        Ok(r.into_pyarray(py))
    }

    /// parity of +x ray crossings: true inside the closed surface
    fn inside<'py>(&self, py: Python<'py>, p: PyReadonlyArray2<'py, f64>) -> PyResult<Bound<'py, PyArray1<bool>>> {
        let pts = points(&p)?;
        let r: Vec<bool> = py.detach(|| pts.par_iter().map(|&q| self.inside_one(q)).collect());
        Ok(r.into_pyarray(py))
    }

    /// set_flood(origin, h0, n, K, ijk[m, 3], lev[m], state[m]): from now on
    /// inside() and everything built on it go by the flood fill (cutmesh/flood.py)
    fn set_flood(&self, origin: [f64; 3], h0: f64, n: [i64; 3], k: u32,
                 ijk: PyReadonlyArray2<'_, i64>, lev: PyReadonlyArray1<'_, i64>,
                 state: PyReadonlyArray1<'_, i8>, orient: i64,
                 exclusive: bool) -> PyResult<()> {
        let ijk = ijk.as_array();
        let lev = lev.as_slice()?;
        let state = state.as_slice()?;
        if ijk.shape()[0] != lev.len() || lev.len() != state.len() || ijk.shape()[1] != 3 || k > 40 {
            return Err(pyo3::exceptions::PyValueError::new_err("set_flood: arrays of different lengths"));
        }
        let mut maps: Vec<cut::FxMap<i64, u32>> = (0..=k).map(|_| cut::FxMap::default()).collect();
        for (i, &l) in lev.iter().enumerate() {
            if l < 0 || l as u32 > k {
                return Err(pyo3::exceptions::PyValueError::new_err("set_flood: level out of range"));
            }
            let c = l as u32;
            let key = (ijk[[i, 0]] * (n[1] << c) + ijk[[i, 1]]) * (n[2] << c) + ijk[[i, 2]];
            maps[c as usize].insert(key, i as u32);
        }
        let f = Flood {
            o: origin,
            hk: h0 / (1u64 << k) as f64,
            n,
            k,
            maps,
            lev: lev.iter().map(|&l| l as u8).collect(),
            state: state.iter().map(|&v| v as u8).collect(),
            orient: orient.signum() as i8,
            exclusive,
        };
        self.flood.set(f).map_err(|_| pyo3::exceptions::PyValueError::new_err("set_flood: already set"))
    }

    /// inside() without the flood (the +x ray parity)
    fn inside_parity<'py>(&self, py: Python<'py>, p: PyReadonlyArray2<'py, f64>) -> PyResult<Bound<'py, PyArray1<bool>>> {
        let pts = points(&p)?;
        let r: Vec<bool> = py.detach(|| pts.par_iter().map(|&q| self.parity_inside(q)).collect());
        Ok(r.into_pyarray(py))
    }

    /// Crossings of segments a[i] -> b[i] with the surface, sorted along each segment:
    /// (segment index, parameter t in [0, 1], triangle id), flattened.
    fn segment_hits<'py>(
        &self,
        py: Python<'py>,
        a: PyReadonlyArray2<'py, f64>,
        b: PyReadonlyArray2<'py, f64>,
    ) -> PyResult<(Bound<'py, PyArray1<i64>>, Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<i64>>)> {
        let pa = points(&a)?;
        let pb = points(&b)?;
        if pa.len() != pb.len() {
            return Err(pyo3::exceptions::PyValueError::new_err("a and b differ in length"));
        }
        let per: Vec<Vec<(f64, i64)>> = py.detach(|| {
            pa.par_iter()
                .zip(pb.par_iter())
                .map(|(&p, &q)| {
                    let d = sub(q, p);
                    let mut out: Vec<(f64, i64)> = Vec::new();
                    self.visit_segment_hits(p, d, |t, i| out.push((t, i)));
                    out.sort_by(|x, y| x.partial_cmp(y).unwrap());
                    out
                })
                .collect()
        });
        let mut si = Vec::new();
        let mut tt = Vec::new();
        let mut tri = Vec::new();
        for (k, v) in per.into_iter().enumerate() {
            for (t, i) in v {
                si.push(k as i64);
                tt.push(t);
                tri.push(i);
            }
        }
        Ok((si.into_pyarray(py), tt.into_pyarray(py), tri.into_pyarray(py)))
    }

    /// Wall-to-wall distance for autoGapRefinement. Probe the fluid side, then
    /// retain only the first crossing. An unhit segment keeps infinite width.
    fn gap_widths<'py>(&self, py: Python<'py>, p: PyReadonlyArray2<'py, f64>,
                       triangles: PyReadonlyArray1<'py, i64>, limits: PyReadonlyArray1<'py, f64>,
                       eps: f64, probe: f64) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let p = points(&p)?;
        let triangles = triangles.as_array().to_vec();
        let limits = limits.as_array().to_vec();
        if triangles.len() != p.len() || limits.len() != p.len() ||
            triangles.iter().any(|&i| i as usize >= self.t.len()) {
            return Err(pyo3::exceptions::PyValueError::new_err("inconsistent gap samples"));
        }
        let widths: Vec<f64> = py.detach(|| {
            // Normals of the sampled triangles only: a fine pass may touch few of a large STL.
            p.par_iter().enumerate().map(|(i, &q)| {
                let [ta, tb, tc] = self.t[triangles[i] as usize];
                let n = cross(sub(tb, ta), sub(tc, ta));
                let mag = dot(n, n).sqrt().max(1e-300);
                let n = n.map(|x| x / mag);
                let back = self.inside_one(axpy(q, -probe, n));
                let flip = if probe == eps || self.inside_one(axpy(q, probe, n)) != back {
                    back
                } else {
                    self.inside_one(axpy(q, -eps, n))
                };
                let into = if flip { n.map(|x| -x) } else { n };
                let a = axpy(q, eps, into);
                let b = axpy(q, limits[i], into);
                let mut first = f64::INFINITY;
                self.visit_segment_hits(a, sub(b, a), |t, _| first = first.min(t));
                if first.is_finite() { eps + first * (limits[i] - eps) } else { f64::INFINITY }
            }).collect()
        });
        Ok(widths.into_pyarray(py))
    }

    /// Triangles within distance r[i] of p[i] (exact), ascending per point:
    /// (ptr[n + 1], triangle ids) - the ids of point i are ids[ptr[i]..ptr[i + 1]].
    fn near<'py>(
        &self,
        py: Python<'py>,
        p: PyReadonlyArray2<'py, f64>,
        r: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<(Bound<'py, PyArray1<i64>>, Bound<'py, PyArray1<i64>>)> {
        let pts = points(&p)?;
        let rr: Vec<f64> = r.as_array().iter().copied().collect();
        if rr.len() != pts.len() {
            return Err(pyo3::exceptions::PyValueError::new_err("p and r differ in length"));
        }
        let per: Vec<Vec<i64>> = py.detach(|| {
            pts.par_iter()
                .zip(rr.par_iter())
                .map(|(&q, &rad)| self.near_one(q, rad))
                .collect()
        });
        let mut ptr = Vec::with_capacity(per.len() + 1);
        ptr.push(0i64);
        let mut ids = Vec::new();
        for v in per {
            ids.extend(v);
            ptr.push(ids.len() as i64);
        }
        Ok((ptr.into_pyarray(py), ids.into_pyarray(py)))
    }

    /// signed distance (negative inside)
    fn sdf<'py>(&self, py: Python<'py>, p: PyReadonlyArray2<'py, f64>) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let pts = points(&p)?;
        let r: Vec<f64> = py.detach(|| {
            pts.par_iter()
                .map(|&q| self.sdf_one(q))
                .collect()
        });
        Ok(r.into_pyarray(py))
    }

    /// thin_gap(p[n, 3], into[n, 3], tg, eps, max_steps) -> (thin[n], n_unresolved):
    /// mesher._thin_gap for each sample on its own (the same probes and steps)
    fn thin_gap<'py>(
        &self,
        py: Python<'py>,
        p: PyReadonlyArray2<'py, f64>,
        into: PyReadonlyArray2<'py, f64>,
        tg: f64,
        eps: f64,
        max_steps: usize,
    ) -> PyResult<(Bound<'py, PyArray1<bool>>, usize)> {
        let pts = points(&p)?;
        let dir = points(&into)?;
        if dir.len() != pts.len() {
            return Err(pyo3::exceptions::PyValueError::new_err("p and into differ in length"));
        }
        let res: Vec<(bool, bool)> = py.detach(|| {
            pts.par_iter()
                .zip(dir.par_iter())
                .map(|(&p, &n)| {
                    // (thin, still unresolved)
                    if !self.inside_one(axpy(p, eps, n)) {
                        return (false, false);
                    }
                    // no wall within the ball around the probe segment [eps, tg]: the
                    // fluid goes on (the fixed steps below would all stay inside too).
                    // Most samples end here, so this test comes before them.
                    let r = 0.5 * (tg - eps);
                    if !(self.closest_one(axpy(p, eps + r, n)).0.sqrt() < r) {
                        return (false, false);
                    }
                    for k in 1..9 {
                        if !self.inside_one(axpy(p, k as f64 * tg / 8.0, n)) {
                            return (true, false);
                        }
                    }
                    let mut t = eps;
                    for _ in 0..max_steps {
                        let q = axpy(p, t, n);
                        if !self.inside_one(q) {
                            return (true, false);
                        }
                        let d = self.closest_one(q).0.sqrt();
                        t += if d > eps { d } else { eps };
                        if !(t < tg) {
                            return (false, false);
                        }
                    }
                    (false, true)
                })
                .collect()
        });
        let nun = res.iter().filter(|r| r.1).count();
        let thin: Vec<bool> = res.into_iter().map(|r| r.0).collect();
        Ok((thin.into_pyarray(py), nun))
    }

    /// through_wall(a[n, 3], b[n, 3], tn[ntri, 3], samples, cos_opposite) -> (hits, mids[k, 3]):
    /// through_wall for the lines from each cell centre to its faces' centres (owner
    /// faces first, then neighbour faces), without the lines whose length stays below
    /// the cell's free distance (as diagnose.through_wall filters them)
    #[allow(clippy::too_many_arguments)]
    fn through_wall_cells<'py>(
        &self,
        py: Python<'py>,
        c: PyReadonlyArray2<'py, f64>,
        cf: PyReadonlyArray2<'py, f64>,
        owner: PyReadonlyArray1<'py, i64>,
        neighbour: PyReadonlyArray1<'py, i64>,
        free: PyReadonlyArray1<'py, f64>,
        tn: PyReadonlyArray2<'py, f64>,
        samples: usize,
        cos_opposite: f64,
    ) -> PyResult<(usize, Bound<'py, PyArray2<f64>>)> {
        let (cc, ff, nrm) = (points(&c)?, points(&cf)?, points(&tn)?);
        let (ow, nb, fr) = (owner.as_slice()?, neighbour.as_slice()?, free.as_slice()?);
        if nrm.len() != self.t.len() || samples == 0 || ow.len() != ff.len() || nb.len() > ow.len() || fr.len() != cc.len()
            || ow.iter().chain(nb.iter()).any(|&x| x < 0 || x as usize >= cc.len())
        {
            return Err(pyo3::exceptions::PyValueError::new_err("inconsistent line data"));
        }
        let res = py.detach(|| self.wall_lines_of_cells(&cc, &ff, ow, nb, fr, &nrm, samples, cos_opposite));
        let mids: Vec<V3> = res.into_iter().map(|(m, _, _)| m).collect();
        Ok((mids.len(), vec3_array(py, mids)?))
    }

    /// through_wall_cells(...) -> (hits, mids[k, 3], lengths[k]): the same lines, with the
    /// length of each (centre to face centre)
    #[allow(clippy::too_many_arguments)]
    fn through_wall_cells_len<'py>(
        &self,
        py: Python<'py>,
        c: PyReadonlyArray2<'py, f64>,
        cf: PyReadonlyArray2<'py, f64>,
        owner: PyReadonlyArray1<'py, i64>,
        neighbour: PyReadonlyArray1<'py, i64>,
        free: PyReadonlyArray1<'py, f64>,
        tn: PyReadonlyArray2<'py, f64>,
        samples: usize,
        cos_opposite: f64,
    ) -> PyResult<(usize, Bound<'py, PyArray2<f64>>, Bound<'py, PyArray1<f64>>)> {
        let (cc, ff, nrm) = (points(&c)?, points(&cf)?, points(&tn)?);
        let (ow, nb, fr) = (owner.as_slice()?, neighbour.as_slice()?, free.as_slice()?);
        if nrm.len() != self.t.len() || samples == 0 || ow.len() != ff.len() || nb.len() > ow.len() || fr.len() != cc.len()
            || ow.iter().chain(nb.iter()).any(|&x| x < 0 || x as usize >= cc.len())
        {
            return Err(pyo3::exceptions::PyValueError::new_err("inconsistent line data"));
        }
        let res = py.detach(|| self.wall_lines_of_cells(&cc, &ff, ow, nb, fr, &nrm, samples, cos_opposite));
        let lens: Vec<f64> = res.iter().map(|r| r.1).collect();
        let mids: Vec<V3> = res.into_iter().map(|(m, _, _)| m).collect();
        Ok((mids.len(), vec3_array(py, mids)?, lens.into_pyarray(py)))
    }

    /// through_wall_cells(...) -> (hits, mids[k, 3], lengths[k], lines[k]): the same lines,
    /// with the length of each and its index (i < len(owner): cell owner[i] to face i, else
    /// cell neighbour[j] to face j, j = i - len(owner)), for writing the lines out
    #[allow(clippy::too_many_arguments)]
    fn through_wall_cells_idx<'py>(
        &self,
        py: Python<'py>,
        c: PyReadonlyArray2<'py, f64>,
        cf: PyReadonlyArray2<'py, f64>,
        owner: PyReadonlyArray1<'py, i64>,
        neighbour: PyReadonlyArray1<'py, i64>,
        free: PyReadonlyArray1<'py, f64>,
        tn: PyReadonlyArray2<'py, f64>,
        samples: usize,
        cos_opposite: f64,
    ) -> PyResult<(usize, Bound<'py, PyArray2<f64>>, Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<i64>>)> {
        let (cc, ff, nrm) = (points(&c)?, points(&cf)?, points(&tn)?);
        let (ow, nb, fr) = (owner.as_slice()?, neighbour.as_slice()?, free.as_slice()?);
        if nrm.len() != self.t.len() || samples == 0 || ow.len() != ff.len() || nb.len() > ow.len() || fr.len() != cc.len()
            || ow.iter().chain(nb.iter()).any(|&x| x < 0 || x as usize >= cc.len())
        {
            return Err(pyo3::exceptions::PyValueError::new_err("inconsistent line data"));
        }
        let res = py.detach(|| self.wall_lines_of_cells(&cc, &ff, ow, nb, fr, &nrm, samples, cos_opposite));
        let lens: Vec<f64> = res.iter().map(|r| r.1).collect();
        let idx: Vec<i64> = res.iter().map(|r| r.2 as i64).collect();
        let mids: Vec<V3> = res.into_iter().map(|(m, _, _)| m).collect();
        Ok((mids.len(), vec3_array(py, mids)?, lens.into_pyarray(py), idx.into_pyarray(py)))
    }

    /// the sampling of diagnose.through_wall for each line a -> b on its own: the samples
    /// outside, the closest triangles at the first and the last of them, and whether
    /// their normals are opposite
    fn through_wall<'py>(
        &self,
        py: Python<'py>,
        a: PyReadonlyArray2<'py, f64>,
        b: PyReadonlyArray2<'py, f64>,
        tn: PyReadonlyArray2<'py, f64>,
        samples: usize,
        cos_opposite: f64,
    ) -> PyResult<(usize, Bound<'py, PyArray2<f64>>)> {
        let pa = points(&a)?;
        let pb = points(&b)?;
        let nrm = points(&tn)?;
        if pa.len() != pb.len() || nrm.len() != self.t.len() || samples == 0 {
            return Err(pyo3::exceptions::PyValueError::new_err("inconsistent line data"));
        }
        let ts: Vec<f64> = (0..samples).map(|k| (k as f64 + 0.5) / samples as f64).collect();
        let res: Vec<Option<V3>> = py.detach(|| {
            pa.par_iter().zip(pb.par_iter()).map(|(&a, &b)| self.wall_line(a, b, &ts, &nrm, cos_opposite)).collect()
        });
        let mids: Vec<V3> = res.into_iter().flatten().collect();
        Ok((mids.len(), vec3_array(py, mids)?))
    }

    /// through_wall(...) -> the indices of the lines a -> b through a wall (the same test)
    fn through_wall_idx<'py>(
        &self,
        py: Python<'py>,
        a: PyReadonlyArray2<'py, f64>,
        b: PyReadonlyArray2<'py, f64>,
        tn: PyReadonlyArray2<'py, f64>,
        samples: usize,
        cos_opposite: f64,
    ) -> PyResult<Bound<'py, PyArray1<i64>>> {
        let pa = points(&a)?;
        let pb = points(&b)?;
        let nrm = points(&tn)?;
        if pa.len() != pb.len() || nrm.len() != self.t.len() || samples == 0 {
            return Err(pyo3::exceptions::PyValueError::new_err("inconsistent line data"));
        }
        let ts: Vec<f64> = (0..samples).map(|k| (k as f64 + 0.5) / samples as f64).collect();
        let res: Vec<bool> = py.detach(|| {
            pa.par_iter().zip(pb.par_iter()).map(|(&a, &b)| self.wall_line(a, b, &ts, &nrm, cos_opposite).is_some()).collect()
        });
        let idx: Vec<i64> = res.iter().enumerate().filter(|(_, h)| **h).map(|(i, _)| i as i64).collect();
        Ok(idx.into_pyarray(py))
    }

    fn __len__(&self) -> usize {
        self.t.len()
    }
}

// ------------------------------------------------------------------------- SegSet
impl SegSet {
    /// closest point and distance (exactly as closest() gives them)
    pub(crate) fn closest_pd(&self, q: V3) -> (V3, f64) {
        let r = self.bvh.closest(q, |i| {
            let c = closest_seg(q, self.s[i][0], self.s[i][1]);
            (dist2(q, c), c)
        });
        (r.1, r.0.sqrt())
    }

    /// distance to the closest point (exactly as closest() gives it)
    pub(crate) fn closest_d(&self, q: V3) -> f64 {
        self.bvh
            .closest(q, |i| {
                let c = closest_seg(q, self.s[i][0], self.s[i][1]);
                (dist2(q, c), c)
            })
            .0
            .sqrt()
    }
}

/// Set of segments (feature edges): SegSet(seg[n, 2, 3])
#[pyclass(frozen)]
struct SegSet {
    s: Vec<[V3; 2]>,
    bvh: Bvh,
    mid: Vec<V3>,
    half: f64,
}

#[pymethods]
impl SegSet {
    #[new]
    fn new(seg: PyReadonlyArray3<f64>) -> PyResult<Self> {
        let a = seg.as_array();
        if a.shape()[1] != 2 || a.shape()[2] != 3 {
            return Err(pyo3::exceptions::PyValueError::new_err("segments must have shape (n, 2, 3)"));
        }
        let s: Vec<[V3; 2]> = a
            .outer_iter()
            .map(|m| [[m[[0, 0]], m[[0, 1]], m[[0, 2]]], [m[[1, 0]], m[[1, 1]], m[[1, 2]]]])
            .collect();
        let lo: Vec<V3> = s.iter().map(|e| [e[0][0].min(e[1][0]), e[0][1].min(e[1][1]), e[0][2].min(e[1][2])]).collect();
        let hi: Vec<V3> = s.iter().map(|e| [e[0][0].max(e[1][0]), e[0][1].max(e[1][1]), e[0][2].max(e[1][2])]).collect();
        let bvh = Bvh::build(&lo, &hi);
        let mid: Vec<V3> = s.iter().map(|e| [0.5 * (e[0][0] + e[1][0]), 0.5 * (e[0][1] + e[1][1]), 0.5 * (e[0][2] + e[1][2])]).collect();
        let half = s.iter().map(|e| 0.5 * dist2(e[0], e[1]).sqrt()).fold(0.0, f64::max);
        Ok(SegSet { s, bvh, mid, half })
    }

    /// distance_below(p[n, 3], r) -> d[n]: the distance to the segments where it is
    /// below r, infinity elsewhere
    fn distance_below<'py>(&self, py: Python<'py>, p: PyReadonlyArray2<'py, f64>, r: f64) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let pts = points_ref(&p)?;
        let r2 = r * r;
        let d: Vec<f64> = py.detach(|| {
            pts.par_iter()
                .map(|&q| self.bvh.closest_below(q, r2, |i| dist2(q, closest_seg(q, self.s[i][0], self.s[i][1]))).sqrt())
                .collect()
        });
        Ok(d.into_pyarray(py))
    }

    /// (closest points[n, 3], distances[n]) - exact
    fn closest<'py>(
        &self,
        py: Python<'py>,
        p: PyReadonlyArray2<'py, f64>,
    ) -> PyResult<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray1<f64>>)> {
        let pts = points(&p)?;
        let query = |q: V3| {
            self.bvh.closest(q, |i| {
                let c = closest_seg(q, self.s[i][0], self.s[i][1]);
                (dist2(q, c), c)
            })
        };
        // small batches (one cell at a time) are cheaper without the thread pool
        let res: Vec<(f64, V3, usize)> = if pts.len() < 256 {
            pts.iter().map(|&q| query(q)).collect()
        } else {
            py.detach(|| pts.par_iter().map(|&q| query(q)).collect())
        };
        let d: Vec<f64> = res.iter().map(|r| r.0.sqrt()).collect();
        let cp: Vec<V3> = res.into_iter().map(|r| r.1).collect();
        Ok((vec3_array(py, cp)?, d.into_pyarray(py)))
    }

    /// Where a feature edge pierces a face that is cut along the chord a-b: the point
    /// to bend the chord through, or None (port of make_chord_hook in mesher.py).
    /// face: polygon vertices; kept: the face vertices on the kept (phi < 0) side.
    fn pierce(&self, face: Vec<V3>, a: V3, b: V3, kept: Vec<V3>) -> Option<V3> {
        let m = face.len();
        if m < 3 || self.s.is_empty() {
            return None;
        }
        let mid = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])];
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        let mut c0 = [0.0; 3];
        let mut nrm = [0.0; 3];
        for i in 0..m {
            let p = face[i];
            let c = cross(p, face[(i + 1) % m]);
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
                c0[k] += p[k];
                nrm[k] += c[k];
            }
        }
        for k in 0..3 {
            c0[k] /= m as f64;
        }
        let diam = (hi[0] - lo[0]).max(hi[1] - lo[1]).max(hi[2] - lo[2]);
        let mut idx = Vec::new();
        self.bvh.within(mid, diam + self.half, |i| self.mid[i], &mut idx);
        if idx.is_empty() {
            return None;
        }
        let nn = dot(nrm, nrm).sqrt();
        if nn == 0.0 {
            return None;
        }
        let n = [nrm[0] / nn, nrm[1] / nn, nrm[2] / nn];
        let u = sub(b, a);
        let len = dot(u, u).sqrt();
        if len == 0.0 {
            return None;
        }
        // side of the chord the kept vertices are on (mean)
        let sn = kept.iter().map(|&v| dot(cross(u, sub(v, a)), n)).sum::<f64>() / kept.len().max(1) as f64;
        let tol = -1e-9 * diam * diam;
        // a chord end on a feature: the feature passes the face there, and seems to pierce
        // the mean plane of a warped face beside that end (halfway between the two is on that
        // feature; between two features it is half their distance off both)
        let ends: Vec<V3> = [a, b].into_iter().filter(|&p| self.closest_d(p) < 1e-6 * diam).collect();
        let mut best: Option<(f64, V3)> = None;
        for &i in &idx {
            let [s0, s1] = self.s[i];
            let sa = dot(sub(s0, c0), n);
            let sb = dot(sub(s1, c0), n);
            if !(sa * sb <= 0.0 && sa != sb) {
                continue;
            }
            let t = sa / (sa - sb);
            let x0 = axpy(s0, t, sub(s1, s0));
            let x = axpy(x0, -dot(sub(x0, c0), n), n);
            // inside the face polygon
            if (0..m).any(|k| dot(cross(sub(face[(k + 1) % m], face[k]), sub(x, face[k])), n) < tol) {
                continue;
            }
            // off the chord, but not farther than its length
            let w = cross(sub(x, a), u);
            let dl = dot(w, w).sqrt() / len;
            if !(dl > 1e-3 * diam && dl < len) {
                continue;
            }
            // a convex corner: on the other side of the chord than the kept vertices
            if !(dot(cross(u, sub(x, a)), n) * sn < 0.0) {
                continue;
            }
            let along = |p: V3| [0.5 * (p[0] + x0[0]), 0.5 * (p[1] + x0[1]), 0.5 * (p[2] + x0[2])];
            if ends.iter().any(|&p| self.closest_d(along(p)) < 0.2 * dist2(x0, p).sqrt()) {
                continue;
            }
            let dm = dist2(x, mid);
            if best.is_none_or(|(d, _)| dm < d) {
                best = Some((dm, x));
            }
        }
        best.map(|(_, x)| x)
    }

    fn __len__(&self) -> usize {
        self.s.len()
    }
}


// ------------------------------------------------------------------------- face / cell geometry
#[inline]
fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// centre and area vector of one face (quality.face_geometry: fan around the vertex
/// average, triangles weighted by their area projected on the face normal)
pub(crate) fn face_cs(pts: &[V3], f: &[usize]) -> (V3, V3) {
    let n = f.len() as f64;
    let mut e = [0.0; 3];
    for &v in f {
        for k in 0..3 {
            e[k] += pts[v][k];
        }
    }
    for k in 0..3 {
        e[k] /= n;
    }
    let m = f.len();
    let mut sum_n = [0.0; 3];
    // the triangles on the stack for faces of up to 16 points (no allocation per face)
    let mut buf = [([0.0; 3], [0.0; 3]); 16];
    let mut heap: Vec<(V3, V3)> = Vec::new();
    let tri: &mut [(V3, V3)] = if m <= buf.len() {
        &mut buf[..m]
    } else {
        heap.resize(m, ([0.0; 3], [0.0; 3]));
        &mut heap[..]
    };
    for i in 0..m {
        let a = pts[f[i]];
        let b = pts[f[(i + 1) % m]];
        let nv = cross(sub(b, a), sub(e, a));
        let c = [a[0] + b[0] + e[0], a[1] + b[1] + e[1], a[2] + b[2] + e[2]];
        for k in 0..3 {
            sum_n[k] += nv[k];
        }
        tri[i] = (nv, c);
    }
    let mag = dot(sum_n, sum_n).sqrt();
    let nh = if mag > 1e-300 { [sum_n[0] / mag, sum_n[1] / mag, sum_n[2] / mag] } else { [0.0; 3] };
    let mut sa = 0.0;
    let mut sac = [0.0; 3];
    for (nv, c) in tri.iter() {
        let w = dot(*nv, nh);
        sa += w;
        for k in 0..3 {
            sac[k] += w * c[k];
        }
    }
    let ctr = if mag > 1e-300 && sa > 1e-300 { [sac[0] / (3.0 * sa), sac[1] / (3.0 * sa), sac[2] / (3.0 * sa)] } else { e };
    (ctr, [0.5 * sum_n[0], 0.5 * sum_n[1], 0.5 * sum_n[2]])
}

/// centre and area vector of one face as OpenFOAM's openfoam.com releases have them
/// (primitiveMeshTools::makeFaceCentresAndAreas): a triangle's centroid; else the fan around
/// the vertex average, the triangles weighted by the magnitude of their area.  It differs from
/// face_cs (openfoam.org's projected, signed weights) on warped faces only.
pub(crate) fn face_cs_com(pts: &[V3], f: &[usize]) -> (V3, V3) {
    let m = f.len();
    if m == 3 {
        let (a, b, c) = (pts[f[0]], pts[f[1]], pts[f[2]]);
        let n = cross(sub(b, a), sub(c, a));
        return ([(a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0, (a[2] + b[2] + c[2]) / 3.0],
                [0.5 * n[0], 0.5 * n[1], 0.5 * n[2]]);
    }
    let mut e = [0.0; 3];
    for &v in f {
        for k in 0..3 {
            e[k] += pts[v][k];
        }
    }
    for k in 0..3 {
        e[k] /= m as f64;
    }
    let (mut sum_n, mut sa, mut sac) = ([0.0; 3], 0.0, [0.0; 3]);
    for i in 0..m {
        let a = pts[f[i]];
        let b = pts[f[(i + 1) % m]];
        let nv = cross(sub(b, a), sub(e, a));
        let w = dot(nv, nv).sqrt();
        for k in 0..3 {
            sum_n[k] += nv[k];
            sac[k] += w * (a[k] + b[k] + e[k]);
        }
        sa += w;
    }
    if sa < 1e-300 {
        return (e, [0.0; 3]);
    }
    ([sac[0] / (3.0 * sa), sac[1] / (3.0 * sa), sac[2] / (3.0 * sa)], [0.5 * sum_n[0], 0.5 * sum_n[1], 0.5 * sum_n[2]])
}

/// face_geometry(points[n, 3], sizes[F], verts[sum sizes], com=False) -> (centres[F, 3],
/// area vectors[F, 3]): face_cs, or face_cs_com with com
#[pyfunction]
#[pyo3(signature = (points, sizes, verts, com=false))]
fn face_geometry<'py>(
    py: Python<'py>,
    points: PyReadonlyArray2<'py, f64>,
    sizes: PyReadonlyArray1<'py, i64>,
    verts: PyReadonlyArray1<'py, i64>,
    com: bool,
) -> PyResult<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<f64>>)> {
    let pts = points_ref(&points)?;
    let n = sizes.as_array();
    let v = verts.as_array();
    let mut ptr = Vec::with_capacity(n.len() + 1);
    ptr.push(0usize);
    for &k in n.iter() {
        ptr.push(ptr.last().unwrap() + k as usize);
    }
    let vv: Vec<usize> = match v.as_slice() {
        Some(x) => x.par_iter().map(|&x| x as usize).collect(),
        None => v.iter().map(|&x| x as usize).collect(),
    };
    if *ptr.last().unwrap() != vv.len() || vv.par_iter().any(|&x| x >= pts.len()) {
        return Err(pyo3::exceptions::PyValueError::new_err("inconsistent face list"));
    }
    let fcs = if com { face_cs_com } else { face_cs };
    let (c, s): (Vec<V3>, Vec<V3>) =
        py.detach(|| (0..n.len()).into_par_iter().map(|i| fcs(&pts, &vv[ptr[i]..ptr[i + 1]])).unzip());
    Ok((vec3_array(py, c)?, vec3_array(py, s)?))
}

/// cell centres and volumes from the faces (quality.cell_geometry), the cells in parallel:
/// each cell adds its faces in face order (the same sums as a loop over the faces); faces
/// from nei.len() on, and those with nei[f] == usize::MAX, are boundary faces
pub(crate) fn cell_cv_par(n_cells: usize, own: &[usize], nei: &[usize], cf: &[V3], sf: &[V3]) -> (Vec<V3>, Vec<f64>) {
    let ni = nei.len();
    let is_nei = |f: usize| f < ni && nei[f] != usize::MAX;
    // the faces of each cell, in face order (owner: f, neighbour: !f)
    let mut start = vec![0usize; n_cells + 1];
    for f in 0..cf.len() {
        start[own[f] + 1] += 1;
        if is_nei(f) {
            start[nei[f] + 1] += 1;
        }
    }
    for c in 0..n_cells {
        start[c + 1] += start[c];
    }
    let mut at = start.clone();
    let mut lst = vec![0usize; start[n_cells]];
    for f in 0..cf.len() {
        let o = own[f];
        lst[at[o]] = f;
        at[o] += 1;
        if is_nei(f) {
            let q = nei[f];
            lst[at[q]] = !f;
            at[q] += 1;
        }
    }
    drop(at);
    (0..n_cells)
        .into_par_iter()
        .map(|c| {
            let fl = &lst[start[c]..start[c + 1]];
            let mut est = [0.0; 3];
            for &e in fl {
                let f = if e > cf.len() { !e } else { e };
                for k in 0..3 {
                    est[k] += cf[f][k];
                }
            }
            let m = fl.len().max(1) as f64;
            for k in 0..3 {
                est[k] /= m;
            }
            let mut vol = 0.0;
            let mut cc = [0.0; 3];
            for &e in fl {
                let (f, p) = if e > cf.len() {
                    let f = !e;
                    (f, -dot(sf[f], sub(cf[f], est)))
                } else {
                    (e, dot(sf[e], sub(cf[e], est)))
                };
                vol += p;
                for k in 0..3 {
                    cc[k] += p * (0.75 * cf[f][k] + 0.25 * est[k]);
                }
            }
            let d = if vol.abs() > 1e-300 { vol } else { 1.0 };
            for k in 0..3 {
                cc[k] /= d;
            }
            (cc, vol / 3.0)
        })
        .unzip()
}

/// cell_geometry(nC, owner[F], neighbour[nI], Cf[F, 3], Sf[F, 3]) -> (centres[nC, 3], volumes[nC])
#[pyfunction]
fn cell_geometry<'py>(
    py: Python<'py>,
    n_cells: usize,
    owner: PyReadonlyArray1<'py, i64>,
    neighbour: PyReadonlyArray1<'py, i64>,
    cf: PyReadonlyArray2<'py, f64>,
    sf: PyReadonlyArray2<'py, f64>,
) -> PyResult<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray1<f64>>)> {
    let (own, nei) = (layers::index_ref(&owner), layers::index_ref(&neighbour));
    let cf = points_ref(&cf)?;
    let sf = points_ref(&sf)?;
    if own.len() != cf.len() || sf.len() != cf.len() || nei.len() > cf.len()
        || own.par_iter().chain(nei.par_iter()).any(|&c| c >= n_cells)
    {
        return Err(pyo3::exceptions::PyValueError::new_err("inconsistent cell data"));
    }
    let (cc, vol) = py.detach(|| cell_cv_par(n_cells, &own, &nei, &cf, &sf));
    Ok((vec3_array(py, cc)?, vol.into_pyarray(py)))
}

/// poly_cell(points[n, 3], polys: list of vertex lists) -> (Cf[k, 3], Sf[k, 3], volume, centre[3])
/// geometry of one cell given by its faces (outward), as poly_geom() in mesher.py
#[pyfunction]
fn poly_cell<'py>(
    py: Python<'py>,
    points: PyReadonlyArray2<'py, f64>,
    polys: Vec<Vec<usize>>,
) -> PyResult<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<f64>>, f64, Bound<'py, PyArray1<f64>>)> {
    let a = points.as_array();
    let np_ = a.nrows();
    let get = |v: usize| [a[[v, 0]], a[[v, 1]], a[[v, 2]]];
    let mut cs = Vec::with_capacity(polys.len());
    for f in &polys {
        if f.iter().any(|&v| v >= np_) {
            return Err(pyo3::exceptions::PyValueError::new_err("vertex id out of range"));
        }
        let loc: Vec<V3> = f.iter().map(|&v| get(v)).collect();
        let idx: Vec<usize> = (0..loc.len()).collect();
        cs.push(face_cs(&loc, &idx));
    }
    let k = cs.len().max(1) as f64;
    let mut est = [0.0; 3];
    for (c, _) in &cs {
        for j in 0..3 {
            est[j] += c[j] / k;
        }
    }
    let mut sv = 0.0;
    let mut acc = [0.0; 3];
    for (c, s) in &cs {
        let pv = dot(*s, sub(*c, est));
        sv += pv;
        for j in 0..3 {
            acc[j] += pv * (0.75 * c[j] + 0.25 * est[j]);
        }
    }
    let vol = sv / 3.0;
    let cc = if vol > 0.0 { [acc[0] / sv, acc[1] / sv, acc[2] / sv] } else { est };
    let (c, s): (Vec<V3>, Vec<V3>) = cs.into_iter().unzip();
    Ok((vec3_array(py, c)?, vec3_array(py, s)?, vol, cc.to_vec().into_pyarray(py)))
}

/// mesher._tets_ok: every (face centre, edge, cell centre) tet of the faces polys (centres
/// cf) and the cell centre cc has a volume above vmin, as NumPy rounds it:
/// np.cross(roll(Q, -1) - Q, c - Q) @ (c - cc) / 6
#[pyfunction]
fn tets_ok(points: PyReadonlyArray2<'_, f64>, polys: Vec<Vec<usize>>, cf: PyReadonlyArray2<'_, f64>, cc: V3, vmin: f64) -> PyResult<bool> {
    let pos = points_ref(&points)?;
    let cf = points_ref(&cf)?;
    if cf.len() != polys.len() || polys.iter().flatten().any(|&v| v >= pos.len()) {
        return Err(pyo3::exceptions::PyValueError::new_err("inconsistent faces"));
    }
    for (p, &c) in polys.iter().zip(cf.iter()) {
        let m = p.len();
        let w = sub(c, cc);
        for i in 0..m {
            let q = pos[p[i]];
            let a = sub(pos[p[(i + 1) % m]], q);
            let b = sub(c, q);
            let x = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
            let t = if m >= 2 { wallmerge::gemv_row(x, w) } else { wallmerge::dot1(x, w) } / 6.0;
            if t <= vmin {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// the threads the parallel loops run on (RAYON_NUM_THREADS, or the processors)
#[pyfunction]
fn num_threads() -> usize {
    rayon::current_num_threads()
}

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    // the version of the crate (rust/Cargo.toml, equal to cutmesh.__version__): cutmesh
    // refuses an extension built from another version
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add_function(wrap_pyfunction!(tets_ok, m)?)?;
    m.add_class::<TriMesh>()?;
    m.add_class::<ptcache::PointCache>()?;
    m.add_class::<SegSet>()?;
    m.add_class::<dcut::CutKernel>()?;
    m.add_class::<dcut::CutCaches>()?;
    m.add_class::<featclip::PlaneClipRs>()?;
    m.add_function(wrap_pyfunction!(merge::merge_cells, m)?)?;
    m.add_function(wrap_pyfunction!(merge::merge_cells_csr, m)?)?;
    m.add_function(wrap_pyfunction!(merge::pyset_order, m)?)?;
    m.add_function(wrap_pyfunction!(face_geometry, m)?)?;
    m.add_function(wrap_pyfunction!(cell_geometry, m)?)?;
    m.add_function(wrap_pyfunction!(quality::quality_metrics, m)?)?;
    m.add_function(wrap_pyfunction!(quality::bad_tet_faces, m)?)?;
    m.add_function(wrap_pyfunction!(poly_cell, m)?)?;
    m.add_function(wrap_pyfunction!(cut::cut_batch, m)?)?;
    m.add_function(wrap_pyfunction!(cut::cut_batch_csr, m)?)?;
    m.add_function(wrap_pyfunction!(layers::jacobi_band, m)?)?;
    m.add_function(wrap_pyfunction!(layers::cells_bad, m)?)?;
    m.add_function(wrap_pyfunction!(layers::layer_faces, m)?)?;
    m.add_function(wrap_pyfunction!(layers::gap_rows, m)?)?;
    m.add_function(wrap_pyfunction!(layers::slide_candidates, m)?)?;
    m.add_function(wrap_pyfunction!(layers::slide_sweep, m)?)?;
    m.add_function(wrap_pyfunction!(layers::taper, m)?)?;
    m.add_function(wrap_pyfunction!(layers::gather_idx, m)?)?;
    m.add_function(wrap_pyfunction!(octree::build_cells, m)?)?;
    m.add_function(wrap_pyfunction!(octree::balance, m)?)?;
    m.add_function(wrap_pyfunction!(octree::octree_split, m)?)?;
    m.add_function(wrap_pyfunction!(octree::octree_centers, m)?)?;
    m.add_function(wrap_pyfunction!(nearest::nearest_kept, m)?)?;
    m.add_function(wrap_pyfunction!(cylinder::cylinder_sdf, m)?)?;
    m.add_function(wrap_pyfunction!(cylinder::cylinder_closest, m)?)?;
    m.add_function(wrap_pyfunction!(nearest::unique_points, m)?)?;
    m.add_function(wrap_pyfunction!(octree::leaf_bad, m)?)?;
    m.add_function(wrap_pyfunction!(octree::finer_face_neighbour, m)?)?;
    m.add_function(wrap_pyfunction!(wallmerge::merge_wall_faces, m)?)?;
    m.add_function(wrap_pyfunction!(contact::contact_candidates, m)?)?;
    m.add_function(wrap_pyfunction!(contact::surface_contact_samples, m)?)?;
    m.add_function(wrap_pyfunction!(contact::split_samples, m)?)?;
    m.add_function(wrap_pyfunction!(sortutil::argsort_stable, m)?)?;
    m.add_function(wrap_pyfunction!(sortutil::pair_faces, m)?)?;
    m.add_function(wrap_pyfunction!(sortutil::first_two, m)?)?;
    m.add_function(wrap_pyfunction!(faceops::face_sign_counts, m)?)?;
    m.add_function(wrap_pyfunction!(faceops::vertex_min, m)?)?;
    m.add_function(wrap_pyfunction!(faceops::leaf_any, m)?)?;
    m.add_function(wrap_pyfunction!(faceops::leaf_lost, m)?)?;
    m.add_function(wrap_pyfunction!(faceops::seg_any, m)?)?;
    m.add_function(wrap_pyfunction!(faceops::cell_reach, m)?)?;
    m.add_function(wrap_pyfunction!(faceops::corner_minmax, m)?)?;
    m.add_function(wrap_pyfunction!(faceops::hang_follow, m)?)?;
    m.add_function(wrap_pyfunction!(faceops::leaf_vertices, m)?)?;
    m.add_function(wrap_pyfunction!(faceops::leaf_min, m)?)?;
    m.add_function(wrap_pyfunction!(faceops::leaf_mean, m)?)?;
    m.add_function(wrap_pyfunction!(faceops::piece_geometry, m)?)?;
    m.add_function(wrap_pyfunction!(faceops::nonorth_pieces, m)?)?;
    m.add_function(wrap_pyfunction!(faceops::take_ranges, m)?)?;
    m.add_function(wrap_pyfunction!(faceops::assemble_occurrences, m)?)?;
    m.add_function(wrap_pyfunction!(dcut::pieces_volume_bad, m)?)?;
    m.add_function(wrap_pyfunction!(fhook::feature_hook_py, m)?)?;
    m.add_function(wrap_pyfunction!(num_threads, m)?)?;
    Ok(())
}
