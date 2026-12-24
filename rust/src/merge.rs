//! Small-cell merging: port of the greedy merge loop of mesher.generate.
//!
//! Small (and non-convex) cut pieces are merged, in the given order, into the neighbour
//! whose union has the best worst-case non-orthogonality.  The arithmetic is that of
//! the Python loop (poly_cell for the geometry, NumPy's summation orders for the
//! row-wise products), and the candidates are tried in the iteration order of the
//! Python set that holds them (PySet below), so ties go the same way.

use numpy::{PyReadonlyArray1, PyReadonlyArray2};
use pyo3::prelude::*;
use rayon::prelude::*;

use crate::cut::{Face, FxMap, FxSet};
use crate::{face_cs, sub, V3};

/// insertion and iteration order of a CPython (3.11) set of non-negative ints
pub(crate) struct PySet {
    table: Vec<Option<i64>>,
    fill: usize,
}

const LINEAR_PROBES: usize = 9;
const PERTURB_SHIFT: u32 = 5;

impl PySet {
    pub(crate) fn new() -> Self {
        PySet { table: vec![None; 8], fill: 0 }
    }

    fn insert_clean(table: &mut [Option<i64>], key: i64) {
        let mask = table.len() - 1;
        let mut perturb = key as u64;
        let mut i = (key as u64 as usize) & mask;
        loop {
            if table[i].is_none() {
                table[i] = Some(key);
                return;
            }
            if i + LINEAR_PROBES <= mask {
                for j in 1..=LINEAR_PROBES {
                    if table[i + j].is_none() {
                        table[i + j] = Some(key);
                        return;
                    }
                }
            }
            perturb >>= PERTURB_SHIFT;
            i = (i.wrapping_mul(5).wrapping_add(1).wrapping_add(perturb as usize)) & mask;
        }
    }

    pub(crate) fn add(&mut self, key: i64) {
        let mask = self.table.len() - 1;
        let mut perturb = key as u64;
        let mut i = (key as u64 as usize) & mask;
        loop {
            let probes = if i + LINEAR_PROBES <= mask { LINEAR_PROBES } else { 0 };
            for j in 0..=probes {
                match self.table[i + j] {
                    None => {
                        self.table[i + j] = Some(key);
                        self.fill += 1;
                        if self.fill * 5 >= mask * 3 {
                            let used = self.fill;
                            let minused = if used > 50000 { used * 2 } else { used * 4 };
                            let mut newsize = 8;
                            while newsize <= minused {
                                newsize <<= 1;
                            }
                            let mut t = vec![None; newsize];
                            for k in self.table.iter().flatten() {
                                Self::insert_clean(&mut t, *k);
                            }
                            self.table = t;
                        }
                        return;
                    }
                    Some(k) if k == key => return,
                    _ => {}
                }
            }
            perturb >>= PERTURB_SHIFT;
            i = (i.wrapping_mul(5).wrapping_add(1).wrapping_add(perturb as usize)) & mask;
        }
    }

    pub(crate) fn iter(&self) -> impl Iterator<Item = i64> + '_ {
        self.table.iter().flatten().copied()
    }
}

/// list(set(keys)) as CPython orders it (for the tests)
#[pyfunction]
pub fn pyset_order(keys: Vec<i64>) -> PyResult<Vec<i64>> {
    if keys.iter().any(|&k| k < 0) {
        return Err(pyo3::exceptions::PyValueError::new_err("non-negative keys only"));
    }
    let mut s = PySet::new();
    for k in keys {
        s.add(k);
    }
    Ok(s.iter().collect())
}

/// row-wise d @ s of numpy's matmul for (n, 1, 3) @ (n, 3, 1): a fused multiply-add chain
#[inline]
fn mm3(a: V3, b: V3) -> f64 {
    a[2].mul_add(b[2], a[1].mul_add(b[1], a[0] * b[0]))
}

#[inline]
fn einsum3(a: V3, b: V3) -> f64 {
    crate::octree::einsum3(a, b)
}

#[inline]
fn norm(a: V3) -> f64 {
    crate::dot(a, a).sqrt()
}

/// a face of a node: (face id, handle).  Handles below n_pf are faces of the pieces
/// (index into the piece face arrays), the others faces of the octree leaves
/// (n_pf + index into the leaf face arrays).
type FRef = (i64, usize);

struct Merger<'a> {
    pos: &'a [V3],
    // the pieces' faces: piece i has pf[i]..pf[i+1], face f the id pkey[f] and the
    // vertices pv[pvp[f]..pvp[f+1]]
    pf: &'a [i64],
    pkey: &'a [i64],
    pvp: &'a [i64],
    pv: &'a [i64],
    n_pf: usize,
    zone_of: &'a [i64],
    bulk_zone: &'a [i64],
    cptr: &'a [i64],
    fptr: &'a [i64],
    fverts: &'a [i64],
    fkey: &'a [i64],
    kb1: &'a [i64],
    kb2: &'a [i64],
    np_: i64,
    // face id -> pieces holding it (in piece order): ids sorted, and their pieces
    occ_k: &'a [i64],
    occ_p: &'a [i64],
    // where present: occ_k[occ_start[fid]..occ_start[fid + 1]] are the entries of fid
    occ_start: Option<&'a [u32]>,
    parent: Vec<i64>,
    members: FxMap<i64, Vec<i64>>,
    bulk_members: FxMap<i64, Vec<i64>>,
    // centre and area vector of the pieces' faces (face_cs depends on the vertices only)
    pcs: &'a [(V3, V3)],
}

impl Merger<'_> {
    fn find(&mut self, mut i: i64) -> i64 {
        while i < self.np_ && self.parent[i as usize] != i {
            let p = self.parent[i as usize];
            self.parent[i as usize] = if p < self.np_ { self.parent[p as usize] } else { p };
            i = self.parent[i as usize];
        }
        i
    }

    /// find without path compression (the same root; for the parallel evaluations)
    fn find_ro(&self, mut i: i64) -> i64 {
        while i < self.np_ && self.parent[i as usize] != i {
            i = self.parent[i as usize];
        }
        i
    }

    fn zone_of_node(&self, r: i64) -> i64 {
        if r < self.np_ { self.zone_of[r as usize] } else { self.bulk_zone[(r - self.np_) as usize] }
    }

    fn poly(&self, h: usize) -> &[i64] {
        if h < self.n_pf {
            &self.pv[self.pvp[h] as usize..self.pvp[h + 1] as usize]
        } else {
            let j = h - self.n_pf;
            &self.fverts[self.fptr[j] as usize..self.fptr[j + 1] as usize]
        }
    }

    fn push_piece(&self, fl: &mut Vec<FRef>, q: i64) {
        let (a, b) = (self.pf[q as usize] as usize, self.pf[q as usize + 1] as usize);
        fl.extend((a..b).map(|f| (self.pkey[f], f)));
    }

    fn node_faces(&self, r: i64) -> Vec<FRef> {
        let mut fl: Vec<FRef> = Vec::new();
        let extra = if r >= self.np_ {
            let leaf = (r - self.np_) as usize;
            let (a, b) = (self.cptr[leaf] as usize, self.cptr[leaf + 1] as usize);
            fl.extend((a..b).map(|j| (self.fkey[j], self.n_pf + j)));
            self.bulk_members.get(&(r - self.np_))
        } else {
            self.push_piece(&mut fl, r);
            self.members.get(&r)
        };
        if let Some(m) = extra {
            for &q in m {
                self.push_piece(&mut fl, q);
            }
        }
        fl
    }

    /// the node across face fid (not in me), or -1; every node looked at goes to seen
    fn face_neighbour(&self, fid: i64, me: &[i64], seen: &mut Vec<i64>) -> i64 {
        let (a, b) = match self.occ_start {
            Some(st) if fid >= 0 && (fid as usize) + 1 < st.len() => (st[fid as usize] as usize, st[fid as usize + 1] as usize),
            Some(_) => (0, 0),
            None => {
                let a = self.occ_k.partition_point(|&k| k < fid);
                let mut b = a;
                while b < self.occ_k.len() && self.occ_k[b] == fid {
                    b += 1;
                }
                (a, b)
            }
        };
        for j in a..b {
            let r = self.find_ro(self.occ_p[j]);
            seen.push(r);
            if !me.contains(&r) {
                return r;
            }
        }
        if (fid as usize) < self.kb1.len() && fid >= 0 {
            for b in [self.kb1[fid as usize], self.kb2[fid as usize]] {
                if b >= 0 {
                    let r = self.np_ + b;
                    seen.push(r);
                    if !me.contains(&r) {
                        return r;
                    }
                }
            }
        }
        -1
    }

    /// the merge partner of piece pi (the loop body of the Python code): (best node or
    /// -1, whether it had candidates).  Reads the nodes in seen only (their faces and the
    /// roots of their pieces): a merge that changes none of them leaves the answer as is.
    fn evaluate(
        &self,
        pi: i64,
        hcell: f64,
        cos_lim: f64,
        seen: &mut Vec<i64>,
        shared: &FxMap<i64, V3>,
        local: &mut FxMap<i64, V3>,
    ) -> (i64, bool) {
        seen.push(pi);
        let fa = self.node_faces(pi);
        let me = [pi];
        let mut cands = PySet::new();
        let mut uniq: FxSet<i64> = FxSet::default();
        let zpi = self.zone_of[pi as usize];
        for &(fid, _) in &fa {
            let nb = self.face_neighbour(fid, &me, seen);
            if nb >= 0 && self.zone_of_node(nb) == zpi && uniq.insert(nb) {
                cands.add(nb);
            }
        }
        let order: Vec<i64> = cands.iter().collect();
        let (mut best, mut bscore) = (-1i64, cos_lim);
        for &ro in &order {
            if let Some(sc) = self.merge_score(&fa, pi, ro, hcell, shared, local, seen, 0.0) {
                if sc > bscore {
                    best = ro;
                    bscore = sc;
                }
            }
        }
        (best, !order.is_empty())
    }

    /// the faces fl as one node (me: the nodes they come from): a valid cell (positive
    /// volume, every face seeing its centre, merge_score's test) whose faces towards the
    /// neighbours are within cos_lim of orthogonal and skew_lim of skewness (#156); the
    /// neighbours' centres from their faces as they are now
    fn node_ok(&self, fl: &[FRef], me: &[i64], hcell: f64, cos_lim: f64, skew_lim: f64) -> bool {
        let (keep, cf, sf, v, cc) = self.poly_geom(fl);
        if v <= 0.0 || !(0..keep.len()).all(|i| einsum3(sf[i], sub(cf[i], cc)) > 0.02 * norm(sf[i]) * hcell) {
            return false;
        }
        let mut seen = Vec::new();
        let mut local = FxMap::default();
        let none = FxMap::default();
        for (i, &fid) in keep.iter().enumerate() {
            let h = fl.iter().find(|&&(f, _)| f == fid).map(|&(_, h)| h).unwrap();
            let p = self.poly(h);
            // every tet of an edge, the face centre and the cell centre over 1e-3 of the cell
            // (mesher._tets_ok: else the wall slivers stage removes the cell)
            let w = sub(cf[i], cc);
            for k in 0..p.len() {
                let q = self.pos[p[k] as usize];
                let a = sub(self.pos[p[(k + 1) % p.len()] as usize], q);
                let b = sub(cf[i], q);
                let x = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
                if mm3(x, w) / 6.0 <= 1e-3 * v {
                    return false;
                }
            }
            let nb = self.face_neighbour(fid, me, &mut seen);
            if nb < 0 {
                if boundary_skewness(self.pos, p, cf[i], sf[i], cc) > skew_lim {
                    return false;
                }
                continue;
            }
            let c = self.node_centre(nb, &none, &mut local);
            let d = sub(c, cc);
            let s = sf[i];
            if mm3(d, s) / (mm3(d, d).sqrt() * mm3(s, s).sqrt() + 1e-300) <= cos_lim {
                return false;
            }
            if face_skewness(self.pos, p, cf[i], s, d, cc, 0.2) > skew_lim {
                return false;
            }
        }
        true
    }

    /// the largest skewness of the faces fl as one node (me: the nodes they come from) towards
    /// the neighbours (checkMesh's; the wall faces are joined and checked later)
    fn node_skewness(&self, fl: &[FRef], me: &[i64]) -> f64 {
        let (keep, cf, sf, v, cc) = self.poly_geom(fl);
        if v <= 0.0 {
            return 0.0; // not a cell to repair here (the wall slivers stage looks at it)
        }
        let mut seen = Vec::new();
        let mut local = FxMap::default();
        let none = FxMap::default();
        let mut worst = 0.0f64;
        for (i, &fid) in keep.iter().enumerate() {
            let h = fl.iter().find(|&&(f, _)| f == fid).map(|&(_, h)| h).unwrap();
            let nb = self.face_neighbour(fid, me, &mut seen);
            if nb >= 0 {
                let c = self.node_centre(nb, &none, &mut local);
                worst = worst.max(face_skewness(self.pos, self.poly(h), cf[i], sf[i], sub(c, cc), cc, 0.2));
            }
        }
        worst
    }

    /// the pieces merged into node r (a piece root, or np_ + a leaf)
    fn members_of(&self, r: i64) -> Vec<i64> {
        if r < self.np_ { self.members.get(&r) } else { self.bulk_members.get(&(r - self.np_)) }
            .cloned()
            .unwrap_or_default()
    }

    fn set_members(&mut self, r: i64, m: Vec<i64>) {
        if m.is_empty() {
            if r < self.np_ {
                self.members.remove(&r);
            } else {
                self.bulk_members.remove(&(r - self.np_));
            }
        } else if r < self.np_ {
            self.members.insert(r, m);
        } else {
            self.bulk_members.insert(r - self.np_, m);
        }
    }

    /// After the greedy merging: a node with a face skewed over skew_lim (a small piece merged
    /// into it moved its centre off the face, #156) gives back one of its pieces, the last
    /// merged first, where it can: the node without it is valid and within the limits, and the
    /// piece goes to another neighbour within them (merge_score) or, valid on its own, stays
    /// alone.  Only those nodes change; the merges elsewhere stay as they are (a change of the
    /// greedy order would leave other pieces without a partner, to go as slivers).
    /// -> the pieces moved
    fn repair_skewed(&mut self, hpiece: &[f64], cos_lim: f64, skew_lim: f64, gvol: &mut [f64], pvol: &[f64]) -> usize {
        let mut nodes: Vec<i64> = self.members.keys().copied().chain(self.bulk_members.keys().map(|&l| l + self.np_)).collect();
        nodes.sort_unstable();
        let flagged: Vec<i64> = {
            let me = &*self;
            nodes
                .par_iter()
                .copied()
                .filter(|&r| me.node_skewness(&me.node_faces(r), &[r]) > skew_lim)
                .collect()
        };
        let mut moved = 0usize;
        for r in flagged {
            let mem = self.members_of(r);
            if mem.is_empty() {
                continue;
            }
            for &q in &mem {
                self.parent[q as usize] = r; // flat: each member points at the root
            }
            let hr = if r < self.np_ { hpiece[r as usize] } else { hpiece[mem[0] as usize] };
            for k in (0..mem.len()).rev() {
                let q = mem[k];
                let mut rest = mem.clone();
                rest.remove(k);
                self.set_members(r, rest);
                self.parent[q as usize] = q;
                let mut target = -2i64; // -2: no place; -1: alone
                if self.node_ok(&self.node_faces(r), &[r], hr, cos_lim, skew_lim) {
                    // (the node without q is within the limits; q's place below)
                    let fq = self.node_faces(q);
                    let mut seen = Vec::new();
                    let mut local = FxMap::default();
                    let none = FxMap::default();
                    let (mut best, mut bscore) = (-1i64, cos_lim);
                    let mut uniq: FxSet<i64> = FxSet::default();
                    for &(fid, _) in &fq {
                        let t = self.face_neighbour(fid, &[q], &mut seen);
                        if t < 0 || t == r || self.zone_of_node(t) != self.zone_of[q as usize] || !uniq.insert(t) {
                            continue;
                        }
                        if let Some(sc) = self.merge_score(&fq, q, t, hpiece[q as usize], &none, &mut local, &mut seen, skew_lim) {
                            if sc > bscore {
                                best = t;
                                bscore = sc;
                            }
                        }
                    }
                    if best >= 0 {
                        target = best;
                    } else if self.node_ok(&fq, &[q], hpiece[q as usize], cos_lim, skew_lim) {
                        target = -1;
                    }
                }
                if target == -2 {
                    self.set_members(r, mem.clone());
                    self.parent[q as usize] = r;
                    continue;
                }
                if r < self.np_ {
                    gvol[r as usize] -= pvol[q as usize];
                }
                gvol[q as usize] = pvol[q as usize];
                if target >= 0 {
                    self.parent[q as usize] = target;
                    let mut tm = self.members_of(target);
                    tm.push(q);
                    self.set_members(target, tm);
                    if target < self.np_ {
                        gvol[target as usize] += pvol[q as usize];
                    }
                }
                moved += 1;
                break;
            }
        }
        moved
    }

    fn cs(&self, h: usize) -> (V3, V3) {
        if h < self.n_pf {
            return self.pcs[h];
        }
        // a leaf's face: computed where needed (a leaf face belongs to one node, whose
        // centre is cached; a hash map over millions of them costs more than it saves)
        let loc: Vec<V3> = self.poly(h).iter().map(|&v| self.pos[v as usize]).collect();
        let idx: Vec<usize> = (0..loc.len()).collect();
        face_cs(&loc, &idx)
    }

    /// poly_geom: the faces of fl that occur once, and their geometry (_core.poly_cell)
    fn poly_geom(&self, fl: &[FRef]) -> (Vec<i64>, Vec<V3>, Vec<V3>, f64, V3) {
        // the faces whose id occurs once (a node has a few dozen faces at most: compared
        // pairwise, no hash map)
        let keep: Vec<FRef> = if fl.len() <= 64 {
            fl.iter().copied().filter(|&(f, _)| fl.iter().filter(|&&(g, _)| g == f).count() == 1).collect()
        } else {
            let mut cnt: FxMap<i64, u32> = FxMap::default();
            for (fid, _) in fl {
                *cnt.entry(*fid).or_insert(0) += 1;
            }
            fl.iter().copied().filter(|(f, _)| cnt[f] == 1).collect()
        };
        let cs: Vec<(V3, V3)> = keep.iter().map(|&(_, h)| self.cs(h)).collect();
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
            let pv = crate::dot(*s, sub(*c, est));
            sv += pv;
            for j in 0..3 {
                acc[j] += pv * (0.75 * c[j] + 0.25 * est[j]);
            }
        }
        let vol = sv / 3.0;
        let cc = if vol > 0.0 { [acc[0] / sv, acc[1] / sv, acc[2] / sv] } else { est };
        let (c, s): (Vec<V3>, Vec<V3>) = cs.into_iter().unzip();
        (keep.iter().map(|(f, _)| *f).collect(), c, s, vol, cc)
    }

    /// the centre of node r (from the caches: shared read only, local filled)
    fn node_centre(&self, r: i64, shared: &FxMap<i64, V3>, local: &mut FxMap<i64, V3>) -> V3 {
        if let Some(c) = shared.get(&r).or_else(|| local.get(&r)) {
            return *c;
        }
        let fl = self.node_faces(r);
        let c = self.poly_geom(&fl).4;
        local.insert(r, c);
        c
    }

    fn merge_score(
        &self,
        fa: &[FRef],
        r_small: i64,
        r_target: i64,
        hcell: f64,
        shared: &FxMap<i64, V3>,
        local: &mut FxMap<i64, V3>,
        seen: &mut Vec<i64>,
        skew_lim: f64,
    ) -> Option<f64> {
        let mut fl = fa.to_vec();
        fl.extend(self.node_faces(r_target));
        let (keep, cf, sf, v, cc) = self.poly_geom(&fl);
        if v <= 0.0 {
            return None;
        }
        for i in 0..keep.len() {
            if einsum3(sf[i], sub(cf[i], cc)) <= 0.02 * norm(sf[i]) * hcell {
                return None;
            }
        }
        let me = [r_small, r_target];
        let mut cmin = f64::INFINITY;
        let mut any = false;
        for (i, &fid) in keep.iter().enumerate() {
            let nb = self.face_neighbour(fid, &me, seen);
            if nb < 0 && skew_lim > 0.0 {
                let h = fl.iter().find(|&&(f, _)| f == fid).map(|&(_, h)| h).unwrap();
                if boundary_skewness(self.pos, self.poly(h), cf[i], sf[i], cc) > skew_lim {
                    return None;
                }
            }
            if nb >= 0 {
                let c = self.node_centre(nb, shared, local);
                let d = sub(c, cc);
                let s = sf[i];
                if skew_lim > 0.0 {
                    let h = fl.iter().find(|&&(f, _)| f == fid).map(|&(_, h)| h).unwrap();
                    if face_skewness(self.pos, self.poly(h), cf[i], s, d, cc, 0.2) > skew_lim {
                        return None;
                    }
                }
                let x = mm3(d, s) / (mm3(d, d).sqrt() * mm3(s, s).sqrt() + 1e-300);
                if !any || x < cmin {
                    cmin = x;
                }
                any = true;
            }
        }
        if !any {
            return Some(1.0);
        }
        Some(if cmin < 1.0 { cmin } else { 1.0 })
    }
}

/// checkMesh's skewness of a face (vertices poly, centre fc, area vector s) between the centres
/// cc and cc + d: the face centre off the line between them, over the face's extent that way
/// (at least fmin of their distance: 0.2 between two cells; for a boundary face d is the
/// normal from cc to the face's plane and fmin 0.4, boundary_skewness)
fn face_skewness(pos: &[V3], poly: &[i64], fc: V3, s: V3, d: V3, cc: V3, fmin: f64) -> f64 {
    let cpf = sub(fc, cc);
    let t = mm3(s, cpf) / (mm3(s, d) + 1e-300);
    let sv = [cpf[0] - t * d[0], cpf[1] - t * d[1], cpf[2] - t * d[2]];
    let svn = mm3(sv, sv).sqrt();
    let svh = [sv[0] / (svn + 1e-300), sv[1] / (svn + 1e-300), sv[2] / (svn + 1e-300)];
    let mut fd = fmin * mm3(d, d).sqrt() + 1e-300;
    for &v in poly {
        fd = fd.max(mm3(svh, sub(pos[v as usize], fc)).abs());
    }
    svn / fd
}

/// checkMesh's skewness of a boundary face of the cell with centre cc
fn boundary_skewness(pos: &[V3], poly: &[i64], fc: V3, s: V3, cc: V3) -> f64 {
    let n = mm3(s, s).sqrt() + 1e-300;
    let u = [s[0] / n, s[1] / n, s[2] / n];
    let h = mm3(u, sub(fc, cc));
    face_skewness(pos, poly, fc, s, [u[0] * h, u[1] * h, u[2] * h], cc, 0.4)
}

type MergeOut = (Vec<i64>, Vec<(i64, Vec<i64>)>, Vec<(i64, Vec<i64>)>, Vec<f64>, usize, usize, usize);

/// merge_cells(points, pieces [faces], piece zone, bulk zone, cptr, fptr, fverts, f_key,
///             kb1, kb2, small, nsmall, gvol, hexvol, beta, piece h, cos_lim, skew_lim=0)
///   -> (parent, members [(root, pieces)], bulk_members [(leaf, pieces)], gvol, merged, rejected,
///       moved: the pieces moved after the merging for skew_lim, repair_skewed)
#[pyfunction]
#[pyo3(signature = (points, pieces, zone_of, bulk_zone, cptr, fptr, fverts, fkey, kb1, kb2, small, nsmall,
                    gvol, hexvol, beta, hpiece, cos_lim, skew_lim=0.0))]
#[allow(clippy::too_many_arguments)]
pub fn merge_cells(
    points: PyReadonlyArray2<f64>,
    pieces: Vec<Vec<Face>>,
    zone_of: Vec<i64>,
    bulk_zone: PyReadonlyArray1<i64>,
    cptr: PyReadonlyArray1<i64>,
    fptr: PyReadonlyArray1<i64>,
    fverts: PyReadonlyArray1<i64>,
    fkey: PyReadonlyArray1<i64>,
    kb1: PyReadonlyArray1<i64>,
    kb2: PyReadonlyArray1<i64>,
    small: Vec<i64>,
    nsmall: usize,
    gvol: Vec<f64>,
    hexvol: Vec<f64>,
    beta: f64,
    hpiece: Vec<f64>,
    cos_lim: f64,
    skew_lim: f64,
) -> PyResult<MergeOut> {
    let pos = crate::points_ref(&points)?;
    let (mut pf, mut pk, mut pvp, mut pv) = (vec![0i64], Vec::new(), vec![0i64], Vec::new());
    for fl in &pieces {
        for (fid, p) in fl {
            pk.push(*fid);
            pv.extend_from_slice(p);
            pvp.push(pv.len() as i64);
        }
        pf.push(pk.len() as i64);
    }
    merge_core(
        &pos, &pf, &pk, &pvp, &pv, &zone_of, bulk_zone.as_slice()?, cptr.as_slice()?, fptr.as_slice()?,
        fverts.as_slice()?, fkey.as_slice()?, kb1.as_slice()?, kb2.as_slice()?, &small, nsmall, gvol, &hexvol, beta,
        &hpiece, cos_lim, skew_lim,
    )
}

/// merge_cells with the pieces as flat arrays: piece i has the faces pfptr[i]..pfptr[i+1],
/// face f has the id pkey[f] and the vertices pverts[pvptr[f]..pvptr[f+1]]
#[pyfunction]
#[pyo3(signature = (points, pfptr, pkey, pvptr, pverts, zone_of, bulk_zone, cptr, fptr, fverts, fkey, kb1, kb2,
                    small, nsmall, gvol, hexvol, beta, hpiece, cos_lim, skew_lim=0.0))]
#[allow(clippy::too_many_arguments)]
pub fn merge_cells_csr(
    points: PyReadonlyArray2<f64>,
    pfptr: PyReadonlyArray1<i64>,
    pkey: PyReadonlyArray1<i64>,
    pvptr: PyReadonlyArray1<i64>,
    pverts: PyReadonlyArray1<i64>,
    zone_of: PyReadonlyArray1<i64>,
    bulk_zone: PyReadonlyArray1<i64>,
    cptr: PyReadonlyArray1<i64>,
    fptr: PyReadonlyArray1<i64>,
    fverts: PyReadonlyArray1<i64>,
    fkey: PyReadonlyArray1<i64>,
    kb1: PyReadonlyArray1<i64>,
    kb2: PyReadonlyArray1<i64>,
    small: PyReadonlyArray1<i64>,
    nsmall: usize,
    gvol: PyReadonlyArray1<f64>,
    hexvol: PyReadonlyArray1<f64>,
    beta: f64,
    hpiece: PyReadonlyArray1<f64>,
    cos_lim: f64,
    skew_lim: f64,
) -> PyResult<MergeOut> {
    let pos = crate::points_ref(&points)?;
    merge_core(
        &pos, pfptr.as_slice()?, pkey.as_slice()?, pvptr.as_slice()?, pverts.as_slice()?, zone_of.as_slice()?,
        bulk_zone.as_slice()?, cptr.as_slice()?, fptr.as_slice()?, fverts.as_slice()?, fkey.as_slice()?,
        kb1.as_slice()?, kb2.as_slice()?, small.as_slice()?, nsmall, gvol.as_slice()?.to_vec(), hexvol.as_slice()?,
        beta, hpiece.as_slice()?, cos_lim, skew_lim,
    )
}

#[allow(clippy::too_many_arguments)]
fn merge_core(
    pos: &[V3],
    pf: &[i64],
    pk: &[i64],
    pvp: &[i64],
    pv: &[i64],
    zone_of: &[i64],
    bz: &[i64],
    cp: &[i64],
    fp: &[i64],
    fv: &[i64],
    fk: &[i64],
    k1: &[i64],
    k2: &[i64],
    small: &[i64],
    nsmall: usize,
    gvol: Vec<f64>,
    hexvol: &[f64],
    beta: f64,
    hpiece: &[f64],
    cos_lim: f64,
    skew_lim: f64,
) -> PyResult<MergeOut> {
    let bad = |c: bool| if c { Err(pyo3::exceptions::PyValueError::new_err("inconsistent merge data")) } else { Ok(()) };
    bad(pf.is_empty() || pf[0] != 0 || pf.windows(2).any(|w| w[1] < w[0]) || *pf.last().unwrap() as usize != pk.len())?;
    bad(pvp.len() != pk.len() + 1 || pvp.windows(2).any(|w| w[1] < w[0]) || *pvp.last().unwrap_or(&0) as usize > pv.len())?;
    let np_ = pf.len() - 1;
    bad(zone_of.len() != np_ || gvol.len() != np_ || hexvol.len() != np_ || hpiece.len() != np_ || k1.len() != k2.len())?;
    bad(pv.par_iter().any(|&v| v < 0 || v as usize >= pos.len()))?;
    bad(fv.par_iter().any(|&v| v < 0 || v as usize >= pos.len()) || cp.len() != bz.len() + 1)?;
    bad(*cp.last().unwrap_or(&0) as usize >= fp.len() || fk.len() + 1 < fp.len() || *fp.last().unwrap_or(&0) as usize > fv.len())?;
    bad(small.iter().any(|&s| s < 0 || s as usize >= np_) || nsmall > small.len())?;
    bad(k1.iter().chain(k2.iter()).any(|&b| b >= bz.len() as i64))?;
    // face id -> pieces, sorted by id (stable: pieces in order)
    let mut fl_p: Vec<i64> = Vec::with_capacity(pk.len());
    for i in 0..np_ {
        for _ in pf[i]..pf[i + 1] {
            fl_p.push(i as i64);
        }
    }
    let mut idx: Vec<usize> = (0..pk.len()).collect();
    idx.par_sort_by_key(|&i| pk[i]);
    let occ_k: Vec<i64> = idx.iter().map(|&i| pk[i]).collect();
    let occ_p: Vec<i64> = idx.iter().map(|&i| fl_p[i]).collect();
    drop((fl_p, idx));
    // a table by face id where the ids are not too sparse (else the binary search)
    let occ_start: Option<Vec<u32>> = match (occ_k.first(), occ_k.last()) {
        (Some(&lo), Some(&hi)) if lo >= 0 && (hi as u64) < 4 * occ_k.len() as u64 + (1 << 26) && occ_k.len() < u32::MAX as usize => {
            let mut st = vec![0u32; hi as usize + 2];
            for &k in &occ_k {
                st[k as usize + 1] += 1;
            }
            for i in 1..st.len() {
                st[i] += st[i - 1];
            }
            Some(st)
        }
        _ => None,
    };
    let pcs: Vec<(V3, V3)> = (0..pk.len())
        .into_par_iter()
        .map(|f| {
            let loc: Vec<V3> = pv[pvp[f] as usize..pvp[f + 1] as usize].iter().map(|&v| pos[v as usize]).collect();
            let idx: Vec<usize> = (0..loc.len()).collect();
            face_cs(&loc, &idx)
        })
        .collect();
    let mut m = Merger {
        pos,
        pcs: &pcs,
        pf,
        pkey: pk,
        pvp,
        pv,
        n_pf: pk.len(),
        zone_of,
        bulk_zone: bz,
        cptr: cp,
        fptr: fp,
        fverts: fv,
        fkey: fk,
        kb1: k1,
        kb2: k2,
        np_: np_ as i64,
        occ_k: &occ_k,
        occ_p: &occ_p,
        occ_start: occ_start.as_deref(),
        parent: (0..np_ as i64).collect(),
        members: FxMap::default(),
        bulk_members: FxMap::default(),
    };
    let mut gvol = gvol;
    let pvol = gvol.clone(); // the pieces' own volumes
    let (mut merged, mut rejected) = (0usize, 0usize);
    // The greedy loop, in batches: the next pieces are evaluated in parallel against the
    // state at the start of the batch, then taken in order.  An evaluation reads the nodes
    // in its `seen` list only (their faces and the roots of their pieces) and a merge
    // changes two nodes (the merged piece and its partner): a piece whose evaluation read a
    // node changed by a merge of this batch is evaluated again.  The same answers as one by
    // one.  Node centres are cached across the evaluations (dropped when a node changes).
    let mut gcache: FxMap<i64, V3> = FxMap::default();
    // the batch: large enough to keep the threads busy, small enough that few of its
    // evaluations are spoilt by its merges (consecutive small pieces are often neighbours)
    let bmax: usize = 128;
    let mut q0 = 0;
    while q0 < small.len() {
        let q1 = (q0 + bmax).min(small.len());
        type Spec = Option<(i64, bool, Vec<i64>, Vec<(i64, V3)>)>;
        let spec: Vec<Spec> = {
            let (mr, gv, gc) = (&m, &gvol, &gcache);
            (q0..q1)
                .into_par_iter()
                .map(|qi| {
                    let pi = small[qi];
                    // skipped now: skipped later too (roots only get parents, volumes grow)
                    if mr.find_ro(pi) != pi || (qi < nsmall && gv[pi as usize] >= beta * hexvol[pi as usize]) {
                        return None;
                    }
                    let mut seen = Vec::new();
                    let mut local = FxMap::default();
                    let (b, a) = mr.evaluate(pi, hpiece[pi as usize], cos_lim, &mut seen, gc, &mut local);
                    Some((b, a, seen, local.into_iter().collect()))
                })
                .collect()
        };
        // the centres found hold at the start of the batch: cached before any merge
        for (_, _, _, loc) in spec.iter().flatten() {
            gcache.extend(loc.iter().copied());
        }
        let mut dirty: FxSet<i64> = FxSet::default();
        for qi in q0..q1 {
            let pi = small[qi];
            if m.find(pi) != pi || (qi < nsmall && gvol[pi as usize] >= beta * hexvol[pi as usize]) {
                continue;
            }
            let (best, any) = match &spec[qi - q0] {
                Some((b, a, seen, _)) if !seen.iter().any(|r| dirty.contains(r)) => (*b, *a),
                _ => {
                    let mut local = FxMap::default();
                    let r = m.evaluate(pi, hpiece[pi as usize], cos_lim, &mut Vec::new(), &gcache, &mut local);
                    gcache.extend(local);
                    r
                }
            };
            if best >= 0 {
                m.parent[pi as usize] = best;
                let mut mem = vec![pi];
                if let Some(x) = m.members.remove(&pi) {
                    mem.extend(x);
                }
                if best < np_ as i64 {
                    gvol[best as usize] += gvol[pi as usize];
                    m.members.entry(best).or_default().extend(mem);
                } else {
                    m.bulk_members.entry(best - np_ as i64).or_default().extend(mem);
                }
                gcache.remove(&best);
                gcache.remove(&pi);
                dirty.insert(pi);
                dirty.insert(best);
                merged += 1;
            } else if any {
                rejected += 1;
            }
        }
        q0 = q1;
    }
    let moved = if skew_lim > 0.0 { m.repair_skewed(hpiece, cos_lim, skew_lim, &mut gvol, &pvol) } else { 0 };
    let members: Vec<(i64, Vec<i64>)> = m.members.drain().collect();
    let bulk_members: Vec<(i64, Vec<i64>)> = m.bulk_members.drain().collect();
    Ok((m.parent, members, bulk_members, gvol, merged, rejected, moved))
}
