//! Kernels of the boundary layer iterations (layers.py): the Jacobi smoothing of the
//! displacement in the band of interior points (interior()) and the validity test of
//! the cells (_cells_bad()), in parallel.

use numpy::{IntoPyArray, PyArray1, PyArray2, PyReadonlyArray1, PyReadonlyArray2, PyReadonlyArray3};
use pyo3::prelude::*;
use rayon::prelude::*;

use std::borrow::Cow;

use crate::octree::einsum3;
use crate::{cell_cv_par, dot, face_cs, face_cs_com, points_ref, sub, vec3_array, V3};

fn err(msg: &str) -> PyErr {
    pyo3::exceptions::PyValueError::new_err(msg.to_string())
}

/// a 1-d array as a slice: borrowed when contiguous (no copy), else copied
pub(crate) fn slice_ref<'a, T: numpy::Element + Copy>(a: &'a PyReadonlyArray1<T>) -> Cow<'a, [T]> {
    match a.as_slice() {
        Ok(v) => Cow::Borrowed(v),
        Err(_) => Cow::Owned(a.as_array().iter().copied().collect()),
    }
}

/// indices (int64) as usize: the same bits, so borrowed when contiguous (no copy); a
/// negative index becomes a huge one (-1: usize::MAX), which the callers reject or take
/// for "none"
pub(crate) fn index_ref<'a>(a: &'a PyReadonlyArray1<i64>) -> Cow<'a, [usize]> {
    const _: () = assert!(std::mem::size_of::<usize>() == std::mem::size_of::<i64>());
    match a.as_slice() {
        // SAFETY: usize and i64 have the same size and alignment and every bit pattern is
        // a valid value of both; the slice keeps the borrow of the array
        Ok(v) => Cow::Borrowed(unsafe { std::slice::from_raw_parts(v.as_ptr() as *const usize, v.len()) }),
        Err(_) => Cow::Owned(a.as_array().iter().map(|&x| x as usize).collect()),
    }
}

fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}

/// cells_bad(points[n, 3], sizes[F], verts[sum sizes], owner[F], neighbour[nI], nC,
///           max_no[nI] or None, max_sk[F] or None, fixed[nC] or None, fixed_c[nC, 3] or None,
///           known[K] or None, known_cf[K, 3] or None, known_sf[K, 3] or None)
///     -> bad[nC]
///
/// neighbour may also be per face (length F, -1 for boundary faces, in any order); max_no
/// is then per face as well.
///
/// layers._cells_bad() over all faces given: cells with a non-positive volume or face
/// pyramid (checkMesh), a face more non-orthogonal than max_no [deg] or more skewed than
/// max_sk (quality.face_skewness).  Cells with fixed[c] take the centre fixed_c[c]
/// (only some of their faces are in the list) and are not tested for their volume.
/// The first K faces with known[f] take the centre and area vector known_cf[f] and
/// known_sf[f] (face_geometry() of their points, which do not move) instead of computing
/// them.
#[pyfunction]
#[pyo3(signature = (points, sizes, verts, owner, neighbour, n_cells, max_no=None, max_sk=None, fixed=None, fixed_c=None,
                    known=None, known_cf=None, known_sf=None))]
#[allow(clippy::too_many_arguments)]
pub fn cells_bad<'py>(
    py: Python<'py>,
    points: PyReadonlyArray2<'py, f64>,
    sizes: PyReadonlyArray1<'py, i64>,
    verts: PyReadonlyArray1<'py, i64>,
    owner: PyReadonlyArray1<'py, i64>,
    neighbour: PyReadonlyArray1<'py, i64>,
    n_cells: usize,
    max_no: Option<PyReadonlyArray1<'py, f64>>,
    max_sk: Option<PyReadonlyArray1<'py, f64>>,
    fixed: Option<PyReadonlyArray1<'py, bool>>,
    fixed_c: Option<PyReadonlyArray2<'py, f64>>,
    known: Option<PyReadonlyArray1<'py, bool>>,
    known_cf: Option<PyReadonlyArray2<'py, f64>>,
    known_sf: Option<PyReadonlyArray2<'py, f64>>,
) -> PyResult<Bound<'py, PyArray1<bool>>> {
    let pts = points_ref(&points)?;
    let n = sizes.as_array();
    let nf = n.len();
    let mut ptr = Vec::with_capacity(nf + 1);
    ptr.push(0usize);
    for &k in n.iter() {
        ptr.push(ptr.last().unwrap() + k as usize);
    }
    let vv = index_ref(&verts);
    if *ptr.last().unwrap() != vv.len() || vv.par_iter().any(|&x| x >= pts.len()) {
        return Err(err("inconsistent face list"));
    }
    let own = index_ref(&owner);
    // boundary faces: -1, which is usize::MAX
    let nei = index_ref(&neighbour);
    let ni = nei.len();
    if own.len() != nf || ni > nf || own.par_iter().any(|&c| c >= n_cells)
        || nei.par_iter().any(|&c| c >= n_cells && c != usize::MAX)
    {
        return Err(err("inconsistent owner / neighbour"));
    }
    let max_no: Option<std::borrow::Cow<[f64]>> = max_no.as_ref().map(slice_ref);
    let max_sk: Option<std::borrow::Cow<[f64]>> = max_sk.as_ref().map(slice_ref);
    if max_no.as_ref().is_some_and(|a| a.len() != ni) || max_sk.as_ref().is_some_and(|a| a.len() != nf) {
        return Err(err("limits must be per internal face (max_no) / per face (max_sk)"));
    }
    let fixed = match (&fixed, &fixed_c) {
        (Some(m), Some(c)) => {
            let (m, c) = (slice_ref(m), points_ref(c)?);
            if m.len() != n_cells || c.len() != n_cells {
                return Err(err("fixed cells must be per cell"));
            }
            Some((m, c))
        }
        (None, None) => None,
        _ => return Err(err("fixed and fixed_c go together")),
    };
    let known = match (&known, &known_cf, &known_sf) {
        (Some(m), Some(c), Some(s)) => {
            let (m, c, s) = (slice_ref(m), points_ref(c)?, points_ref(s)?);
            if m.len() > nf || c.len() != m.len() || s.len() != m.len() {
                return Err(err("known faces: known, known_cf and known_sf of one length, at most the faces"));
            }
            Some((m, c, s))
        }
        (None, None, None) => None,
        _ => return Err(err("known, known_cf and known_sf go together")),
    };
    // the cells bad with the faces' centres and areas as openfoam.org (com false: face_cs,
    // with the known faces) or openfoam.com (face_cs_com) have them
    let eval = |com: bool| -> Vec<bool> {
        let (cf, sf): (Vec<V3>, Vec<V3>) = (0..nf)
            .into_par_iter()
            .map(|i| match &known {
                Some((m, c, s)) if !com && i < m.len() && m[i] => (c[i], s[i]),
                _ if com => face_cs_com(&pts, &vv[ptr[i]..ptr[i + 1]]),
                _ => face_cs(&pts, &vv[ptr[i]..ptr[i + 1]]),
            })
            .unzip();
        // (the cells in parallel, each adding its faces in face order: the same sums)
        let (mut cc, vol) = cell_cv_par(n_cells, &own, &nei, &cf, &sf);
        let mut bad: Vec<bool> = vol.iter().map(|&v| v <= 0.0).collect();
        if let Some((m, c)) = &fixed {
            for i in 0..n_cells {
                if m[i] {
                    cc[i] = c[i];
                    bad[i] = false;
                }
            }
        }
        // per face: (owner bad, neighbour bad)
        let flags: Vec<(bool, bool)> = (0..nf)
            .into_par_iter()
            .map(|f| {
                let o = own[f];
                let s = sf[f];
                let mut bo = dot(s, sub(cf[f], cc[o])) <= 0.0;
                let mut bn = false;
                let inner = f < ni && nei[f] != usize::MAX;
                if inner {
                    bn = dot(s, sub(cc[nei[f]], cf[f])) <= 0.0;
                    if let Some(lim) = &max_no {
                        let d = sub(cc[nei[f]], cc[o]);
                        let c = dot(d, s) / (norm(d) * norm(s)).max(1e-300);
                        if c.clamp(-1.0, 1.0).acos().to_degrees() > lim[f] {
                            bo = true;
                            bn = true;
                        }
                    }
                }
                if let Some(lim) = &max_sk {
                    // quality.face_skewness with the limit: the upper bound first
                    let cpf = sub(cf[f], cc[o]);
                    let d = if inner {
                        sub(cc[nei[f]], cc[o])
                    } else {
                        let ms = norm(s).max(1e-300);
                        let nb = [s[0] / ms, s[1] / ms, s[2] / ms];
                        let t = dot(nb, cpf);
                        [nb[0] * t, nb[1] * t, nb[2] * t]
                    };
                    let a = dot(s, cpf) / (dot(s, d) + 1e-300);
                    let sv = [cpf[0] - a * d[0], cpf[1] - a * d[1], cpf[2] - a * d[2]];
                    let msv = norm(sv);
                    let fd = (if inner { 0.2 } else { 0.4 }) * norm(d);
                    let mut sk = msv / (fd + 1e-300);
                    if sk > lim[f] {
                        let q = msv + 1e-300;
                        let svh = [sv[0] / q, sv[1] / q, sv[2] / q];
                        let mut ext = f64::NEG_INFINITY;
                        for &v in &vv[ptr[f]..ptr[f + 1]] {
                            ext = ext.max(dot(svh, sub(pts[v], cf[f])).abs());
                        }
                        sk = msv / (fd.max(ext) + 1e-300);
                        if sk > lim[f] {
                            bo = true;
                            bn |= inner;
                        }
                    }
                }
                (bo, bn)
            })
            .collect();
        for (f, &(bo, bn)) in flags.iter().enumerate() {
            if bo {
                bad[own[f]] = true;
            }
            if bn {
                bad[nei[f]] = true;
            }
        }
        bad
    };
    // bad in either of OpenFOAM's two lines (#158: layer cells fine as openfoam.org has warped
    // faces had inverted pyramids in checkMesh v2606)
    let bad = py.detach(|| {
        let mut b = eval(false);
        for (x, y) in b.iter_mut().zip(eval(true)) {
            *x |= y;
        }
        b
    });
    Ok(bad.into_pyarray(py))
}

/// jacobi_band(indptr[n+1], indices[nnz], weights[nnz], c[n, 3], deg[n], proj_rows[k],
///             proj[k, 3, 3], n_iter) -> x[n, 3]
///
/// x starts at 0; each sweep x <- (A x + c) / deg (A: CSR matrix of the band, rows summed
/// in stored order as scipy does), then x[r] <- M x[r] at the rows with a projector.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn jacobi_band<'py>(
    py: Python<'py>,
    indptr: PyReadonlyArray1<'py, i64>,
    indices: PyReadonlyArray1<'py, i64>,
    weights: PyReadonlyArray1<'py, f64>,
    c: PyReadonlyArray2<'py, f64>,
    deg: PyReadonlyArray1<'py, f64>,
    proj_rows: PyReadonlyArray1<'py, i64>,
    proj: PyReadonlyArray3<'py, f64>,
    n_iter: usize,
) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let (ip, ix) = (index_ref(&indptr), index_ref(&indices));
    let (w, deg) = (slice_ref(&weights), slice_ref(&deg));
    let c = points_ref(&c)?;
    let n = c.len();
    if ip.len() != n + 1 || deg.len() != n || *ip.last().unwrap() != ix.len() || ix.len() != w.len()
        || ip.windows(2).any(|p| p[0] > p[1]) || ix.par_iter().any(|&j| j >= n)
    {
        return Err(pyo3::exceptions::PyValueError::new_err("inconsistent band matrix"));
    }
    let pa = proj.as_array();
    let pr = proj_rows.as_array();
    if pa.shape() != [pr.len(), 3, 3] {
        return Err(pyo3::exceptions::PyValueError::new_err("projectors must be [k, 3, 3]"));
    }
    // projector per row (None: free)
    let mut pid = vec![usize::MAX; n];
    for (k, &r) in pr.iter().enumerate() {
        let r = r as usize;
        if r >= n {
            return Err(pyo3::exceptions::PyValueError::new_err("projector row out of range"));
        }
        pid[r] = k;
    }
    let mats: Vec<[[f64; 3]; 3]> = (0..pr.len())
        .map(|k| {
            let mut m = [[0.0; 3]; 3];
            for (i, row) in m.iter_mut().enumerate() {
                for (j, v) in row.iter_mut().enumerate() {
                    *v = pa[[k, i, j]];
                }
            }
            m
        })
        .collect();
    let x = py.detach(|| {
        let mut x = vec![[0.0f64; 3]; n];
        let mut y = vec![[0.0f64; 3]; n];
        for _ in 0..n_iter {
            y.par_iter_mut().enumerate().for_each(|(i, yi)| {
                let mut s: V3 = [0.0; 3];
                for jj in ip[i]..ip[i + 1] {
                    let a = w[jj];
                    let xj = &x[ix[jj]];
                    s[0] += a * xj[0];
                    s[1] += a * xj[1];
                    s[2] += a * xj[2];
                }
                let d = deg[i];
                let v = [(s[0] + c[i][0]) / d, (s[1] + c[i][1]) / d, (s[2] + c[i][2]) / d];
                *yi = if pid[i] == usize::MAX {
                    v
                } else {
                    let m = &mats[pid[i]];
                    [
                        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
                        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
                        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
                    ]
                };
            });
            std::mem::swap(&mut x, &mut y);
        }
        x
    });
    vec3_array(py, x)
}

/// layer_faces(lev[nW, N+1], av[E], an[nA], wb[E], ga[E], cbase) ->
///     (sizes, verts, owner, neighbour, edge)
///
/// The faces of the layer cells (layers.py, _add_layers()): the active layer faces a
/// (an[a] points each, av: their points as wall point indices, face after face) give the
/// cells cbase + a N + (N - 1 - k) of layer k (0 at the wall); lev[w, k] is the point of
/// wall point w at level k (lev[w, N]: the moved wall point).  First the level faces of
/// k = 0..N-1 (neighbour -1 for k = 0), then for each k the side faces along the edges e
/// (av[e] to wb[e]; ga[e]: the active face across, -1: none) that are on the boundary or
/// whose face comes first: the quads, then the triangles with a collapsed first edge,
/// then those with a collapsed last edge (both collapsed: no face).  A side face points
/// out of its own cell, and an internal one is owned by the lower cell.  edge: the edge
/// of each side face (-1 for the level faces).
#[pyfunction]
#[allow(clippy::type_complexity)]
pub fn layer_faces<'py>(
    py: Python<'py>,
    lev: PyReadonlyArray2<'py, i64>,
    av: PyReadonlyArray1<'py, i64>,
    an: PyReadonlyArray1<'py, i64>,
    wb: PyReadonlyArray1<'py, i64>,
    ga: PyReadonlyArray1<'py, i64>,
    cbase: i64,
) -> PyResult<(
    Bound<'py, PyArray1<i64>>,
    Bound<'py, PyArray1<i64>>,
    Bound<'py, PyArray1<i64>>,
    Bound<'py, PyArray1<i64>>,
    Bound<'py, PyArray1<i64>>,
)> {
    let lv = lev.as_array();
    let (nw, n1) = (lv.nrows(), lv.ncols());
    if n1 < 2 {
        return Err(err("lev must have N + 1 >= 2 columns"));
    }
    let n = n1 - 1;
    let lv: Cow<[i64]> = match lev.as_slice() {
        Ok(v) => Cow::Borrowed(v),
        Err(_) => Cow::Owned(lv.iter().copied().collect()),
    };
    let (av, an, wb, ga) = (slice_ref(&av), slice_ref(&an), slice_ref(&wb), slice_ref(&ga));
    let ne = av.len();
    let na = an.len();
    if wb.len() != ne || ga.len() != ne || an.iter().map(|&k| k.max(0) as usize).sum::<usize>() != ne
        || an.iter().any(|&k| k < 0)
        || av.iter().chain(wb.iter()).any(|&w| w < 0 || w as usize >= nw)
        || ga.iter().any(|&g| g >= na as i64)
    {
        return Err(err("inconsistent layer faces"));
    }
    let out = py.detach(|| {
        let nn = n as i64;
        let lcell = |a: i64, k: usize| cbase + a * nn + (nn - 1 - k as i64);
        let at = |w: i64, k: usize| lv[w as usize * n1 + k];
        let mut fa_e = Vec::with_capacity(ne);
        for (a, &k) in an.iter().enumerate() {
            fa_e.extend(std::iter::repeat_n(a as i64, k as usize));
        }
        // (at most N faces per active face and per edge, of up to 4 points)
        let (nfa, nva) = (n * (na + ne), n * (ne + 4 * ne));
        let (mut sz, mut vs, mut ow, mut nb, mut ed) = (Vec::with_capacity(nfa), Vec::with_capacity(nva),
                                                        Vec::with_capacity(nfa), Vec::with_capacity(nfa),
                                                        Vec::with_capacity(nfa));
        // level faces
        for k in 0..n {
            let mut e = 0usize;
            for (a, &m) in an.iter().enumerate() {
                sz.push(m);
                for _ in 0..m {
                    vs.push(at(av[e], k));
                    e += 1;
                }
                ow.push(lcell(a as i64, k));
                nb.push(if k == 0 { -1 } else { lcell(a as i64, k - 1) });
                ed.push(-1);
            }
        }
        // side faces: (points, owner, neighbour) per kept edge, by shape
        let keep: Vec<usize> = (0..ne).filter(|&e| ga[e] < 0 || fa_e[e] < ga[e]).collect();
        let mut tri_a: Vec<(usize, [i64; 3], i64, i64)> = Vec::new();
        let mut tri_b: Vec<(usize, [i64; 3], i64, i64)> = Vec::new();
        for k in 0..n {
            tri_a.clear();
            tri_b.clear();
            for &e in &keep {
                let (wa, wbe) = (av[e], wb[e]);
                let mut q = [at(wa, k), at(wa, k + 1), at(wbe, k + 1), at(wbe, k)];
                let c1 = lcell(fa_e[e], k);
                let c2 = if ga[e] >= 0 { lcell(ga[e], k) } else { -1 };
                let (o2, n2) = if c2 >= 0 && c2 < c1 {
                    q.reverse();
                    (c2, c1)
                } else {
                    (c1, c2)
                };
                let (ca, cb) = (q[0] == q[1], q[2] == q[3]);
                if !ca && !cb {
                    sz.push(4);
                    vs.extend_from_slice(&q);
                    ow.push(o2);
                    nb.push(n2);
                    ed.push(e as i64);
                } else if ca && !cb {
                    tri_a.push((e, [q[0], q[2], q[3]], o2, n2));
                } else if !ca && cb {
                    tri_b.push((e, [q[0], q[1], q[2]], o2, n2));
                }
            }
            for &(e, t, o2, n2) in tri_a.iter().chain(tri_b.iter()) {
                sz.push(3);
                vs.extend_from_slice(&t);
                ow.push(o2);
                nb.push(n2);
                ed.push(e as i64);
            }
        }
        (sz, vs, ow, nb, ed)
    });
    let (sz, vs, ow, nb, ed) = out;
    Ok((sz.into_pyarray(py), vs.into_pyarray(py), ow.into_pyarray(py), nb.into_pyarray(py), ed.into_pyarray(py)))
}

/// gap_rows(x[n, 3], dirn[n, 3], h[n], r[n], po[m, 3], no[m, 3], idx[n, k]) -> width[n]
///
/// The candidates of layers._gap_width(): for each point x the smallest distance along
/// dirn to a point po[idx] (idx >= m: none) that lies ahead (0 < along <= r), within
/// max(0.6 along, 0.7 h) of the line and whose normal no faces back (no . dirn > 0.5);
/// inf if none.  The same arithmetic as the NumPy expressions there (np.einsum's order).
#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn gap_rows<'py>(
    py: Python<'py>,
    x: PyReadonlyArray2<'py, f64>,
    dirn: PyReadonlyArray2<'py, f64>,
    h: PyReadonlyArray1<'py, f64>,
    r: PyReadonlyArray1<'py, f64>,
    po: PyReadonlyArray2<'py, f64>,
    no: PyReadonlyArray2<'py, f64>,
    idx: PyReadonlyArray2<'py, i64>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let (x, d, po, no) = (points_ref(&x)?, points_ref(&dirn)?, points_ref(&po)?, points_ref(&no)?);
    let (h, r) = (slice_ref(&h), slice_ref(&r));
    let ia = idx.as_array();
    let (n, k) = (ia.nrows(), ia.ncols());
    let id: Cow<[i64]> = match idx.as_slice() {
        Ok(v) => Cow::Borrowed(v),
        Err(_) => Cow::Owned(ia.iter().copied().collect()),
    };
    if x.len() != n || d.len() != n || h.len() != n || r.len() != n || no.len() != po.len() {
        return Err(err("gap_rows: inconsistent sizes"));
    }
    let m = po.len();
    let w = py.detach(|| {
        (0..n)
            .into_par_iter()
            .map(|i| {
                let (xi, di) = (x[i], d[i]);
                let mut best = f64::INFINITY;
                for &j in &id[i * k..(i + 1) * k] {
                    if j < 0 || j as usize >= m {
                        continue;
                    }
                    let j = j as usize;
                    let v = sub(po[j], xi);
                    let al = einsum3(v, di);
                    if !(al > 0.0 && al <= r[i]) {
                        continue;
                    }
                    let q = [v[0] - al * di[0], v[1] - al * di[1], v[2] - al * di[2]];
                    let lat = (q[0] * q[0] + q[1] * q[1] + q[2] * q[2]).sqrt();      // np.linalg.norm
                    let facing = einsum3(no[j], di) > 0.5;
                    if facing && lat < (0.6 * al).max(0.7 * h[i]) && al < best {
                        best = al;
                    }
                }
                best
            })
            .collect::<Vec<f64>>()
    });
    Ok(w.into_pyarray(py))
}

/// slide_candidates(pw[n], pf[n], own_keys[k] (sorted), PW[.., 3], CfL[.., 3], mL[.., 3],
///                  dirn[.., 3], hw[..], cos_max) -> (pw, pf, s0, c)
///
/// The first filter of layers._slide_pairs() over the (wall point, layer face) pairs, in
/// their order: not one of the point's own faces (key pw nL + pf in own_keys), the point
/// on the fluid side of the face (s0 = (PW - CfL) . mL > -1e-6 hw) and the face at an
/// angle to the point's direction (|c| < cos_max, c = mL . dirn); np.einsum's order.
#[pyfunction]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub fn slide_candidates<'py>(
    py: Python<'py>,
    pw: PyReadonlyArray1<'py, i64>,
    pf: PyReadonlyArray1<'py, i64>,
    own_keys: PyReadonlyArray1<'py, i64>,
    pwx: PyReadonlyArray2<'py, f64>,
    cfl: PyReadonlyArray2<'py, f64>,
    ml: PyReadonlyArray2<'py, f64>,
    dirn: PyReadonlyArray2<'py, f64>,
    hw: PyReadonlyArray1<'py, f64>,
    cos_max: f64,
) -> PyResult<(
    Bound<'py, PyArray1<i64>>,
    Bound<'py, PyArray1<i64>>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
)> {
    let (pw, pf, ok_) = (slice_ref(&pw), slice_ref(&pf), slice_ref(&own_keys));
    let (px, cf, m, d) = (points_ref(&pwx)?, points_ref(&cfl)?, points_ref(&ml)?, points_ref(&dirn)?);
    let hw = slice_ref(&hw);
    let (nw, nl) = (px.len(), cf.len());
    if pf.len() != pw.len() || m.len() != nl || d.len() != nw || hw.len() != nw
        || pw.iter().any(|&w| w < 0 || w as usize >= nw)
        || pf.iter().any(|&f| f < 0 || f as usize >= nl)
    {
        return Err(err("slide_candidates: inconsistent input"));
    }
    let nl64 = nl as i64;
    let out: Vec<(i64, i64, f64, f64)> = py.detach(|| {
        pw.par_iter()
            .zip(pf.par_iter())
            .filter_map(|(&w, &f)| {
                let key = w * nl64 + f;
                if ok_.binary_search(&key).is_ok() {
                    return None;
                }
                let (wu, fu) = (w as usize, f as usize);
                let s0 = einsum3(sub(px[wu], cf[fu]), m[fu]);
                let c = einsum3(m[fu], d[wu]);
                if s0 > -1e-6 * hw[wu] && c.abs() < cos_max {
                    Some((w, f, s0, c))
                } else {
                    None
                }
            })
            .collect()
    });
    let (mut a, mut b, mut s, mut c) = (Vec::with_capacity(out.len()), Vec::with_capacity(out.len()),
                                        Vec::with_capacity(out.len()), Vec::with_capacity(out.len()));
    for (w, f, s0, cc) in out {
        a.push(w);
        b.push(f);
        s.push(s0);
        c.push(cc);
    }
    Ok((a.into_pyarray(py), b.into_pyarray(py), s.into_pyarray(py), c.into_pyarray(py)))
}

/// slide_sweep(cur[k], pw[n], pf[n], s0[n], PW[.., 3], D[.., 3], CfL[.., 3], mL[.., 3],
///             cF[..], radL[..], T[..], kap) -> (a, need)
///
/// One sweep of layers._slide() over the live pairs cur: the moved point q = PW + D of
/// pair i is closer to the plane of its face than cF + kap s0 by need, projects onto the
/// face (within 1.05 radL of its centre) and need > 1e-3 T: the pairs a (in the order of
/// cur) and their need.  The same arithmetic as the NumPy expressions there.
#[pyfunction]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub fn slide_sweep<'py>(
    py: Python<'py>,
    cur: PyReadonlyArray1<'py, i64>,
    pw: PyReadonlyArray1<'py, i64>,
    pf: PyReadonlyArray1<'py, i64>,
    s0: PyReadonlyArray1<'py, f64>,
    pwx: PyReadonlyArray2<'py, f64>,
    disp: PyReadonlyArray2<'py, f64>,
    cfl: PyReadonlyArray2<'py, f64>,
    ml: PyReadonlyArray2<'py, f64>,
    cfv: PyReadonlyArray1<'py, f64>,
    radl: PyReadonlyArray1<'py, f64>,
    t: PyReadonlyArray1<'py, f64>,
    kap: f64,
) -> PyResult<(Bound<'py, PyArray1<i64>>, Bound<'py, PyArray1<f64>>)> {
    let (cur, pw, pf, s0) = (slice_ref(&cur), slice_ref(&pw), slice_ref(&pf), slice_ref(&s0));
    let (px, dd, cc, m) = (points_ref(&pwx)?, points_ref(&disp)?, points_ref(&cfl)?, points_ref(&ml)?);
    let (cfv, radl, t) = (slice_ref(&cfv), slice_ref(&radl), slice_ref(&t));
    let (nw, nl, np_) = (px.len(), cc.len(), pw.len());
    if pf.len() != np_ || s0.len() != np_ || dd.len() != nw || t.len() != nw || m.len() != nl
        || cfv.len() != nl || radl.len() != nl
        || cur.iter().any(|&i| i < 0 || i as usize >= np_)
        || pw.iter().any(|&w| w < 0 || w as usize >= nw)
        || pf.iter().any(|&f| f < 0 || f as usize >= nl)
    {
        return Err(err("slide_sweep: inconsistent input"));
    }
    let out: Vec<(i64, f64)> = py.detach(|| {
        cur.par_iter()
            .filter_map(|&i| {
                let (w, f) = (pw[i as usize] as usize, pf[i as usize] as usize);
                let q = [px[w][0] + dd[w][0], px[w][1] + dd[w][1], px[w][2] + dd[w][2]];
                let s1 = einsum3(sub(q, cc[f]), m[f]);
                let need = cfv[f] + kap * s0[i as usize] - s1;
                let foot = [q[0] - s1 * m[f][0], q[1] - s1 * m[f][1], q[2] - s1 * m[f][2]];
                let e = sub(foot, cc[f]);
                let on = (e[0] * e[0] + e[1] * e[1] + e[2] * e[2]).sqrt() <= 1.05 * radl[f];
                if on && need > 1e-3 * t[w] {
                    Some((i, need))
                } else {
                    None
                }
            })
            .collect()
    });
    let (a, nd): (Vec<i64>, Vec<f64>) = out.into_iter().unzip();
    Ok((a.into_pyarray(py), nd.into_pyarray(py)))
}

/// taper(t[n], a[m], b[m], sw[m], max_iter) -> t
///
/// layers._add_layers() taper(): t[a] <- min(t[a], t[b] + sw) over all edges at once, then
/// t[b] <- min(t[b], t[a] + sw) with the new t, until t no longer changes (at most max_iter
/// times).  NaN propagates as in np.minimum.
#[pyfunction]
pub fn taper<'py>(
    py: Python<'py>,
    t: PyReadonlyArray1<'py, f64>,
    a: PyReadonlyArray1<'py, i64>,
    b: PyReadonlyArray1<'py, i64>,
    sw: PyReadonlyArray1<'py, f64>,
    max_iter: usize,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let mut t: Vec<f64> = t.as_array().to_vec();
    let (a, b, sw) = (index_ref(&a), index_ref(&b), slice_ref(&sw));
    let n = t.len();
    if b.len() != a.len() || sw.len() != a.len() || a.iter().chain(b.iter()).any(|&i| i >= n) {
        return Err(err("taper: inconsistent edges"));
    }
    let minf = |x: f64, y: f64| if x.is_nan() || y.is_nan() { f64::NAN } else if y < x { y } else { x };
    let t = py.detach(|| {
        let mut cand = vec![f64::INFINITY; n];
        let mut hit = vec![false; n];
        let mut pass = |t: &mut Vec<f64>, to: &[usize], from: &[usize]| {
            // the candidates from the values before this pass, then the minimum
            for e in 0..to.len() {
                let v = t[from[e]] + sw[e];
                let u = to[e];
                cand[u] = if hit[u] { minf(cand[u], v) } else { v };
                hit[u] = true;
            }
            for e in 0..to.len() {
                let u = to[e];
                if hit[u] {
                    t[u] = minf(t[u], cand[u]);
                    hit[u] = false;
                }
            }
        };
        for _ in 0..max_iter {
            let t0 = t.clone();
            pass(&mut t, &a, &b);
            pass(&mut t, &b, &a);
            if t.iter().zip(t0.iter()).all(|(x, y)| x == y) {
                break;
            }
        }
        t
    });
    Ok(t.into_pyarray(py))
}

/// gather_idx(ptr[F+1], faces[k]) -> idx: the positions ptr[f]..ptr[f+1] of the points of
/// the faces, face after face (layers._gather_idx)
#[pyfunction]
pub fn gather_idx<'py>(
    py: Python<'py>,
    ptr: PyReadonlyArray1<'py, i64>,
    faces: PyReadonlyArray1<'py, i64>,
) -> PyResult<Bound<'py, PyArray1<i64>>> {
    let (ptr, faces) = (slice_ref(&ptr), slice_ref(&faces));
    let nf = ptr.len().saturating_sub(1);
    if faces.iter().any(|&f| f < 0 || f as usize >= nf)
        || faces.iter().any(|&f| ptr[f as usize + 1] < ptr[f as usize])
    {
        return Err(err("gather_idx: face out of range"));
    }
    let out = py.detach(|| {
        let tot: i64 = faces.iter().map(|&f| ptr[f as usize + 1] - ptr[f as usize]).sum();
        let mut out = Vec::with_capacity(tot as usize);
        for &f in faces.iter() {
            out.extend(ptr[f as usize]..ptr[f as usize + 1]);
        }
        out
    });
    Ok(out.into_pyarray(py))
}
