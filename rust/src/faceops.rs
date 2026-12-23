//! Per-face reductions over the octree faces' vertex lists, in one parallel pass
//! instead of several NumPy reduceat passes over every face vertex.

use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1};
use pyo3::prelude::*;
use rayon::prelude::*;

/// (vertices with phi < 0, > 0, == 0) of every face (fptr, fverts)
#[pyfunction]
#[allow(clippy::type_complexity)]
pub fn face_sign_counts<'py>(
    py: Python<'py>,
    phi: PyReadonlyArray1<'py, f64>,
    fptr: PyReadonlyArray1<'py, i64>,
    fverts: PyReadonlyArray1<'py, i64>,
) -> PyResult<(Bound<'py, PyArray1<i32>>, Bound<'py, PyArray1<i32>>, Bound<'py, PyArray1<i32>>)> {
    let (phi, fp, fv) = (phi.as_slice()?, fptr.as_slice()?, fverts.as_slice()?);
    if fp.is_empty() || *fp.last().unwrap() as usize > fv.len() || fv.par_iter().any(|&v| v < 0 || v as usize >= phi.len()) {
        return Err(pyo3::exceptions::PyValueError::new_err("inconsistent face arrays"));
    }
    let r: Vec<(i32, i32, i32)> = py.detach(|| {
        (0..fp.len() - 1)
            .into_par_iter()
            .map(|f| {
                let (mut n, mut p, mut z) = (0, 0, 0);
                for &v in &fv[fp[f] as usize..fp[f + 1] as usize] {
                    let x = phi[v as usize];
                    if x < 0.0 {
                        n += 1;
                    } else if x > 0.0 {
                        p += 1;
                    } else if x == 0.0 {
                        z += 1;
                    }
                }
                (n, p, z)
            })
            .collect()
    });
    let (mut a, mut b, mut c) = (Vec::with_capacity(r.len()), Vec::with_capacity(r.len()), Vec::with_capacity(r.len()));
    for (n, p, z) in r {
        a.push(n);
        b.push(p);
        c.push(z);
    }
    Ok((a.into_pyarray(py), b.into_pyarray(py), c.into_pyarray(py)))
}

/// np.minimum.at(out, fverts, np.repeat(val, face sizes)) on out = full(n, inf)
#[pyfunction]
pub fn vertex_min<'py>(
    py: Python<'py>,
    n: usize,
    fptr: PyReadonlyArray1<'py, i64>,
    fverts: PyReadonlyArray1<'py, i64>,
    val: PyReadonlyArray1<'py, f64>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let (fp, fv, val) = (fptr.as_slice()?, fverts.as_slice()?, val.as_slice()?);
    if fp.len() != val.len() + 1 || *fp.last().unwrap_or(&0) as usize > fv.len() || fv.par_iter().any(|&v| v < 0 || v as usize >= n) {
        return Err(pyo3::exceptions::PyValueError::new_err("inconsistent face arrays"));
    }
    let mut out = vec![f64::INFINITY; n];
    for f in 0..val.len() {
        let x = val[f];
        for &v in &fv[fp[f] as usize..fp[f + 1] as usize] {
            let o = &mut out[v as usize];
            // np.minimum: a NaN wins
            if x < *o || x.is_nan() {
                *o = x;
            }
        }
    }
    Ok(out.into_pyarray(py))
}

/// (np.minimum.at(full(n, inf), corners, repeat(size, 8)), the same with np.maximum.at
/// on zeros): the smallest and largest size of the leaves at each vertex
#[pyfunction]
pub fn corner_minmax<'py>(
    py: Python<'py>,
    n: usize,
    corners: numpy::PyReadonlyArray2<'py, i64>,
    size: PyReadonlyArray1<'py, f64>,
) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
    let (c, h) = (corners.as_slice()?, size.as_slice()?);
    let k = corners.as_array().ncols();
    if c.len() != k * h.len() || c.par_iter().any(|&v| v < 0 || v as usize >= n) {
        return Err(pyo3::exceptions::PyValueError::new_err("inconsistent corner arrays"));
    }
    let mut lo = vec![f64::INFINITY; n];
    let mut hi = vec![0.0f64; n];
    py.detach(|| {
        for (i, &x) in h.iter().enumerate() {
            for &v in &c[k * i..k * (i + 1)] {
                let v = v as usize;
                // np.minimum / np.maximum: a NaN wins
                if x < lo[v] || x.is_nan() {
                    lo[v] = x;
                }
                if x > hi[v] || x.is_nan() {
                    hi[v] = x;
                }
            }
        }
    });
    Ok((lo.into_pyarray(py), hi.into_pyarray(py)))
}

/// np.logical_or.reduceat(mask, ptr[:-1]) for ptr strictly increasing from 0 to
/// len(mask): per segment ptr[i]..ptr[i+1], whether some entry is set
#[pyfunction]
pub fn seg_any<'py>(py: Python<'py>, mask: PyReadonlyArray1<'py, bool>, ptr: PyReadonlyArray1<'py, i64>) -> PyResult<Bound<'py, PyArray1<bool>>> {
    let (m, p) = (mask.as_slice()?, ptr.as_slice()?);
    if p.is_empty() || p[0] != 0 || *p.last().unwrap() as usize != m.len() || p.par_windows(2).any(|w| w[1] <= w[0]) {
        return Err(pyo3::exceptions::PyValueError::new_err("segments must be non-empty and cover the mask"));
    }
    let r: Vec<bool> = py.detach(|| (0..p.len() - 1).into_par_iter().map(|i| m[p[i] as usize..p[i + 1] as usize].contains(&true)).collect());
    Ok(r.into_pyarray(py))
}

/// per leaf: the OR of flag(v) over the vertex occurrences of its faces
/// (vptr[i]..vptr[i+1] the leaf's occurrences, all non-empty); one read of fverts, the
/// vertex ids checked as they are read (an id >= n or < 0: an error)
fn leaf_or(py: Python<'_>, n: usize, vp: &[i64], fv: &[i64], flag: impl Fn(usize) -> u8 + Sync) -> PyResult<Vec<u8>> {
    let bad = || pyo3::exceptions::PyValueError::new_err("inconsistent leaf arrays");
    if vp.is_empty() || vp[0] < 0 || *vp.last().unwrap() as usize > fv.len() || vp.par_windows(2).any(|w| w[1] <= w[0]) {
        return Err(bad());
    }
    let r: Vec<u8> = py.detach(|| {
        (0..vp.len() - 1)
            .into_par_iter()
            .map(|c| {
                let mut f = 0u8;
                for &v in &fv[vp[c] as usize..vp[c + 1] as usize] {
                    if v < 0 || v as usize >= n {
                        return 0xff;
                    }
                    f |= flag(v as usize);
                }
                f & 0x7f
            })
            .collect()
    });
    if r.par_iter().any(|&f| f == 0xff) {
        return Err(bad());
    }
    Ok(r)
}

/// per leaf: some vertex occurrence of its faces in the mask
/// (np.logical_or.reduceat(mask[fverts], vptr[:-1]) with vptr[i]..vptr[i+1] the leaf's
/// occurrences, all non-empty)
#[pyfunction]
pub fn leaf_any<'py>(
    py: Python<'py>,
    mask: PyReadonlyArray1<'py, bool>,
    vptr: PyReadonlyArray1<'py, i64>,
    fverts: PyReadonlyArray1<'py, i64>,
) -> PyResult<Bound<'py, PyArray1<bool>>> {
    let (m, vp, fv) = (mask.as_slice()?, vptr.as_slice()?, fverts.as_slice()?);
    let r = leaf_or(py, m.len(), vp, fv, |v| m[v] as u8)?;
    Ok(r.into_par_iter().map(|f| f != 0).collect::<Vec<bool>>().into_pyarray(py))
}

/// per leaf: leaf_any(a) & ~leaf_any(b) & leaf_any(c), in one pass
#[pyfunction]
pub fn leaf_lost<'py>(
    py: Python<'py>,
    a: PyReadonlyArray1<'py, bool>,
    b: PyReadonlyArray1<'py, bool>,
    c: PyReadonlyArray1<'py, bool>,
    vptr: PyReadonlyArray1<'py, i64>,
    fverts: PyReadonlyArray1<'py, i64>,
) -> PyResult<Bound<'py, PyArray1<bool>>> {
    let (a, b, c, vp, fv) = (a.as_slice()?, b.as_slice()?, c.as_slice()?, vptr.as_slice()?, fverts.as_slice()?);
    if a.len() != b.len() || a.len() != c.len() {
        return Err(pyo3::exceptions::PyValueError::new_err("masks differ in length"));
    }
    let r = leaf_or(py, a.len(), vp, fv, |v| a[v] as u8 | (b[v] as u8) << 1 | (c[v] as u8) << 2)?;
    Ok(r.into_par_iter().map(|f| f & 1 != 0 && f & 2 == 0 && f & 4 != 0).collect::<Vec<bool>>().into_pyarray(py))
}

/// The hanging vertices idx follow their parents par[i] (four ids, the face corners;
/// par[i, 2] == par[i, 0] on an edge): pts[idx] = the face centre
/// (((p0 + p1) + p2) + p3) / 4 or the edge midpoint 0.5 * (p0 + p1), all read before any
/// is written, as NumPy rounds them (mean(1) / 0.5 * (a + b)).  Returns where the vertex moved (np.linalg.norm(new - old) > 0).
#[pyfunction]
pub fn hang_follow<'py>(
    py: Python<'py>,
    mut pts: numpy::PyReadwriteArray2<'py, f64>,
    idx: PyReadonlyArray1<'py, i64>,
    par: numpy::PyReadonlyArray2<'py, i64>,
) -> PyResult<Bound<'py, PyArray1<bool>>> {
    let idx = idx.as_slice()?;
    let par = par.as_slice()?;
    let bad = |m: &str| pyo3::exceptions::PyValueError::new_err(m.to_string());
    if pts.as_array().shape()[1] != 3 {
        return Err(bad("pts must have shape (n, 3)"));
    }
    let p = pts.as_slice_mut().map_err(|_| bad("pts must be C-contiguous"))?;
    let n = p.len() / 3;
    if par.len() != 4 * idx.len() || idx.iter().chain(par.iter()).any(|&v| v < 0 || v as usize >= n) {
        return Err(bad("inconsistent hanging arrays"));
    }
    let (new, ch): (Vec<[f64; 3]>, Vec<bool>) = py.detach(|| {
        let p: &[f64] = p;
        (0..idx.len())
            .into_par_iter()
            .map(|i| {
                let q = |v: i64, k: usize| p[3 * v as usize + k];
                let (a, b, c, e) = (par[4 * i], par[4 * i + 1], par[4 * i + 2], par[4 * i + 3]);
                let x: [f64; 3] = if c != a {
                    std::array::from_fn(|k| (((q(a, k) + q(b, k)) + q(c, k)) + q(e, k)) / 4.0)
                } else {
                    std::array::from_fn(|k| 0.5 * (q(a, k) + q(b, k)))
                };
                let j = idx[i];
                let d: [f64; 3] = std::array::from_fn(|k| x[k] - q(j, k));
                (x, (d[0] * d[0] + d[1] * d[1]) + d[2] * d[2] > 0.0)
            })
            .unzip()
    });
    for (i, &j) in idx.iter().enumerate() {
        p[3 * j as usize..3 * j as usize + 3].copy_from_slice(&new[i]);
    }
    Ok(ch.into_pyarray(py))
}

/// the vertices (sorted, once each) of the leaves in leaf_mask that are in vmask (all
/// when vmask is None): unique(fverts[occ][vmask[fverts[occ]]]) with occ the leaves'
/// vertex occurrences (vptr[i]..vptr[i+1])
#[pyfunction]
#[pyo3(signature = (leaf_mask, vptr, fverts, vmask=None))]
pub fn leaf_vertices<'py>(
    py: Python<'py>,
    leaf_mask: PyReadonlyArray1<'py, bool>,
    vptr: PyReadonlyArray1<'py, i64>,
    fverts: PyReadonlyArray1<'py, i64>,
    vmask: Option<PyReadonlyArray1<'py, bool>>,
) -> PyResult<Bound<'py, PyArray1<i64>>> {
    let (lm, vp, fv) = (leaf_mask.as_slice()?, vptr.as_slice()?, fverts.as_slice()?);
    let vm = match &vmask {
        Some(m) => Some(m.as_slice()?),
        None => None,
    };
    if vp.len() != lm.len() + 1 || *vp.last().unwrap_or(&0) as usize > fv.len()
        || vp.par_windows(2).any(|w| w[1] < w[0])
        || vm.is_some_and(|m| fv.par_iter().any(|&v| v < 0 || v as usize >= m.len()))
    {
        return Err(pyo3::exceptions::PyValueError::new_err("inconsistent leaf arrays"));
    }
    let mut out: Vec<i64> = py.detach(|| {
        let mut v: Vec<i64> = (0..lm.len())
            .into_par_iter()
            .filter(|&c| lm[c])
            .flat_map_iter(|c| {
                fv[vp[c] as usize..vp[c + 1] as usize].iter().copied().filter(move |&x| vm.is_none_or(|m| m[x as usize]))
            })
            .collect();
        v.par_sort_unstable();
        v
    });
    out.dedup();
    Ok(out.into_pyarray(py))
}

/// per leaf: the smallest value at the vertex occurrences of its faces
/// (np.minimum.reduceat over the faces, then over the leaves; vptr[i]..vptr[i+1] the
/// leaf's occurrences, all non-empty).  NaN wins, as in np.minimum.
#[pyfunction]
pub fn leaf_min<'py>(
    py: Python<'py>,
    vals: PyReadonlyArray1<'py, f64>,
    vptr: PyReadonlyArray1<'py, i64>,
    fverts: PyReadonlyArray1<'py, i64>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let (x, vp, fv) = (vals.as_slice()?, vptr.as_slice()?, fverts.as_slice()?);
    if vp.is_empty() || *vp.last().unwrap() as usize > fv.len() || vp.par_windows(2).any(|w| w[1] <= w[0])
        || fv.par_iter().any(|&v| v < 0 || v as usize >= x.len())
    {
        return Err(pyo3::exceptions::PyValueError::new_err("inconsistent leaf arrays"));
    }
    let r: Vec<f64> = py.detach(|| {
        (0..vp.len() - 1)
            .into_par_iter()
            .map(|c| {
                let mut m = f64::INFINITY;
                for &v in &fv[vp[c] as usize..vp[c + 1] as usize] {
                    let y = x[v as usize];
                    if y.is_nan() || m.is_nan() {
                        m = f64::NAN;
                    } else if y < m {
                        m = y;
                    }
                }
                m
            })
            .collect()
    });
    Ok(r.into_pyarray(py))
}

/// per leaf of `leaves`: the mean of the points at the vertex occurrences of its faces,
/// added in order from 0 and divided by their number (np.bincount per coordinate, then
/// divided by the counts)
#[pyfunction]
pub fn leaf_mean<'py>(
    py: Python<'py>,
    points: numpy::PyReadonlyArray2<'py, f64>,
    leaves: PyReadonlyArray1<'py, i64>,
    vptr: PyReadonlyArray1<'py, i64>,
    fverts: PyReadonlyArray1<'py, i64>,
) -> PyResult<Bound<'py, numpy::PyArray2<f64>>> {
    let p = crate::points(&points)?;
    let (lv, vp, fv) = (leaves.as_slice()?, vptr.as_slice()?, fverts.as_slice()?);
    if lv.iter().any(|&c| c < 0 || c as usize + 1 >= vp.len()) || *vp.last().unwrap_or(&0) as usize > fv.len()
        || fv.par_iter().any(|&v| v < 0 || v as usize >= p.len())
    {
        return Err(pyo3::exceptions::PyValueError::new_err("inconsistent leaf arrays"));
    }
    let r: Vec<crate::V3> = py.detach(|| {
        lv.par_iter()
            .map(|&c| {
                let occ = &fv[vp[c as usize] as usize..vp[c as usize + 1] as usize];
                let mut s = [0.0f64; 3];
                for &v in occ {
                    for k in 0..3 {
                        s[k] += p[v as usize][k];
                    }
                }
                let n = occ.len() as f64;
                [s[0] / n, s[1] / n, s[2] / n]
            })
            .collect()
    });
    crate::vec3_array(py, r)
}

/// piece_geometry(points, pfptr, pvptr, pverts, h per piece) -> (volume, bad) per piece:
/// the piece geometry of mesher.generate's merging stage (face centres and area vectors
/// as quality.face_geometry, sums per piece in face order as np.bincount, einsum rows
/// as (p0 + p2) + p1, norms as sqrt((x0^2 + x1^2) + x2^2)); bad: some face does not
/// clearly see the centre
#[pyfunction]
pub fn piece_geometry<'py>(
    py: Python<'py>,
    points: numpy::PyReadonlyArray2<'py, f64>,
    pfptr: PyReadonlyArray1<'py, i64>,
    pvptr: PyReadonlyArray1<'py, i64>,
    pverts: PyReadonlyArray1<'py, i64>,
    hp: PyReadonlyArray1<'py, f64>,
) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<bool>>)> {
    use crate::octree::einsum3;
    let p = crate::points(&points)?;
    let (pf, vp, pv, hp) = (pfptr.as_slice()?, pvptr.as_slice()?, pverts.as_slice()?, hp.as_slice()?);
    let n = pf.len().saturating_sub(1);
    if hp.len() != n || *pf.last().unwrap_or(&0) as usize + 1 > vp.len() || *vp.last().unwrap_or(&0) as usize > pv.len()
        || pv.par_iter().any(|&v| v < 0 || v as usize >= p.len())
    {
        return Err(pyo3::exceptions::PyValueError::new_err("inconsistent piece arrays"));
    }
    let r: Vec<(f64, bool)> = py.detach(|| {
        (0..n)
            .into_par_iter()
            .map(|i| {
                let faces = pf[i] as usize..pf[i + 1] as usize;
                let cs: Vec<(crate::V3, crate::V3)> = faces
                    .clone()
                    .map(|f| {
                        let idx: Vec<usize> = pv[vp[f] as usize..vp[f + 1] as usize].iter().map(|&v| v as usize).collect();
                        crate::face_cs(&p, &idx)
                    })
                    .collect();
                let cnt = cs.len().max(1) as f64;
                let mut est = [0.0f64; 3];
                for (c, _) in &cs {
                    for k in 0..3 {
                        est[k] += c[k];
                    }
                }
                for e in est.iter_mut() {
                    *e /= cnt;
                }
                let mut vol = 0.0f64;
                let mut w = [0.0f64; 3];
                for (c, s) in &cs {
                    let pvf = einsum3(*s, crate::sub(*c, est));
                    vol += pvf;
                    for k in 0..3 {
                        w[k] += pvf * (0.75 * c[k] + 0.25 * est[k]);
                    }
                }
                let vol = vol / 3.0;
                let den = if vol.abs() > 0.0 { 3.0 * vol } else { 1.0 };
                let cc = [w[0] / den, w[1] / den, w[2] / den];
                let bad = cs.iter().any(|(c, s)| {
                    let nrm = ((s[0] * s[0] + s[1] * s[1]) + s[2] * s[2]).sqrt();
                    einsum3(*s, crate::sub(*c, cc)) < 0.05 * nrm * hp[i]
                });
                (vol, bad)
            })
            .collect()
    });
    let (vol, bad): (Vec<f64>, Vec<bool>) = r.into_iter().unzip();
    Ok((vol.into_pyarray(py), bad.into_pyarray(py)))
}

/// the centre of piece i as piece_geometry has it (faces pf[i]..pf[i+1])
fn piece_centre(p: &[crate::V3], pf: &[i64], vp: &[i64], pv: &[i64], i: usize) -> crate::V3 {
    use crate::octree::einsum3;
    let cs: Vec<(crate::V3, crate::V3)> = (pf[i] as usize..pf[i + 1] as usize)
        .map(|f| {
            let idx: Vec<usize> = pv[vp[f] as usize..vp[f + 1] as usize].iter().map(|&v| v as usize).collect();
            crate::face_cs(p, &idx)
        })
        .collect();
    let cnt = cs.len().max(1) as f64;
    let mut est = [0.0f64; 3];
    for (c, _) in &cs {
        for k in 0..3 {
            est[k] += c[k];
        }
    }
    for e in est.iter_mut() {
        *e /= cnt;
    }
    let mut vol = 0.0f64;
    let mut w = [0.0f64; 3];
    for (c, s) in &cs {
        let pvf = einsum3(*s, crate::sub(*c, est));
        vol += pvf;
        for k in 0..3 {
            w[k] += pvf * (0.75 * c[k] + 0.25 * est[k]);
        }
    }
    if vol > 0.0 {
        [w[0] / vol, w[1] / vol, w[2] / vol]
    } else {
        est
    }
}

/// nonorth_pieces(points, pfptr, pvptr, pverts, other, leaf, lvptr, lfverts, cos_lim) -> per
/// piece whether a face of it is more non-orthogonal than the limit: the cosine of the angle
/// between its area vector and the line from the piece's centre (piece_geometry's) to the
/// centre of the cell on the other side is below cos_lim (#144).  That cell is the piece
/// other[f] (>= 0), else the uncut leaf leaf[f] (>= 0; its centre the mean of its face
/// vertices, leaf_mean's, over lvptr / lfverts), else none (a wall face)
#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn nonorth_pieces<'py>(
    py: Python<'py>,
    points: numpy::PyReadonlyArray2<'py, f64>,
    pfptr: PyReadonlyArray1<'py, i64>,
    pvptr: PyReadonlyArray1<'py, i64>,
    pverts: PyReadonlyArray1<'py, i64>,
    other: PyReadonlyArray1<'py, i64>,
    leaf: PyReadonlyArray1<'py, i64>,
    lvptr: PyReadonlyArray1<'py, i64>,
    lfverts: PyReadonlyArray1<'py, i64>,
    cos_lim: f64,
) -> PyResult<Bound<'py, PyArray1<bool>>> {
    use crate::octree::einsum3;
    let p = crate::points(&points)?;
    let (pf, vp, pv) = (pfptr.as_slice()?, pvptr.as_slice()?, pverts.as_slice()?);
    let (ot, lf, lvp, lfv) = (other.as_slice()?, leaf.as_slice()?, lvptr.as_slice()?, lfverts.as_slice()?);
    let n = pf.len().saturating_sub(1);
    let nf = *pf.last().unwrap_or(&0) as usize;
    if nf + 1 > vp.len() || *vp.last().unwrap_or(&0) as usize > pv.len() || ot.len() != nf || lf.len() != nf
        || pv.par_iter().any(|&v| v < 0 || v as usize >= p.len())
        || ot.par_iter().any(|&o| o >= n as i64)
        || lf.par_iter().any(|&c| c >= 0 && c as usize + 1 >= lvp.len())
        || *lvp.last().unwrap_or(&0) as usize > lfv.len()
        || lfv.par_iter().any(|&v| v < 0 || v as usize >= p.len())
    {
        return Err(pyo3::exceptions::PyValueError::new_err("inconsistent piece arrays"));
    }
    let bad: Vec<bool> = py.detach(|| {
        let cc: Vec<crate::V3> = (0..n).into_par_iter().map(|i| piece_centre(&p, pf, vp, pv, i)).collect();
        (0..n)
            .into_par_iter()
            .map(|i| {
                (pf[i] as usize..pf[i + 1] as usize).any(|f| {
                    let c = if ot[f] >= 0 {
                        cc[ot[f] as usize]
                    } else if lf[f] >= 0 {
                        let occ = &lfv[lvp[lf[f] as usize] as usize..lvp[lf[f] as usize + 1] as usize];
                        let mut s = [0.0f64; 3];
                        for &v in occ {
                            for k in 0..3 {
                                s[k] += p[v as usize][k];
                            }
                        }
                        let m = occ.len() as f64;
                        [s[0] / m, s[1] / m, s[2] / m]
                    } else {
                        return false;
                    };
                    let idx: Vec<usize> = pv[vp[f] as usize..vp[f + 1] as usize].iter().map(|&v| v as usize).collect();
                    let (_, s) = crate::face_cs(&p, &idx);
                    let d = crate::sub(c, cc[i]);
                    let dn = ((d[0] * d[0] + d[1] * d[1]) + d[2] * d[2]).sqrt();
                    let sn = ((s[0] * s[0] + s[1] * s[1]) + s[2] * s[2]).sqrt();
                    einsum3(d, s) < cos_lim * dn * sn
                })
            })
            .collect()
    });
    Ok(bad.into_pyarray(py))
}

/// take_ranges(src, lo, hi, tail=None) -> concatenate([src[lo[i]:hi[i]] for i] + [tail]):
/// the ranges of src one after the other (written in parallel), then tail, without the
/// index arrays of np.repeat / np.arange
#[pyfunction]
#[pyo3(signature = (src, lo, hi, tail=None))]
pub fn take_ranges<'py>(
    py: Python<'py>,
    src: PyReadonlyArray1<'py, i64>,
    lo: PyReadonlyArray1<'py, i64>,
    hi: PyReadonlyArray1<'py, i64>,
    tail: Option<PyReadonlyArray1<'py, i64>>,
) -> PyResult<Bound<'py, PyArray1<i64>>> {
    let (s, a, b) = (src.as_slice()?, lo.as_slice()?, hi.as_slice()?);
    let t: &[i64] = match &tail {
        Some(x) => x.as_slice()?,
        None => &[],
    };
    if a.len() != b.len() || a.par_iter().zip(b.par_iter()).any(|(&l, &h)| l < 0 || h < l || h as usize > s.len()) {
        return Err(pyo3::exceptions::PyValueError::new_err("ranges out of src"));
    }
    let mut off = Vec::with_capacity(a.len() + 1);
    off.push(0usize);
    for (&l, &h) in a.iter().zip(b) {
        off.push(off.last().unwrap() + (h - l) as usize);
    }
    let n = *off.last().unwrap();
    let mut out = vec![0i64; n + t.len()];
    py.detach(|| {
        let (head, rest) = out.split_at_mut(n);
        rest.copy_from_slice(t);
        // chunks of ranges, each written to its own part of head
        const CH: usize = 4096;
        let nch = a.len().div_ceil(CH);
        let mut parts: Vec<&mut [i64]> = Vec::with_capacity(nch);
        let mut r: &mut [i64] = head;
        for c in 0..nch {
            let len = off[((c + 1) * CH).min(a.len())] - off[c * CH];
            let (x, y) = std::mem::take(&mut r).split_at_mut(len);
            parts.push(x);
            r = y;
        }
        parts.into_par_iter().enumerate().for_each(|(c, part)| {
            let mut k = 0;
            for i in c * CH..((c + 1) * CH).min(a.len()) {
                let m = (b[i] - a[i]) as usize;
                part[k..k + m].copy_from_slice(&s[a[i] as usize..b[i] as usize]);
                k += m;
            }
        });
    });
    Ok(out.into_pyarray(py))
}

/// assemble_occurrences(fn, fptr, fverts, bsel, p_n, p_verts, leaf_cid, f_cell, piece_cid,
/// py_cell, f_key, py_key) -> (o_n, o_ptr, o_verts, o_cell, o_key): the face occurrences of
/// the uncut leaves (octree faces bsel) followed by those of the cut pieces, as the
/// assembly in mesher.generate concatenates them (sizes, offsets, vertices, final cell
/// and face key of each occurrence), in parallel
#[pyfunction]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub fn assemble_occurrences<'py>(
    py: Python<'py>,
    fn_: PyReadonlyArray1<'py, i64>,
    fptr: PyReadonlyArray1<'py, i64>,
    fverts: PyReadonlyArray1<'py, i64>,
    bsel: PyReadonlyArray1<'py, i64>,
    p_n: PyReadonlyArray1<'py, i64>,
    p_verts: PyReadonlyArray1<'py, i64>,
    leaf_cid: PyReadonlyArray1<'py, i64>,
    f_cell: PyReadonlyArray1<'py, i64>,
    piece_cid: PyReadonlyArray1<'py, i64>,
    py_cell: PyReadonlyArray1<'py, i64>,
    f_key: PyReadonlyArray1<'py, i64>,
    py_key: PyReadonlyArray1<'py, i64>,
) -> PyResult<(
    Bound<'py, PyArray1<i64>>,
    Bound<'py, PyArray1<i64>>,
    Bound<'py, PyArray1<i64>>,
    Bound<'py, PyArray1<i64>>,
    Bound<'py, PyArray1<i64>>,
)> {
    let (fnn, fp, fv, bs) = (fn_.as_slice()?, fptr.as_slice()?, fverts.as_slice()?, bsel.as_slice()?);
    let (pn, pv) = (p_n.as_slice()?, p_verts.as_slice()?);
    let (lc, fc, pc, pyc) = (leaf_cid.as_slice()?, f_cell.as_slice()?, piece_cid.as_slice()?, py_cell.as_slice()?);
    let (fk, pk) = (f_key.as_slice()?, py_key.as_slice()?);
    let nf = fnn.len();
    let bad = fp.len() != nf + 1 || fc.len() != nf || fk.len() != nf
        || pyc.len() != pn.len() || pk.len() != pn.len()
        || bs.par_iter().any(|&f| f < 0 || f as usize >= nf || fc[f as usize] < 0 || fc[f as usize] as usize >= lc.len())
        || pyc.par_iter().any(|&c| c < 0 || c as usize >= pc.len())
        || pn.iter().sum::<i64>() as usize != pv.len()
        || fp.par_windows(2).any(|w| w[0] < 0 || w[1] < w[0] || w[1] as usize > fv.len());
    if bad {
        return Err(pyo3::exceptions::PyValueError::new_err("assemble_occurrences: inconsistent arrays"));
    }
    let nb = bs.len();
    let (o_n, o_ptr, o_verts, o_cell, o_key) = py.detach(|| {
        let mut o_n = vec![0i64; nb + pn.len()];
        o_n[..nb].par_iter_mut().zip(bs.par_iter()).for_each(|(o, &f)| *o = fnn[f as usize]);
        o_n[nb..].copy_from_slice(pn);
        let mut o_ptr = Vec::with_capacity(o_n.len() + 1);
        o_ptr.push(0i64);
        let mut acc = 0i64;
        for &k in &o_n {
            acc += k;
            o_ptr.push(acc);
        }
        let nbv = o_ptr[nb] as usize;
        let mut o_verts = vec![0i64; acc as usize];
        {
            let (head, rest) = o_verts.split_at_mut(nbv);
            rest.copy_from_slice(pv);
            // chunks of faces, each written to its own part of head
            const CH: usize = 4096;
            let nch = nb.div_ceil(CH);
            let mut parts: Vec<&mut [i64]> = Vec::with_capacity(nch);
            let mut r: &mut [i64] = head;
            for c in 0..nch {
                let len = (o_ptr[((c + 1) * CH).min(nb)] - o_ptr[c * CH]) as usize;
                let (x, y) = std::mem::take(&mut r).split_at_mut(len);
                parts.push(x);
                r = y;
            }
            parts.into_par_iter().enumerate().for_each(|(c, part)| {
                let mut k = 0;
                for &f in &bs[c * CH..((c + 1) * CH).min(nb)] {
                    let (a, b) = (fp[f as usize] as usize, fp[f as usize + 1] as usize);
                    part[k..k + b - a].copy_from_slice(&fv[a..b]);
                    k += b - a;
                }
            });
        }
        let mut o_cell = vec![0i64; nb + pn.len()];
        o_cell[..nb].par_iter_mut().zip(bs.par_iter()).for_each(|(o, &f)| *o = lc[fc[f as usize] as usize]);
        o_cell[nb..].par_iter_mut().zip(pyc.par_iter()).for_each(|(o, &c)| *o = pc[c as usize]);
        let mut o_key = vec![0i64; nb + pn.len()];
        o_key[..nb].par_iter_mut().zip(bs.par_iter()).for_each(|(o, &f)| *o = fk[f as usize]);
        o_key[nb..].copy_from_slice(pk);
        (o_n, o_ptr, o_verts, o_cell, o_key)
    });
    Ok((o_n.into_pyarray(py), o_ptr.into_pyarray(py), o_verts.into_pyarray(py), o_cell.into_pyarray(py),
        o_key.into_pyarray(py)))
}

/// cell_reach(C[n, 3], Cf[m, 3], owner[m], neighbour[nI]) -> r[n]: per cell the longest
/// line from its centre to the centres of its faces (0 for a cell without faces), as
///   r = zeros(n); maximum.at(r, owner, |Cf - C[owner]|); maximum.at(r, neighbour, |Cf[:nI] - C[neighbour]|)
/// with |x| = sqrt((x0² + x1²) + x2²) as np.linalg.norm(axis=1).  The lengths are >= 0,
/// so their bits order as the values: the maxima are taken on the bits, in parallel.
#[pyfunction]
pub fn cell_reach<'py>(
    py: Python<'py>,
    c: numpy::PyReadonlyArray2<'py, f64>,
    cf: numpy::PyReadonlyArray2<'py, f64>,
    owner: PyReadonlyArray1<'py, i64>,
    neighbour: PyReadonlyArray1<'py, i64>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    use std::sync::atomic::{AtomicU64, Ordering};
    let (c, cf) = (crate::points_ref(&c)?, crate::points_ref(&cf)?);
    let (own, nei) = (owner.as_slice()?, neighbour.as_slice()?);
    let n = c.len();
    if own.len() != cf.len() || nei.len() > own.len() || own.par_iter().chain(nei.par_iter()).any(|&x| x < 0 || x as usize >= n) {
        return Err(pyo3::exceptions::PyValueError::new_err("inconsistent cell / face arrays"));
    }
    let r: Vec<f64> = py.detach(|| {
        let r: Vec<AtomicU64> = (0..n).into_par_iter().map(|_| AtomicU64::new(0)).collect();
        let len = |f: usize, k: usize| -> f64 {
            let (a, b) = (cf[f], c[k]);
            let (x, y, z) = (a[0] - b[0], a[1] - b[1], a[2] - b[2]);
            ((x * x + y * y) + z * z).sqrt()
        };
        own.par_iter().enumerate().for_each(|(f, &o)| {
            r[o as usize].fetch_max(len(f, o as usize).to_bits(), Ordering::Relaxed);
        });
        nei.par_iter().enumerate().for_each(|(f, &q)| {
            r[q as usize].fetch_max(len(f, q as usize).to_bits(), Ordering::Relaxed);
        });
        r.into_par_iter().map(|x| f64::from_bits(x.into_inner())).collect()
    });
    Ok(r.into_pyarray(py))
}
