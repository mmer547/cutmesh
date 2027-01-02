//! Radius queries on the centroids of the longest-edge subdivision. Nearby
//! centroids share a BVH primitive so the index stays small on large flat walls.

use std::ops::Range;
use std::sync::atomic::{AtomicUsize, Ordering};

use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1, PyReadonlyArray2, PyUntypedArrayMethods};
use pyo3::{exceptions::PyValueError, prelude::*};
use rayon::prelude::*;

use crate::{box_d2, dist2, sampling, Bvh, V3};

/// Centroids a triangle makes between two looks at the total of all threads.
const COUNT_STEP: usize = 1024;

enum Stop {
    /// more centroids than allowed
    TooMany,
    /// an edge too short to halve in f64
    CannotBisect,
}

/// The centroids made so far, by all threads, and how many are allowed.
struct Budget {
    made: AtomicUsize,
    max: usize,
}

impl Budget {
    fn add(&self, n: usize) -> Result<(), Stop> {
        if self.made.fetch_add(n, Ordering::Relaxed) + n > self.max {
            return Err(Stop::TooMany);
        }
        Ok(())
    }
}

fn subdivide(
    mut tri: [V3; 3],
    limit: f64,
    centres: &mut Vec<V3>,
    radius2: &mut f64,
    budget: &Budget,
) -> Result<(), Stop> {
    if let Some(k) = sampling::split_edge(tri, limit) {
        tri.rotate_left(k);
        let [a, b, c] = tri;
        let mid = std::array::from_fn(|i| 0.5 * (a[i] + b[i]));
        if mid == a || mid == b || mid.iter().any(|v| !v.is_finite()) {
            return Err(Stop::CannotBisect);
        }
        subdivide([a, mid, c], limit, centres, radius2, budget)?;
        subdivide([mid, b, c], limit, centres, radius2, budget)?;
    } else {
        let centre = sampling::centroid(tri);
        centres.push(centre);
        for v in tri {
            *radius2 = radius2.max(dist2(v, centre));
        }
        if centres.len() % COUNT_STEP == 0 {
            budget.add(COUNT_STEP)?;
        }
    }
    Ok(())
}

/// Centroids in one primitive of the index.
const BLOCK: usize = 16;
/// The diagonal, in spacings, over which a block is stretched (16 in a square: about 4).
const LONG: f64 = 6.0;

fn bounds(points: &[V3]) -> (V3, V3) {
    let (mut lower, mut upper) = (points[0], points[0]);
    for p in &points[1..] {
        for k in 0..3 {
            lower[k] = lower[k].min(p[k]);
            upper[k] = upper[k].max(p[k]);
        }
    }
    (lower, upper)
}

/// Reorder the points, in the box lower-upper, so that each run of BLOCK of them is close
/// together: halves, at a multiple of BLOCK, along the longest side of the box, and so on.
fn group_nearby(points: &mut [V3], lower: V3, upper: V3) {
    if points.len() <= BLOCK {
        return;
    }
    let side = |k: usize| upper[k] - lower[k];
    let axis = (1..3).fold(0, |a, k| if side(k) > side(a) { k } else { a });
    let middle = points.len().div_ceil(BLOCK) / 2 * BLOCK;
    points.select_nth_unstable_by(middle, |a, b| a[axis].total_cmp(&b[axis]));
    let (mut left_upper, mut right_lower) = (upper, lower);
    left_upper[axis] = points[middle][axis];
    right_lower[axis] = points[middle][axis];
    let (left, right) = points.split_at_mut(middle);
    if left.len() > 4096 {
        rayon::join(|| group_nearby(left, lower, left_upper), || group_nearby(right, right_lower, upper));
    } else {
        group_nearby(left, lower, left_upper);
        group_nearby(right, right_lower, upper);
    }
}

#[pyclass(frozen)]
pub(super) struct CentroidSearch {
    centres: Vec<V3>,
    blocks: Vec<Range<usize>>,
    bvh: Bvh,
    #[pyo3(get)]
    rmax: f64,
}

impl CentroidSearch {
    /// None when there would be more than max_centres: the subdivision stops soon after
    /// that many (each thread may make up to COUNT_STEP more), not after making them all.
    pub(super) fn build(
        tris: &[[V3; 3]],
        spacing: f64,
        max_centres: usize,
    ) -> PyResult<Option<Self>> {
        let budget = Budget { made: AtomicUsize::new(0), max: max_centres };
        let pieces = tris
            .par_iter()
            .map(|&tri| {
                let mut points = Vec::new();
                let mut radius2 = 0.0;
                subdivide(tri, spacing * spacing, &mut points, &mut radius2, &budget)?;
                budget.add(points.len() % COUNT_STEP)?;
                Ok((points, radius2))
            })
            .collect::<Result<Vec<_>, Stop>>();
        let pieces = match pieces {
            Ok(pieces) => pieces,
            Err(Stop::TooMany) => return Ok(None),
            Err(Stop::CannotBisect) => {
                return Err(PyValueError::new_err(
                    "cannot bisect edge at this spacing and coordinate scale",
                ));
            }
        };
        // Blocks within a triangle: its depth-first order groups siblings.  Along a sliver
        // they make a line, whose box, askew to the axes, takes in many others (#185): the
        // centroids of blocks that long are grouped anew, whatever triangle they are from.
        let mut centres = Vec::with_capacity(pieces.iter().map(|(p, _)| p.len()).sum());
        let mut blocks = Vec::new();
        let (mut lo, mut hi) = (Vec::new(), Vec::new());
        let mut add = |centres: &mut Vec<V3>, block: &[V3], (lower, upper): (V3, V3)| {
            lo.push(lower);
            hi.push(upper);
            blocks.push(centres.len()..centres.len() + block.len());
            centres.extend_from_slice(block);
        };
        let long2 = (LONG * spacing).powi(2);
        let mut stretched = Vec::new();
        let mut rmax2 = 0.0_f64;
        for (points, radius2) in pieces {
            rmax2 = rmax2.max(radius2);
            for block in points.chunks(BLOCK) {
                let b = bounds(block);
                if dist2(b.0, b.1) > long2 {
                    stretched.extend_from_slice(block);
                } else {
                    add(&mut centres, block, b);
                }
            }
        }
        if !stretched.is_empty() {
            let (lower, upper) = bounds(&stretched);
            group_nearby(&mut stretched, lower, upper);
        }
        for block in stretched.chunks(BLOCK) {
            add(&mut centres, block, bounds(block));
        }
        Ok(Some(Self {
            centres,
            blocks,
            bvh: Bvh::build(&lo, &hi),
            rmax: rmax2.sqrt(),
        }))
    }

    fn any_below(&self, node: u32, p: V3, radius: f64, radius2: f64) -> bool {
        let n = &self.bvh.nodes[node as usize];
        if n.count > 0 {
            return self.bvh.prims[n.start as usize..(n.start + n.count) as usize]
                .iter()
                .any(|&b| {
                    self.centres[self.blocks[b as usize].clone()]
                        .iter()
                        .any(|&c| {
                            let d2 = dist2(c, p);
                            // Compare the rounded distance, as in cKDTree.query(...) < radius.
                            d2 <= radius2 && d2.sqrt() < radius
                        })
                });
        }
        let left = (n.start, box_d2(&self.bvh.nodes[n.start as usize], p));
        let right = (n.right, box_d2(&self.bvh.nodes[n.right as usize], p));
        let (near, far) = if left.1 <= right.1 {
            (left, right)
        } else {
            (right, left)
        };
        (near.1 <= radius2 && self.any_below(near.0, p, radius, radius2))
            || (far.1 <= radius2 && self.any_below(far.0, p, radius, radius2))
    }
}

#[pymethods]
impl CentroidSearch {
    fn below<'py>(
        &self,
        py: Python<'py>,
        points: PyReadonlyArray2<'py, f64>,
        thresholds: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<Bound<'py, PyArray1<bool>>> {
        if points.shape()[1] != 3
            || !points.is_c_contiguous()
            || points.shape()[0] != thresholds.len()
        {
            return Err(PyValueError::new_err(
                "expected contiguous (n, 3) points and n thresholds",
            ));
        }
        let pts = points.as_slice()?.as_chunks::<3>().0;
        let thresholds = thresholds.as_array(); // also accepts a broadcast scalar
        let result: Vec<bool> = py.detach(|| {
            pts.par_iter()
                .enumerate()
                .map(|(i, &p)| {
                    let r = thresholds[i];
                    let r2 = r * r;
                    r > 0.0
                        && !self.bvh.nodes.is_empty()
                        && box_d2(&self.bvh.nodes[0], p) <= r2
                        && self.any_below(0, p, r, r2)
                })
                .collect()
        });
        Ok(result.into_pyarray(py))
    }
}
