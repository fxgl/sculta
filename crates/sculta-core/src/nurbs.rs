//! Tensor-product NURBS. U runs across each control row, V runs down the rows.

use crate::{math::Vec3, primitives::make_sheet, PolyMesh};
use smallvec::smallvec;

const MAX_DEGREE: usize = 5;
const MAX_POLES: usize = 128;
const MAX_GRID: usize = 65_536; // Same budget as `sheet`, before thickening.
const MAX_REFINEMENTS: usize = 12;

/// Omitted degrees are cubic where the control net allows it. Open knots are clamped.
#[derive(Default)]
pub struct SurfaceOptions<'a> {
    pub degree_u: Option<usize>,
    pub degree_v: Option<usize>,
    pub knots_u: Option<&'a [f64]>,
    pub knots_v: Option<&'a [f64]>,
    pub weights: Option<&'a [Vec<f64>]>,
    pub wrap_u: bool,
    pub tolerance: Option<f64>,
}

struct Axis {
    degree: usize,
    knots: Vec<f64>,
    cuts: Vec<f64>,
}

/// Only degree + 1 consecutive poles contribute at a parameter value.
#[derive(Clone, Copy)]
struct Basis {
    first: usize,
    values: [f64; MAX_DEGREE + 1],
}

impl Axis {
    /// A periodic axis extends the basis, not the control net or the output seam.
    fn new(
        name: &str,
        count: usize,
        degree: Option<usize>,
        knots: Option<&[f64]>,
        periodic: bool,
    ) -> Result<Self, String> {
        let p = degree.unwrap_or(3.min(count - 1));
        if p == 0 || p > MAX_DEGREE || p >= count {
            return Err(format!(
                "degree_{name} must be 1..={MAX_DEGREE} and smaller than {count} poles"
            ));
        }
        let end = if periodic { count + p } else { count };
        let len = end + p + 1;
        let knots = if let Some(k) = knots {
            if periodic {
                return Err("wrap_u uses uniform periodic knots; omit knots_u".into());
            }
            if k.len() != len
                || k.iter().any(|t| !t.is_finite())
                || k.windows(2).any(|w| w[0] > w[1])
                || k[0] != k[p]
                || k[end] != k[end + p]
                || k[p] >= k[p + 1]
                || k[end - 1] >= k[end]
                || !(k[end] - k[p]).is_finite()
                || (p + 1..end).any(|i| k[i] == k[i + p])
            {
                return Err(format!("knots_{name} must have {len} nondecreasing clamped entries, internal multiplicity <= {p}"));
            }
            k.to_vec()
        } else if periodic {
            (0..len).map(|i| i as f64).collect()
        } else {
            (0..len).map(|i| i.clamp(p, end) as f64).collect()
        };
        let mut cuts = knots[p..=end].to_vec();
        cuts.dedup();
        Ok(Self {
            degree: p,
            knots,
            cuts,
        })
    }

    /// Local Cox–de Boor recurrence, including the exact rightmost clamped endpoint.
    fn basis(&self, t: f64) -> Basis {
        let k = &self.knots;
        let p = self.degree;
        let span = (k.partition_point(|&x| x <= t) - 1).min(k.len() - p - 2);
        let mut b = [0.0; MAX_DEGREE + 1];
        b[0] = 1.0;
        for d in 1..=p {
            let mut carry = 0.0;
            for (i, w) in b[..d].iter_mut().enumerate() {
                let left = k[span + 1 + i - d];
                let right = k[span + 1 + i];
                let old = *w;
                *w = carry + old * ((right - t) / (right - left));
                carry = old * ((t - left) / (right - left));
            }
            b[d] = carry;
        }
        Basis {
            first: span - p,
            values: b,
        }
    }

    /// Split entire parameter strips so adjacent patches always share their vertices.
    fn refine(&mut self, split: &[bool]) -> Result<(), String> {
        let mut next = Vec::with_capacity(self.cuts.len() + split.iter().filter(|&&b| b).count());
        next.push(self.cuts[0]);
        for (pair, &divide) in self.cuts.windows(2).zip(split) {
            if divide {
                let mid = pair[0] + (pair[1] - pair[0]) * 0.5;
                if mid <= pair[0] || mid >= pair[1] {
                    return Err("knot interval too small to refine".into());
                }
                next.push(mid);
            }
            next.push(pair[1]);
        }
        self.cuts = next;
        Ok(())
    }
}

struct Patch<'a> {
    grid: &'a [Vec<Vec3>],
    weights: Option<&'a [Vec<f64>]>,
    u: Axis,
    v: Axis,
}

impl Patch<'_> {
    /// Sum in homogeneous coordinates and project only after both basis evaluations.
    fn point(&self, u: Basis, v: Basis) -> Result<Vec3, String> {
        let mut numerator = Vec3::ZERO;
        let mut denominator = 0.0;
        for (j, &bv) in v.values[..=self.v.degree].iter().enumerate() {
            let row = v.first + j;
            for (i, &bu) in u.values[..=self.u.degree].iter().enumerate() {
                let col = (u.first + i) % self.grid[row].len();
                let weight = bu * bv * self.weights.map_or(1.0, |w| w[row][col]);
                numerator += self.grid[row][col] * weight;
                denominator += weight;
            }
        }
        let point = numerator / denominator;
        if !point.is_finite() {
            return Err("non-finite NURBS evaluation; check weights and control points".into());
        }
        Ok(point)
    }

    /// Test entire iso-lines, not just the midpoint: an S-bend can cross its chord there.
    fn refine(&mut self, tol: f64) -> Result<(), String> {
        for depth in 0..=MAX_REFINEMENTS {
            let nu = self.u.cuts.len();
            let nv = self.v.cuts.len();
            if nu > MAX_GRID / nv {
                return Err("adaptive grid exceeds 65536 vertices; increase tol".into());
            }
            let mut split_u = vec![false; nu - 1];
            let mut split_v = vec![false; nv - 1];
            let steps = if self.u.degree.max(self.v.degree) > 3 {
                6
            } else {
                4
            };
            let probes = |axis: &Axis, i: usize| {
                let a = axis.cuts[i];
                let b = axis.cuts[i + 1];
                std::array::from_fn::<_, 7, _>(|j| {
                    axis.basis(if j >= steps {
                        b
                    } else {
                        a + (b - a) * (j as f64 / steps as f64)
                    })
                })
            };
            for (j, sy) in split_v.iter_mut().enumerate() {
                let vs = probes(&self.v, j);
                for (i, sx) in split_u.iter_mut().enumerate() {
                    if *sx && *sy {
                        continue;
                    }
                    let us = probes(&self.u, i);
                    let mut cell = [[Vec3::ZERO; 7]; 7];
                    for y in 0..=steps {
                        for x in 0..=steps {
                            cell[y][x] = self.point(us[x], vs[y])?;
                        }
                    }
                    for k in 0..=steps {
                        *sx |= (1..steps)
                            .any(|x| off_chord(cell[k][0], cell[k][steps], cell[k][x], tol));
                        *sy |= (1..steps)
                            .any(|y| off_chord(cell[0][k], cell[steps][k], cell[y][k], tol));
                    }
                    // A bilinear saddle has straight iso-lines but is not a planar quad.
                    let a = cell[0][0];
                    let normal = (cell[0][steps] - a).cross(cell[steps][0] - a);
                    if !*sx
                        && !*sy
                        && normal.dot(cell[steps][steps] - a).abs() > 4.0 * tol * normal.len()
                    {
                        *sx = true;
                        *sy = true;
                    }
                }
            }
            if !split_u.contains(&true) && !split_v.contains(&true) {
                return Ok(());
            }
            if depth == MAX_REFINEMENTS {
                break;
            }
            self.u.refine(&split_u)?;
            self.v.refine(&split_v)?;
        }
        Err("adaptive refinement limit reached; increase tol".into())
    }
}

/// Use geometric distance so changing the speed along a straight rail adds no faces.
fn off_chord(a: Vec3, b: Vec3, p: Vec3, tol: f64) -> bool {
    let d = b - a;
    let t = if d.len_sq() == 0.0 {
        0.0
    } else {
        ((p - a).dot(d) / d.len_sq()).clamp(0.0, 1.0)
    };
    (p - (a + d * t)).len_sq() > tol * tol
}

/// Tessellate a rational patch into a watertight sheet, or its open mid-surface for t=0.
pub fn make_nurbs_surface(
    grid: &[Vec<Vec3>],
    options: SurfaceOptions<'_>,
    thickness: f64,
    op_id: u32,
) -> Result<PolyMesh, String> {
    let rows = grid.len();
    let cols = grid.first().map_or(0, Vec::len);
    if !(2..=MAX_POLES).contains(&rows)
        || !(2..=MAX_POLES).contains(&cols)
        || grid.iter().any(|row| row.len() != cols)
        || (options.wrap_u && cols < 3)
    {
        return Err("expected a rectangular 2..128 by 2..128 control grid (wrap_u needs at least 3 columns)".into());
    }
    if !thickness.is_finite() || thickness < 0.0 || (thickness != 0.0 && thickness <= 1e-6) {
        return Err("thickness must be zero or greater than 1e-6".into());
    }
    if let Some(weights) = options.weights {
        if weights.len() != rows
            || weights
                .iter()
                .any(|r| r.len() != cols || r.iter().any(|w| !w.is_finite() || *w <= 0.0))
        {
            return Err("weights must match the control grid and be finite and positive".into());
        }
    }
    let mut lo = grid[0][0];
    let mut hi = lo;
    for &p in grid.iter().flatten() {
        if !p.is_finite() {
            return Err("control points must be finite".into());
        }
        lo = lo.min(p);
        hi = hi.max(p);
    }
    let tol = options.tolerance.unwrap_or_else(|| (hi - lo).len() * 0.001);
    if !tol.is_finite() || tol <= 0.0 {
        return Err("tol must be finite and positive".into());
    }
    let mut patch = Patch {
        grid,
        weights: options.weights,
        u: Axis::new("u", cols, options.degree_u, options.knots_u, options.wrap_u)?,
        v: Axis::new("v", rows, options.degree_v, options.knots_v, false)?,
    };
    patch.refine(tol)?;
    let width = patch.u.cuts.len() - usize::from(options.wrap_u);
    let us: Vec<_> = patch.u.cuts[..width]
        .iter()
        .map(|&u| patch.u.basis(u))
        .collect();
    let mut samples = Vec::with_capacity(patch.v.cuts.len());
    for &v in &patch.v.cuts {
        let bv = patch.v.basis(v);
        samples.push(
            us.iter()
                .map(|&bu| patch.point(bu, bv))
                .collect::<Result<Vec<_>, _>>()?,
        );
    }
    let spans = patch.u.cuts.len() - 1;
    let mut mesh = PolyMesh::new();
    for (j, pair) in samples.windows(2).enumerate() {
        for i in 0..spans {
            let k = (i + 1) % width;
            let n = (pair[0][k] - pair[0][i]).cross(pair[1][k] - pair[0][i]);
            let m = (pair[1][k] - pair[0][i]).cross(pair[1][i] - pair[0][i]);
            if !n.is_finite() || !m.is_finite() || n.len_sq() == 0.0 || m.len_sq() == 0.0 {
                return Err("degenerate surface cell; check control rows and seam poles".into());
            }
            if thickness == 0.0 {
                let a = j * width + i;
                let b = j * width + k;
                mesh.add_face(smallvec![a, b, b + width, a + width], op_id, Some("front"));
            }
        }
    }
    if thickness > 0.0 {
        return make_sheet(&samples, thickness, options.wrap_u, op_id);
    }
    mesh.verts.extend(samples.into_iter().flatten());
    Ok(mesh)
}
