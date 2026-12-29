use robust::{incircle, orient2d, orient3d, Coord, Coord3D};
use serde::{Deserialize, Serialize};

/// Safe upper magnitude bound for Shewchuk's exact IEEE-754 predicates (prevents intermediate overflow).
const PREDICATE_MAX_COORD: f64 = 1.0e50;

/// 3D axis-aligned bounding box.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Aabb3 {
    pub min: [f64; 3],
    pub max: [f64; 3],
}

impl Aabb3 {
    pub fn empty() -> Self {
        Self {
            min: [f64::INFINITY; 3],
            max: [f64::NEG_INFINITY; 3],
        }
    }

    pub fn is_valid(&self) -> bool {
        self.min[0] <= self.max[0]
            && self.min[1] <= self.max[1]
            && self.min[2] <= self.max[2]
            && self.min.iter().all(|v| v.is_finite())
            && self.max.iter().all(|v| v.is_finite())
    }

    pub fn include_point(&mut self, p: [f64; 3]) {
        if p.iter().all(|v| v.is_finite()) {
            for i in 0..3 {
                if p[i] < self.min[i] {
                    self.min[i] = p[i];
                }
                if p[i] > self.max[i] {
                    self.max[i] = p[i];
                }
            }
        }
    }

    pub fn zero_if_empty(self) -> Self {
        if self.is_valid() {
            self
        } else {
            Self {
                min: [0.0, 0.0, 0.0],
                max: [0.0, 0.0, 0.0],
            }
        }
    }

    pub fn diagonal(&self) -> f64 {
        if !self.is_valid() {
            return 0.0;
        }
        len3(sub3(self.max, self.min))
    }
}

#[inline]
pub fn add3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

#[inline]
pub fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
pub fn scale3(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

#[inline]
pub fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
pub fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
pub fn len_sq3(a: [f64; 3]) -> f64 {
    dot3(a, a)
}

#[inline]
pub fn len3(a: [f64; 3]) -> f64 {
    len_sq3(a).sqrt()
}

#[inline]
pub fn dist3(a: [f64; 3], b: [f64; 3]) -> f64 {
    len3(sub3(a, b))
}

#[inline]
pub fn normalize3(a: [f64; 3]) -> Option<[f64; 3]> {
    let l = len3(a);
    if l > 1e-15 && l.is_finite() {
        Some([a[0] / l, a[1] / l, a[2] / l])
    } else {
        None
    }
}

#[inline]
pub fn add2(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] + b[0], a[1] + b[1]]
}

#[inline]
pub fn sub2(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] - b[0], a[1] - b[1]]
}

#[inline]
pub fn dot2(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

#[inline]
pub fn dist2(a: [f64; 2], b: [f64; 2]) -> f64 {
    let d = sub2(a, b);
    (d[0] * d[0] + d[1] * d[1]).sqrt()
}

/// Builds a deterministic orthonormal basis `(u, v, n)` from a non-zero normal vector `normal`.
pub fn orthonormal_basis(normal: [f64; 3]) -> Option<([f64; 3], [f64; 3], [f64; 3])> {
    let n = normalize3(normal)?;
    let seed = if n[0].abs() < 0.8 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let u = normalize3(cross3(seed, n))?;
    let v = cross3(n, u);
    Some((u, v, n))
}

#[inline]
fn check_range_2d(pts: &[[f64; 2]]) -> bool {
    pts.iter().all(|p| {
        p[0].is_finite()
            && p[1].is_finite()
            && p[0].abs() < PREDICATE_MAX_COORD
            && p[1].abs() < PREDICATE_MAX_COORD
    })
}

#[inline]
fn check_range_3d(pts: &[[f64; 3]]) -> bool {
    pts.iter().all(|p| {
        p[0].is_finite()
            && p[1].is_finite()
            && p[2].is_finite()
            && p[0].abs() < PREDICATE_MAX_COORD
            && p[1].abs() < PREDICATE_MAX_COORD
            && p[2].abs() < PREDICATE_MAX_COORD
    })
}

/// Exact adaptive 2D orientation test via `robust::orient2d`.
/// Positive if `(a, b, c)` are counter-clockwise, negative if clockwise, zero if collinear.
#[inline]
pub fn orient2d_exact(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    if !check_range_2d(&[a, b, c]) {
        return (a[0] - c[0]) * (b[1] - c[1]) - (a[1] - c[1]) * (b[0] - c[0]);
    }
    orient2d(
        Coord { x: a[0], y: a[1] },
        Coord { x: b[0], y: b[1] },
        Coord { x: c[0], y: c[1] },
    )
}

/// Exact adaptive 2D incircle test via `robust::incircle`.
/// When `(a, b, c)` are CCW, returns positive if `d` lies strictly inside the circumcircle of `(a, b, c)`.
#[inline]
pub fn incircle_exact(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> f64 {
    if !check_range_2d(&[a, b, c, d]) {
        return 0.0;
    }
    incircle(
        Coord { x: a[0], y: a[1] },
        Coord { x: b[0], y: b[1] },
        Coord { x: c[0], y: c[1] },
        Coord { x: d[0], y: d[1] },
    )
}

/// Exact adaptive 3D orientation test via `robust::orient3d`.
#[inline]
pub fn orient3d_exact(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    if !check_range_3d(&[a, b, c, d]) {
        let ab = sub3(b, a);
        let ac = sub3(c, a);
        let ad = sub3(d, a);
        return -dot3(cross3(ab, ac), ad);
    }
    orient3d(
        Coord3D {
            x: a[0],
            y: a[1],
            z: a[2],
        },
        Coord3D {
            x: b[0],
            y: b[1],
            z: b[2],
        },
        Coord3D {
            x: c[0],
            y: c[1],
            z: c[2],
        },
        Coord3D {
            x: d[0],
            y: d[1],
            z: d[2],
        },
    )
}

/// Signed 2D area of a polygon loop (positive for CCW, negative for CW).
pub fn polygon_signed_area_2d(pts: &[[f64; 2]]) -> f64 {
    let n = pts.len();
    if n < 3 {
        return 0.0;
    }
    let mut sum = 0.0;
    let origin = pts[0];
    for i in 1..(n - 1) {
        sum += orient2d_exact(origin, pts[i], pts[i + 1]);
    }
    0.5 * sum
}

/// 3D affine transform matching ACIS `transform` (`p' = scale * (R * p) + T`).
/// Note: in ACIS SAT/SAB, the 3x3 matrix rows `r0, r1, r2` transform points as `p * R_acis * scale + T`
/// or `R * p * scale + T`. In ACIS, `x' = scale * (p.x*r00 + p.y*r10 + p.z*r20) + tx` when stored row-wise
/// for row vectors, OR for pure rotations `R` where we store standard row-major `M * p`:
/// Let's store standard row-major `matrix[row][col]` so `out[i] = scale * sum_j(matrix[i][j] * p[j]) + translation[i]`,
/// and convert cleanly in SAT/SAB I/O!
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct AffineTransform3 {
    pub matrix: [[f64; 3]; 3],
    pub translation: [f64; 3],
    pub scale: f64,
    pub rotate: bool,
    pub reflect: bool,
    pub shear: bool,
}

impl Default for AffineTransform3 {
    fn default() -> Self {
        Self::identity()
    }
}

impl AffineTransform3 {
    pub fn identity() -> Self {
        Self {
            matrix: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            translation: [0.0, 0.0, 0.0],
            scale: 1.0,
            rotate: false,
            reflect: false,
            shear: false,
        }
    }

    pub fn from_translation(delta: [f64; 3]) -> Self {
        Self {
            translation: delta,
            ..Self::identity()
        }
    }

    pub fn from_axis_angle(origin: [f64; 3], axis: [f64; 3], angle_rad: f64) -> Self {
        let Some([ux, uy, uz]) = normalize3(axis) else {
            return Self::identity();
        };
        let c = angle_rad.cos();
        let s = angle_rad.sin();
        let t = 1.0 - c;
        let rot = [
            [t * ux * ux + c, t * ux * uy - s * uz, t * ux * uz + s * uy],
            [t * ux * uy + s * uz, t * uy * uy + c, t * uy * uz - s * ux],
            [t * ux * uz - s * uy, t * uy * uz + s * ux, t * uz * uz + c],
        ];
        let mut xf = Self {
            matrix: rot,
            translation: [0.0, 0.0, 0.0],
            scale: 1.0,
            rotate: angle_rad.abs() > 1e-12,
            reflect: false,
            shear: false,
        };
        let rotated_origin = xf.apply_vector(origin);
        xf.translation = sub3(origin, rotated_origin);
        xf
    }

    pub fn from_uniform_scale(center: [f64; 3], factor: f64) -> Self {
        let reflect = factor < 0.0;
        let abs_scale = factor.abs();
        let matrix = if reflect {
            [[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]]
        } else {
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
        };
        let mut xf = Self {
            matrix,
            translation: [0.0, 0.0, 0.0],
            scale: abs_scale,
            rotate: false,
            reflect,
            shear: false,
        };
        let scaled_center = xf.apply_vector(center);
        xf.translation = sub3(center, scaled_center);
        xf
    }

    /// Applies `next` after `self`: `next(self(p))`.
    pub fn then(&self, next: &AffineTransform3) -> AffineTransform3 {
        let mut m = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                m[i][j] = next.matrix[i][0] * self.matrix[0][j]
                    + next.matrix[i][1] * self.matrix[1][j]
                    + next.matrix[i][2] * self.matrix[2][j];
            }
        }
        let scale = self.scale * next.scale;
        let translation = next.apply_point(self.translation);
        let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
        let reflect = det < 0.0;
        let is_ident_rot = (m[0][0] - 1.0).abs() < 1e-12
            && (m[1][1] - 1.0).abs() < 1e-12
            && (m[2][2] - 1.0).abs() < 1e-12
            && m[0][1].abs() < 1e-12
            && m[0][2].abs() < 1e-12
            && m[1][0].abs() < 1e-12
            && m[1][2].abs() < 1e-12
            && m[2][0].abs() < 1e-12
            && m[2][1].abs() < 1e-12;
        AffineTransform3 {
            matrix: m,
            translation,
            scale,
            rotate: !is_ident_rot,
            reflect,
            shear: self.shear || next.shear,
        }
    }

    #[inline]
    pub fn apply_point(&self, p: [f64; 3]) -> [f64; 3] {
        let v = self.apply_vector(p);
        add3(v, self.translation)
    }

    #[inline]
    pub fn apply_vector(&self, v: [f64; 3]) -> [f64; 3] {
        [
            self.scale
                * (self.matrix[0][0] * v[0] + self.matrix[0][1] * v[1] + self.matrix[0][2] * v[2]),
            self.scale
                * (self.matrix[1][0] * v[0] + self.matrix[1][1] * v[1] + self.matrix[1][2] * v[2]),
            self.scale
                * (self.matrix[2][0] * v[0] + self.matrix[2][1] * v[1] + self.matrix[2][2] * v[2]),
        ]
    }

    #[inline]
    pub fn apply_normal(&self, n: [f64; 3]) -> [f64; 3] {
        // For orthogonal + uniform scale transforms, cofactor matrix is det(M) * M;
        // if reflection is present, surface orientation flips unless accounted for by determinant.
        let raw = [
            self.matrix[0][0] * n[0] + self.matrix[0][1] * n[1] + self.matrix[0][2] * n[2],
            self.matrix[1][0] * n[0] + self.matrix[1][1] * n[1] + self.matrix[1][2] * n[2],
            self.matrix[2][0] * n[0] + self.matrix[2][1] * n[1] + self.matrix[2][2] * n[2],
        ];
        normalize3(raw).unwrap_or(n)
    }
}

/// Finds the knot span index `span` for parameter `u` in non-decreasing knot vector `knots`
/// of a B-spline of degree `p` with `n_ctrl` control points (`knots.len() == n_ctrl + p + 1`).
pub fn find_knot_span(n_ctrl: usize, p: usize, u: f64, knots: &[f64]) -> usize {
    let n = n_ctrl - 1;
    let u_clamped = u.clamp(knots[p], knots[n + 1]);
    if (u_clamped - knots[n + 1]).abs() <= 1e-14 {
        let mut s = n;
        while s > p && (knots[s] - knots[n + 1]).abs() <= 1e-14 {
            s -= 1;
        }
        return s;
    }
    let mut low = p;
    let mut high = n + 1;
    let mut mid = (low + high) / 2;
    while u_clamped < knots[mid] || u_clamped >= knots[mid + 1] {
        if u_clamped < knots[mid] {
            high = mid;
        } else {
            low = mid;
        }
        mid = (low + high) / 2;
        if high <= low + 1 {
            return low;
        }
    }
    mid
}

/// Computes non-vanishing B-spline basis functions `N_{i,p}(u)` and their first derivatives `N'_{i,p}(u)`
/// for `i in (span - p)..=span` (Piegl & Tiller Algorithm A2.3).
/// Returns `(basis, d_basis)`, each of length `p + 1`.
pub fn bspline_basis_and_deriv(
    span: usize,
    u_in: f64,
    p: usize,
    knots: &[f64],
) -> (Vec<f64>, Vec<f64>) {
    let u = u_in.clamp(knots[p], knots[knots.len() - 1 - p]);
    let m = p + 1;
    let mut ndu = vec![vec![0.0; m]; m];
    let mut left = vec![0.0; m];
    let mut right = vec![0.0; m];
    ndu[0][0] = 1.0;

    for j in 1..=p {
        left[j] = u - knots[span + 1 - j];
        right[j] = knots[span + j] - u;
        let mut saved = 0.0;
        for r in 0..j {
            ndu[j][r] = right[r + 1] + left[j - r];
            let denom = ndu[j][r];
            let temp = if denom.abs() > 1e-15 {
                ndu[r][j - 1] / denom
            } else {
                0.0
            };
            ndu[r][j] = saved + right[r + 1] * temp;
            saved = left[j - r] * temp;
        }
        ndu[j][j] = saved;
    }

    let mut basis = vec![0.0; m];
    for j in 0..=p {
        basis[j] = ndu[j][p];
    }

    let mut d_basis = vec![0.0; m];
    if p == 0 {
        return (basis, d_basis);
    }

    for r in 0..=p {
        let mut d = 0.0;
        if r >= 1 {
            let denom = ndu[p][r - 1];
            if denom.abs() > 1e-15 {
                d += ndu[r - 1][p - 1] / denom;
            }
        }
        if r < p {
            let denom = ndu[p][r];
            if denom.abs() > 1e-15 {
                d -= ndu[r][p - 1] / denom;
            }
        }
        d_basis[r] = (p as f64) * d;
    }

    (basis, d_basis)
}

/// Evaluates a 3D rational (or non-rational) NURBS curve `C(t)` and its first derivative `C'(t)`.
pub fn eval_nurbs_curve_3d(
    degree: usize,
    knots: &[f64],
    poles: &[[f64; 3]],
    weights: Option<&[f64]>,
    t: f64,
) -> Option<([f64; 3], [f64; 3])> {
    let n_ctrl = poles.len();
    if n_ctrl == 0 || n_ctrl <= degree || knots.len() < n_ctrl + degree + 1 {
        return None;
    }
    let span = find_knot_span(n_ctrl, degree, t, knots);
    let (n_b, dn_b) = bspline_basis_and_deriv(span, t, degree, knots);

    let mut cw = [0.0; 3];
    let mut dcw = [0.0; 3];
    let mut w_sum = 0.0;
    let mut dw_sum = 0.0;

    for j in 0..=degree {
        let idx = span - degree + j;
        let w = weights.and_then(|ws| ws.get(idx).copied()).unwrap_or(1.0);
        let p = poles[idx];
        let nw = n_b[j] * w;
        let dnw = dn_b[j] * w;
        for k in 0..3 {
            cw[k] += nw * p[k];
            dcw[k] += dnw * p[k];
        }
        w_sum += nw;
        dw_sum += dnw;
    }

    if w_sum.abs() <= 1e-15 {
        return None;
    }
    let pos = [cw[0] / w_sum, cw[1] / w_sum, cw[2] / w_sum];
    let deriv = [
        (dcw[0] - dw_sum * pos[0]) / w_sum,
        (dcw[1] - dw_sum * pos[1]) / w_sum,
        (dcw[2] - dw_sum * pos[2]) / w_sum,
    ];
    Some((pos, deriv))
}

/// Evaluates a 2D rational (or non-rational) NURBS pcurve `C(t)` in `(u, v)` parameter space.
pub fn eval_nurbs_curve_2d(
    degree: usize,
    knots: &[f64],
    poles: &[[f64; 2]],
    weights: Option<&[f64]>,
    t: f64,
) -> Option<([f64; 2], [f64; 2])> {
    let n_ctrl = poles.len();
    if n_ctrl == 0 || n_ctrl <= degree || knots.len() < n_ctrl + degree + 1 {
        return None;
    }
    let span = find_knot_span(n_ctrl, degree, t, knots);
    let (n_b, dn_b) = bspline_basis_and_deriv(span, t, degree, knots);

    let mut cw = [0.0; 2];
    let mut dcw = [0.0; 2];
    let mut w_sum = 0.0;
    let mut dw_sum = 0.0;

    for j in 0..=degree {
        let idx = span - degree + j;
        let w = weights.and_then(|ws| ws.get(idx).copied()).unwrap_or(1.0);
        let p = poles[idx];
        let nw = n_b[j] * w;
        let dnw = dn_b[j] * w;
        for k in 0..2 {
            cw[k] += nw * p[k];
            dcw[k] += dnw * p[k];
        }
        w_sum += nw;
        dw_sum += dnw;
    }

    if w_sum.abs() <= 1e-15 {
        return None;
    }
    let pos = [cw[0] / w_sum, cw[1] / w_sum];
    let deriv = [
        (dcw[0] - dw_sum * pos[0]) / w_sum,
        (dcw[1] - dw_sum * pos[1]) / w_sum,
    ];
    Some((pos, deriv))
}

/// Evaluates a tensor-product rational (or non-rational) NURBS surface `S(u, v)`
/// along with partial derivatives `(dS/du, dS/dv)`.
/// `poles` is indexed as `poles[u_idx][v_idx]`.
#[allow(clippy::too_many_arguments)]
pub fn eval_nurbs_surface(
    degree_u: usize,
    degree_v: usize,
    knots_u: &[f64],
    knots_v: &[f64],
    poles: &[Vec<[f64; 3]>],
    weights: Option<&[Vec<f64>]>,
    u: f64,
    v: f64,
) -> Option<([f64; 3], [f64; 3], [f64; 3])> {
    let nu = poles.len();
    if nu == 0 || nu <= degree_u || knots_u.len() < nu + degree_u + 1 {
        return None;
    }
    let nv = poles[0].len();
    if nv == 0 || nv <= degree_v || knots_v.len() < nv + degree_v + 1 {
        return None;
    }
    if poles.iter().any(|row| row.len() != nv) {
        return None;
    }

    let span_u = find_knot_span(nu, degree_u, u, knots_u);
    let span_v = find_knot_span(nv, degree_v, v, knots_v);
    let (nu_b, dnu_b) = bspline_basis_and_deriv(span_u, u, degree_u, knots_u);
    let (nv_b, dnv_b) = bspline_basis_and_deriv(span_v, v, degree_v, knots_v);

    let mut sw = [0.0; 3];
    let mut dsw_u = [0.0; 3];
    let mut dsw_v = [0.0; 3];
    let mut w_sum = 0.0;
    let mut dw_u = 0.0;
    let mut dw_v = 0.0;

    for iu in 0..=degree_u {
        let idx_u = span_u - degree_u + iu;
        for iv in 0..=degree_v {
            let idx_v = span_v - degree_v + iv;
            let w = weights
                .and_then(|ws| ws.get(idx_u))
                .and_then(|row| row.get(idx_v))
                .copied()
                .unwrap_or(1.0);
            let p = poles[idx_u][idx_v];

            let b = nu_b[iu] * nv_b[iv] * w;
            let bu = dnu_b[iu] * nv_b[iv] * w;
            let bv = nu_b[iu] * dnv_b[iv] * w;

            for k in 0..3 {
                sw[k] += b * p[k];
                dsw_u[k] += bu * p[k];
                dsw_v[k] += bv * p[k];
            }
            w_sum += b;
            dw_u += bu;
            dw_v += bv;
        }
    }

    if w_sum.abs() <= 1e-15 {
        return None;
    }

    let pos = [sw[0] / w_sum, sw[1] / w_sum, sw[2] / w_sum];
    let du = [
        (dsw_u[0] - dw_u * pos[0]) / w_sum,
        (dsw_u[1] - dw_u * pos[1]) / w_sum,
        (dsw_u[2] - dw_u * pos[2]) / w_sum,
    ];
    let dv = [
        (dsw_v[0] - dw_v * pos[0]) / w_sum,
        (dsw_v[1] - dw_v * pos[1]) / w_sum,
        (dsw_v[2] - dw_v * pos[2]) / w_sum,
    ];
    Some((pos, du, dv))
}

/// Expands `(knot_value, multiplicity)` pairs into a flat non-decreasing knot vector.
/// Note: ACIS splines with `open` end conditions sometimes list endpoint multiplicity `degree`
/// instead of `degree + 1` (the classic de Boor convention without outer dummy knots).
/// If `total_knots == n_ctrl + degree - 1`, we duplicate the first and last knot once so
/// standard `n_ctrl + degree + 1` clamped evaluation applies identically.
pub fn expand_acis_knots(pairs: &[(f64, usize)], n_ctrl: usize, degree: usize) -> Vec<f64> {
    let mut flat = Vec::new();
    for &(val, mult) in pairs {
        for _ in 0..mult.max(1) {
            flat.push(val);
        }
    }
    let expected = n_ctrl + degree + 1;
    if flat.len() + 2 == expected && !flat.is_empty() {
        let first = flat[0];
        let last = *flat.last().unwrap_or(&0.0);
        let mut padded = Vec::with_capacity(expected);
        padded.push(first);
        padded.extend_from_slice(&flat);
        padded.push(last);
        return padded;
    }
    while flat.len() < expected && !flat.is_empty() {
        let last = *flat.last().unwrap_or(&1.0);
        flat.push(last);
    }
    flat
}
