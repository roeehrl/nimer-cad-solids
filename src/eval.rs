use crate::error::SolidError;
use crate::math::*;
use crate::model::*;
use std::f64::consts::{PI, TAU};

/// Evaluated 3D curve point and first derivative.
#[derive(Debug, Clone, Copy)]
pub struct CurveSample {
    pub pos: [f64; 3],
    pub tangent: [f64; 3],
}

/// Evaluated 3D surface point, partial derivatives, and outward natural surface normal.
#[derive(Debug, Clone, Copy)]
pub struct SurfaceSample {
    pub pos: [f64; 3],
    pub du: [f64; 3],
    pub dv: [f64; 3],
    pub normal: [f64; 3],
}

/// Metadata describing parameter periodicity and natural bounds of a surface.
#[derive(Debug, Clone, Copy)]
pub struct SurfaceDomain {
    pub u_period: Option<f64>,
    pub v_period: Option<f64>,
    pub u_bounds: Option<[f64; 2]>,
    pub v_bounds: Option<[f64; 2]>,
    pub is_planar: bool,
}

/// Evaluates an ACIS curve entity at parameter `t`.
pub fn eval_curve(kind: &EntityKind, t: f64) -> Result<CurveSample, SolidError> {
    match kind {
        EntityKind::StraightCurve(c) => {
            let pos = add3(c.root, scale3(c.dir, t));
            Ok(CurveSample {
                pos,
                tangent: c.dir,
            })
        }
        EntityKind::EllipseCurve(e) => {
            let n_unit = normalize3(e.normal).ok_or_else(|| {
                SolidError::InvalidGeometry("ellipse-curve has zero normal".to_string())
            })?;
            let a = e.major_axis;
            let b = scale3(cross3(n_unit, a), e.radius_ratio);
            let (st, ct) = t.sin_cos();
            let pos = add3(e.center, add3(scale3(a, ct), scale3(b, st)));
            let tangent = add3(scale3(a, -st), scale3(b, ct));
            Ok(CurveSample { pos, tangent })
        }
        EntityKind::IntcurveCurve(ic) => {
            let (t_min, t_max) = intcurve_domain(ic)?;
            let eff_t = if ic.sense == Sense::Reversed && (t < t_min - 1e-9 || t > t_max + 1e-9) {
                (-t).clamp(t_min, t_max)
            } else {
                t.clamp(t_min, t_max)
            };
            let (pos, mut tangent) = eval_nurbs_curve_3d(
                ic.degree,
                &ic.knots,
                &ic.poles,
                ic.weights.as_deref(),
                eff_t,
            )
            .ok_or_else(|| {
                SolidError::InvalidGeometry("failed to evaluate intcurve-curve NURBS".to_string())
            })?;
            if ic.sense == Sense::Reversed {
                tangent = scale3(tangent, -1.0);
            }
            Ok(CurveSample { pos, tangent })
        }
        other => Err(SolidError::InvalidGeometry(format!(
            "record '{}' is not an evaluable 3D curve",
            other.type_name()
        ))),
    }
}

pub fn intcurve_domain(ic: &IntcurveCurveData) -> Result<(f64, f64), SolidError> {
    let n = ic.poles.len();
    if n <= ic.degree || ic.knots.len() < n + ic.degree + 1 {
        return Err(SolidError::InvalidGeometry(
            "intcurve-curve has insufficient poles or knots".to_string(),
        ));
    }
    Ok((ic.knots[ic.degree], ic.knots[n]))
}

/// Projects a 3D point `pt` onto `curve` to recover its curve parameter `t` (used when an ACIS v400 edge omits inline params).
pub fn project_point_to_curve_param(
    kind: &EntityKind,
    pt: [f64; 3],
    hint: Option<f64>,
) -> Result<f64, SolidError> {
    match kind {
        EntityKind::StraightCurve(c) => {
            let denom = len_sq3(c.dir);
            if denom <= 1e-20 {
                return Err(SolidError::InvalidGeometry(
                    "straight-curve has zero direction".to_string(),
                ));
            }
            Ok(dot3(sub3(pt, c.root), c.dir) / denom)
        }
        EntityKind::EllipseCurve(e) => {
            let n_unit = normalize3(e.normal).ok_or_else(|| {
                SolidError::InvalidGeometry("ellipse-curve has zero normal".to_string())
            })?;
            let a = e.major_axis;
            let b = scale3(cross3(n_unit, a), e.radius_ratio);
            let aa = len_sq3(a);
            let bb = len_sq3(b);
            if aa <= 1e-20 || bb <= 1e-20 {
                return Err(SolidError::InvalidGeometry(
                    "ellipse-curve has degenerate axes".to_string(),
                ));
            }
            let d = sub3(pt, e.center);
            let x = dot3(d, a) / aa;
            let y = dot3(d, b) / bb;
            let mut t = y.atan2(x);
            if let Some(h) = hint {
                while t - h > PI {
                    t -= TAU;
                }
                while t - h < -PI {
                    t += TAU;
                }
            }
            Ok(t)
        }
        EntityKind::IntcurveCurve(ic) => {
            let (t_min, t_max) = intcurve_domain(ic)?;
            let samples = 32usize;
            let mut best_t = hint.unwrap_or(t_min).clamp(t_min, t_max);
            let mut best_d2 = eval_curve(kind, best_t)
                .map(|s| len_sq3(sub3(s.pos, pt)))
                .unwrap_or(f64::INFINITY);

            for i in 0..=samples {
                let f = (i as f64) / (samples as f64);
                let cand = t_min + f * (t_max - t_min);
                if let Ok(s) = eval_curve(kind, cand) {
                    let d2 = len_sq3(sub3(s.pos, pt));
                    if d2 < best_d2 {
                        best_d2 = d2;
                        best_t = cand;
                    }
                }
            }

            let mut t = best_t;
            for _ in 0..10 {
                let Ok(s) = eval_curve(kind, t) else {
                    break;
                };
                let diff = sub3(s.pos, pt);
                let denom = len_sq3(s.tangent);
                if denom <= 1e-20 {
                    break;
                }
                let step = dot3(diff, s.tangent) / denom;
                t = (t - step).clamp(t_min, t_max);
                if step.abs() < 1e-12 {
                    break;
                }
            }
            Ok(t)
        }
        other => Err(SolidError::InvalidGeometry(format!(
            "cannot project onto non-curve '{}'",
            other.type_name()
        ))),
    }
}

/// Returns parameter domain and periodicity metadata for an ACIS surface.
pub fn surface_domain(kind: &EntityKind) -> Result<SurfaceDomain, SolidError> {
    match kind {
        EntityKind::PlaneSurface(_) => Ok(SurfaceDomain {
            u_period: None,
            v_period: None,
            u_bounds: None,
            v_bounds: None,
            is_planar: true,
        }),
        EntityKind::ConeSurface(_) => Ok(SurfaceDomain {
            u_period: None,
            v_period: Some(TAU),
            u_bounds: None,
            v_bounds: Some([-PI, PI]),
            is_planar: false,
        }),
        EntityKind::SphereSurface(_) => Ok(SurfaceDomain {
            u_period: None,
            v_period: Some(TAU),
            u_bounds: Some([-0.5 * PI, 0.5 * PI]),
            v_bounds: Some([-PI, PI]),
            is_planar: false,
        }),
        EntityKind::TorusSurface(_) => Ok(SurfaceDomain {
            u_period: Some(TAU),
            v_period: Some(TAU),
            u_bounds: Some([-PI, PI]),
            v_bounds: Some([-PI, PI]),
            is_planar: false,
        }),
        EntityKind::SplineSurface(sp) => {
            let nu = sp.poles.len();
            let nv = sp.poles.first().map(|r| r.len()).unwrap_or(0);
            if nu <= sp.degree_u
                || nv <= sp.degree_v
                || sp.knots_u.len() < nu + sp.degree_u + 1
                || sp.knots_v.len() < nv + sp.degree_v + 1
            {
                return Err(SolidError::InvalidGeometry(
                    "spline-surface control net / knot mismatch".to_string(),
                ));
            }
            let u0 = sp.knots_u[sp.degree_u];
            let u1 = sp.knots_u[nu];
            let v0 = sp.knots_v[sp.degree_v];
            let v1 = sp.knots_v[nv];
            let u_period = matches!(sp.closure_u, ParamClosure::Periodic | ParamClosure::Closed)
                .then_some(u1 - u0);
            let v_period = matches!(sp.closure_v, ParamClosure::Periodic | ParamClosure::Closed)
                .then_some(v1 - v0);
            Ok(SurfaceDomain {
                u_period,
                v_period,
                u_bounds: Some([u0, u1]),
                v_bounds: Some([v0, v1]),
                is_planar: false,
            })
        }
        other => Err(SolidError::InvalidGeometry(format!(
            "record '{}' is not an evaluable surface",
            other.type_name()
        ))),
    }
}

type OrthoFrame3 = ([f64; 3], [f64; 3], [f64; 3]);
type ConeFrame3 = ([f64; 3], [f64; 3], [f64; 3], f64);

fn plane_frame(p: &PlaneSurfaceData) -> Result<OrthoFrame3, SolidError> {
    let n = normalize3(p.normal)
        .ok_or_else(|| SolidError::InvalidGeometry("plane-surface has zero normal".to_string()))?;
    let u_proj = sub3(p.u_dir, scale3(n, dot3(p.u_dir, n)));
    let u = if let Some(unit) = normalize3(u_proj) {
        unit
    } else {
        orthonormal_basis(n)
            .ok_or_else(|| SolidError::InvalidGeometry("degenerate plane normal".to_string()))?
            .0
    };
    let mut v = cross3(n, u);
    if p.reverse_v {
        v = scale3(v, -1.0);
    }
    Ok((u, v, n))
}

fn cone_frame(c: &ConeSurfaceData) -> Result<ConeFrame3, SolidError> {
    let axis_unit = normalize3(c.axis)
        .ok_or_else(|| SolidError::InvalidGeometry("cone-surface has zero axis".to_string()))?;
    let r0 = len3(c.major_axis);
    if r0 <= 1e-15 {
        return Err(SolidError::InvalidGeometry(
            "cone-surface has zero major_axis".to_string(),
        ));
    }
    let a_unit = scale3(c.major_axis, 1.0 / r0);
    let mut b_unit = normalize3(cross3(axis_unit, a_unit)).ok_or_else(|| {
        SolidError::InvalidGeometry("cone-surface axis parallel to major_axis".to_string())
    })?;
    if c.reverse_v {
        b_unit = scale3(b_unit, -1.0);
    }
    Ok((axis_unit, a_unit, b_unit, r0))
}

fn sphere_frame(s: &SphereSurfaceData) -> Result<OrthoFrame3, SolidError> {
    if s.radius.abs() <= 1e-15 {
        return Err(SolidError::InvalidGeometry(
            "sphere-surface has zero radius".to_string(),
        ));
    }
    let p_unit = normalize3(s.pole_dir).ok_or_else(|| {
        SolidError::InvalidGeometry("sphere-surface has zero pole_dir".to_string())
    })?;
    let x_proj = sub3(s.uv_oridir, scale3(p_unit, dot3(s.uv_oridir, p_unit)));
    let x_unit = normalize3(x_proj).ok_or_else(|| {
        SolidError::InvalidGeometry("sphere-surface uv_oridir parallel to pole_dir".to_string())
    })?;
    let mut y_unit = cross3(p_unit, x_unit);
    if s.reverse_v {
        y_unit = scale3(y_unit, -1.0);
    }
    Ok((x_unit, y_unit, p_unit))
}

fn torus_frame(t: &TorusSurfaceData) -> Result<OrthoFrame3, SolidError> {
    if t.minor_radius.abs() <= 1e-15 {
        return Err(SolidError::InvalidGeometry(
            "torus-surface has zero minor_radius".to_string(),
        ));
    }
    let n_unit = normalize3(t.normal)
        .ok_or_else(|| SolidError::InvalidGeometry("torus-surface has zero normal".to_string()))?;
    let x_proj = sub3(t.uv_oridir, scale3(n_unit, dot3(t.uv_oridir, n_unit)));
    let x_unit = normalize3(x_proj).ok_or_else(|| {
        SolidError::InvalidGeometry("torus-surface uv_oridir parallel to normal".to_string())
    })?;
    let mut y_unit = cross3(n_unit, x_unit);
    if t.reverse_v {
        y_unit = scale3(y_unit, -1.0);
    }
    Ok((x_unit, y_unit, n_unit))
}

/// Evaluates an ACIS surface entity at `(u, v)`, returning position, partial derivatives `(du, dv)`, and natural outward normal.
pub fn eval_surface(kind: &EntityKind, u: f64, v: f64) -> Result<SurfaceSample, SolidError> {
    match kind {
        EntityKind::PlaneSurface(p) => {
            let (u_dir, v_dir, normal) = plane_frame(p)?;
            let pos = add3(p.root, add3(scale3(u_dir, u), scale3(v_dir, v)));
            Ok(SurfaceSample {
                pos,
                du: u_dir,
                dv: v_dir,
                normal,
            })
        }
        EntityKind::ConeSurface(c) => {
            let (axis_unit, a_unit, b_unit, r0) = cone_frame(c)?;
            let a = scale3(a_unit, r0);
            let b = scale3(b_unit, r0 * c.radius_ratio);
            let u_eff = u * if c.u_scale.abs() > 1e-15 {
                c.u_scale
            } else {
                1.0
            };
            let k = 1.0 + (u_eff * c.sin_angle) / r0;
            let (sv, cv) = v.sin_cos();
            let rad_base = add3(scale3(a, cv), scale3(b, sv));
            let drad_dv = add3(scale3(a, -sv), scale3(b, cv));

            let pos = add3(
                c.root,
                add3(scale3(axis_unit, u_eff * c.cos_angle), scale3(rad_base, k)),
            );
            let u_sc = if c.u_scale.abs() > 1e-15 {
                c.u_scale
            } else {
                1.0
            };
            let du = scale3(
                add3(
                    scale3(axis_unit, c.cos_angle),
                    scale3(rad_base, c.sin_angle / r0),
                ),
                u_sc,
            );
            let dv = scale3(drad_dv, k);

            // Analytic outward normal ( remains well-defined even at the cone apex where k == 0! )
            let radial_out = normalize3(add3(
                scale3(a_unit, cv / r0),
                scale3(b_unit, sv / (r0 * c.radius_ratio.abs().max(1e-12))),
            ))
            .unwrap_or(a_unit);
            let normal = normalize3(sub3(
                scale3(radial_out, c.cos_angle),
                scale3(axis_unit, c.sin_angle),
            ))
            .unwrap_or(radial_out);

            Ok(SurfaceSample {
                pos,
                du,
                dv,
                normal,
            })
        }
        EntityKind::SphereSurface(s) => {
            let (x_unit, y_unit, p_unit) = sphere_frame(s)?;
            let (su, cu) = u.sin_cos();
            let (sv, cv) = v.sin_cos();
            let eq = add3(scale3(x_unit, cv), scale3(y_unit, sv));
            let eq_dv = add3(scale3(x_unit, -sv), scale3(y_unit, cv));
            let dir = add3(scale3(eq, cu), scale3(p_unit, su));

            let pos = add3(s.center, scale3(dir, s.radius));
            let du = scale3(add3(scale3(eq, -su), scale3(p_unit, cu)), s.radius);
            let dv = scale3(eq_dv, s.radius * cu);
            let normal = if s.radius >= 0.0 {
                dir
            } else {
                scale3(dir, -1.0)
            };

            Ok(SurfaceSample {
                pos,
                du,
                dv,
                normal,
            })
        }
        EntityKind::TorusSurface(t) => {
            let (x_unit, y_unit, n_unit) = torus_frame(t)?;
            let (su, cu) = u.sin_cos();
            let (sv, cv) = v.sin_cos();
            let ring = add3(scale3(x_unit, cv), scale3(y_unit, sv));
            let ring_dv = add3(scale3(x_unit, -sv), scale3(y_unit, cv));

            let rad = t.major_radius + t.minor_radius * cu;
            let pos = add3(
                t.center,
                add3(scale3(ring, rad), scale3(n_unit, t.minor_radius * su)),
            );
            let du = add3(
                scale3(ring, -t.minor_radius * su),
                scale3(n_unit, t.minor_radius * cu),
            );
            let dv = scale3(ring_dv, rad);
            // Analytic outward normal (remains well-defined even at the spindle/vortex pinch where `rad == 0`!)
            let mut normal = add3(scale3(ring, cu), scale3(n_unit, su));
            if t.minor_radius < 0.0 {
                normal = scale3(normal, -1.0);
            }
            let normal = normalize3(normal).unwrap_or(n_unit);
            Ok(SurfaceSample {
                pos,
                du,
                dv,
                normal,
            })
        }
        EntityKind::SplineSurface(sp) => {
            let (pos, du, dv) = eval_nurbs_surface(
                sp.degree_u,
                sp.degree_v,
                &sp.knots_u,
                &sp.knots_v,
                &sp.poles,
                sp.weights.as_deref(),
                u,
                v,
            )
            .ok_or_else(|| {
                SolidError::InvalidGeometry("failed to evaluate spline-surface NURBS".to_string())
            })?;

            let mut raw_n = cross3(du, dv);
            if len_sq3(raw_n) <= 1e-24 {
                // Perturb slightly away from pole/boundary singularity to obtain limiting normal
                let nu = sp.poles.len();
                let nv = sp.poles[0].len();
                let u_mid = 0.5 * (sp.knots_u[sp.degree_u] + sp.knots_u[nu]);
                let v_mid = 0.5 * (sp.knots_v[sp.degree_v] + sp.knots_v[nv]);
                let u_eps = u + 1e-5 * (u_mid - u);
                let v_eps = v + 1e-5 * (v_mid - v);
                if let Some((_, du2, dv2)) = eval_nurbs_surface(
                    sp.degree_u,
                    sp.degree_v,
                    &sp.knots_u,
                    &sp.knots_v,
                    &sp.poles,
                    sp.weights.as_deref(),
                    u_eps,
                    v_eps,
                ) {
                    raw_n = cross3(du2, dv2);
                }
            }
            let mut normal = normalize3(raw_n).unwrap_or([0.0, 0.0, 1.0]);
            if sp.sense == Sense::Reversed {
                normal = scale3(normal, -1.0);
            }
            Ok(SurfaceSample {
                pos,
                du,
                dv,
                normal,
            })
        }
        other => Err(SolidError::InvalidGeometry(format!(
            "record '{}' is not an evaluable surface",
            other.type_name()
        ))),
    }
}

#[inline]
pub fn unwrap_periodic_angle(val: f64, reference: f64, period: f64) -> f64 {
    if !val.is_finite() || !reference.is_finite() || !period.is_finite() || period <= 1e-12 {
        return val;
    }
    let k = ((reference - val) / period).round();
    val + k * period
}

/// Projects a 3D point `pt` onto `surface` to obtain `(u, v)` coordinates, using `hint_uv` to unwrap
/// periodic seams (`±2π`) and resolve apex/pole longitudinal ambiguity.
pub fn project_point_to_surface_uv(
    kind: &EntityKind,
    pt: [f64; 3],
    hint_uv: Option<[f64; 2]>,
) -> Result<[f64; 2], SolidError> {
    match kind {
        EntityKind::PlaneSurface(p) => {
            let (u_dir, v_dir, _) = plane_frame(p)?;
            let d = sub3(pt, p.root);
            Ok([dot3(d, u_dir), dot3(d, v_dir)])
        }
        EntityKind::ConeSurface(c) => {
            let (axis_unit, a_unit, b_unit, r0) = cone_frame(c)?;
            let d = sub3(pt, c.root);
            let z = dot3(d, axis_unit);
            let u_sc = if c.u_scale.abs() > 1e-15 {
                c.u_scale
            } else {
                1.0
            };
            let u = if c.cos_angle.abs() > 1e-12 {
                z / (c.cos_angle * u_sc)
            } else if c.sin_angle.abs() > 1e-12 {
                let radial_vec = sub3(d, scale3(axis_unit, z));
                (len3(radial_vec) - r0) / (c.sin_angle * u_sc)
            } else {
                z / u_sc
            };

            let x = dot3(d, a_unit) / r0;
            let y = dot3(d, b_unit) / (r0 * c.radius_ratio.abs().max(1e-12));
            let mut v = if x * x + y * y <= 1e-18 {
                // At cone apex singularity: preserve longitudinal continuity with hint
                hint_uv.map(|h| h[1]).unwrap_or(0.0)
            } else {
                y.atan2(x)
            };
            if let Some(h) = hint_uv {
                v = unwrap_periodic_angle(v, h[1], TAU);
            }
            Ok([u, v])
        }
        EntityKind::SphereSurface(s) => {
            let (x_unit, y_unit, p_unit) = sphere_frame(s)?;
            let d = sub3(pt, s.center);
            let d_unit = normalize3(d).unwrap_or(p_unit);
            let dir = if s.radius >= 0.0 {
                d_unit
            } else {
                scale3(d_unit, -1.0)
            };
            let sin_u = dot3(dir, p_unit).clamp(-1.0, 1.0);
            let u = sin_u.asin();
            let x = dot3(dir, x_unit);
            let y = dot3(dir, y_unit);
            let mut v = if x * x + y * y <= 1e-18 {
                // North/south pole singularity: inherit longitude from hint
                hint_uv.map(|h| h[1]).unwrap_or(0.0)
            } else {
                y.atan2(x)
            };
            if let Some(h) = hint_uv {
                v = unwrap_periodic_angle(v, h[1], TAU);
            }
            Ok([u, v])
        }
        EntityKind::TorusSurface(t) => {
            let (x_unit, y_unit, n_unit) = torus_frame(t)?;
            let d = sub3(pt, t.center);
            let x = dot3(d, x_unit);
            let y = dot3(d, y_unit);
            let z = dot3(d, n_unit);
            let mut v = if x * x + y * y <= 1e-18 {
                hint_uv.map(|h| h[1]).unwrap_or(0.0)
            } else {
                y.atan2(x)
            };
            let rho = (x * x + y * y).sqrt();
            let r_sign = if t.minor_radius >= 0.0 { 1.0 } else { -1.0 };
            let mut u = if (rho - t.major_radius).abs() <= 1e-15 && z.abs() <= 1e-15 {
                hint_uv.map(|h| h[0]).unwrap_or(0.0)
            } else {
                (z * r_sign).atan2((rho - t.major_radius) * r_sign)
            };
            // For spindle/vortex tori (`|minor_radius| > major_radius`), a point near the axis
            // can also lie on the inner sheet where `major_radius + minor_radius * cos(u) < 0`.
            if t.minor_radius.abs() > t.major_radius.abs() {
                let u_alt = (z * r_sign).atan2((-rho - t.major_radius) * r_sign);
                if let Some(h) = hint_uv {
                    let u_w = unwrap_periodic_angle(u, h[0], TAU);
                    let u_alt_w = unwrap_periodic_angle(u_alt, h[0], TAU);
                    if (u_alt_w - h[0]).abs() < (u_w - h[0]).abs() {
                        u = u_alt;
                    }
                }
            }
            if let Some(h) = hint_uv {
                u = unwrap_periodic_angle(u, h[0], TAU);
                v = unwrap_periodic_angle(v, h[1], TAU);
            }
            Ok([u, v])
        }
        EntityKind::SplineSurface(_sp) => {
            let dom = surface_domain(kind)?;
            let [u0, u1] = dom.u_bounds.unwrap_or([0.0, 1.0]);
            let [v0, v1] = dom.v_bounds.unwrap_or([0.0, 1.0]);
            let bound_param = |val: f64, lo: f64, hi: f64, period: Option<f64>| -> f64 {
                if let Some(p) = period {
                    if p > 1e-12 {
                        return lo + (val - lo).rem_euclid(p);
                    }
                }
                val.clamp(lo, hi)
            };

            let refine_gn = |u_init: f64, v_init: f64| -> (f64, f64, f64) {
                let mut u = bound_param(u_init, u0, u1, dom.u_period);
                let mut v = bound_param(v_init, v0, v1, dom.v_period);
                let mut err2 = eval_surface(kind, u, v)
                    .map(|s| len_sq3(sub3(s.pos, pt)))
                    .unwrap_or(f64::INFINITY);
                for _ in 0..16 {
                    let Ok(s) = eval_surface(kind, u, v) else {
                        break;
                    };
                    let r = sub3(s.pos, pt);
                    err2 = len_sq3(r);
                    if err2 <= 1e-22 {
                        break;
                    }
                    let guu = dot3(s.du, s.du) + 1e-12;
                    let guv = dot3(s.du, s.dv);
                    let gvv = dot3(s.dv, s.dv) + 1e-12;
                    let bu = dot3(s.du, r);
                    let bv = dot3(s.dv, r);
                    let det = guu * gvv - guv * guv;
                    if det.abs() <= 1e-24 {
                        break;
                    }
                    let du_step = (gvv * bu - guv * bv) / det;
                    let dv_step = (guu * bv - guv * bu) / det;
                    let mut alpha = 1.0;
                    let mut improved = false;
                    for _ in 0..6 {
                        let nu = bound_param(u - alpha * du_step, u0, u1, dom.u_period);
                        let nv = bound_param(v - alpha * dv_step, v0, v1, dom.v_period);
                        if let Ok(ns) = eval_surface(kind, nu, nv) {
                            let nerr2 = len_sq3(sub3(ns.pos, pt));
                            if nerr2 <= err2 {
                                u = nu;
                                v = nv;
                                err2 = nerr2;
                                improved = true;
                                break;
                            }
                        }
                        alpha *= 0.5;
                    }
                    if !improved || (du_step.abs() < 1e-11 && dv_step.abs() < 1e-11) {
                        break;
                    }
                }
                (u, v, err2)
            };

            // Try local Gauss-Newton from `hint_uv` first to preserve UV continuity across micro-spans & folds.
            let mut u;
            let mut v;
            let fast_tol2 = 1e-6;
            if let Some(h) = hint_uv {
                let (hu, hv, herr2) = refine_gn(h[0], h[1]);
                if herr2 <= fast_tol2 {
                    u = hu;
                    v = hv;
                } else {
                    let grid = 16usize;
                    let mut best_uv = [hu, hv];
                    let mut best_d2 = herr2;
                    for iu in 0..=grid {
                        let fu = (iu as f64) / (grid as f64);
                        let cu = u0 + fu * (u1 - u0);
                        for iv in 0..=grid {
                            let fv = (iv as f64) / (grid as f64);
                            let cv = v0 + fv * (v1 - v0);
                            if let Ok(s) = eval_surface(kind, cu, cv) {
                                let d2 = len_sq3(sub3(s.pos, pt));
                                if d2 < best_d2 {
                                    best_d2 = d2;
                                    best_uv = [cu, cv];
                                }
                            }
                        }
                    }
                    let (ru, rv, _) = refine_gn(best_uv[0], best_uv[1]);
                    u = ru;
                    v = rv;
                }
            } else {
                let grid = 16usize;
                let mut best_uv = [0.5 * (u0 + u1), 0.5 * (v0 + v1)];
                let mut best_d2 = eval_surface(kind, best_uv[0], best_uv[1])
                    .map(|s| len_sq3(sub3(s.pos, pt)))
                    .unwrap_or(f64::INFINITY);
                for iu in 0..=grid {
                    let fu = (iu as f64) / (grid as f64);
                    let cu = u0 + fu * (u1 - u0);
                    for iv in 0..=grid {
                        let fv = (iv as f64) / (grid as f64);
                        let cv = v0 + fv * (v1 - v0);
                        if let Ok(s) = eval_surface(kind, cu, cv) {
                            let d2 = len_sq3(sub3(s.pos, pt));
                            if d2 < best_d2 {
                                best_d2 = d2;
                                best_uv = [cu, cv];
                            }
                        }
                    }
                }
                let (ru, rv, _) = refine_gn(best_uv[0], best_uv[1]);
                u = ru;
                v = rv;
            }

            if let Some(h) = hint_uv {
                if let Some(up) = dom.u_period {
                    u = unwrap_periodic_angle(u, h[0], up);
                }
                if let Some(vp) = dom.v_period {
                    v = unwrap_periodic_angle(v, h[1], vp);
                }
            }
            Ok([u, v])
        }
        other => Err(SolidError::InvalidGeometry(format!(
            "cannot project onto non-surface '{}'",
            other.type_name()
        ))),
    }
}

/// Evaluates a 2D `Pcurve` at normalized or curve parameter `t`.
pub fn eval_pcurve_uv(pc: &PcurveData, t: f64) -> Option<[f64; 2]> {
    if pc.poles_uv.is_empty() {
        return None;
    }
    let n = pc.poles_uv.len();
    if n <= pc.degree || pc.knots.len() < n + pc.degree + 1 {
        return None;
    }
    let t0 = pc.knots[pc.degree];
    let t1 = pc.knots[n];
    let eff_t = t.clamp(t0, t1);
    let (uv, _) = eval_nurbs_curve_2d(
        pc.degree,
        &pc.knots,
        &pc.poles_uv,
        pc.weights.as_deref(),
        eff_t,
    )?;
    Some([uv[0] + pc.offset_uv[0], uv[1] + pc.offset_uv[1]])
}
