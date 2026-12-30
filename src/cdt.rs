use crate::error::SolidError;
use crate::math::{dist2, incircle_exact, orient2d_exact, polygon_signed_area_2d, sub2};
use std::collections::HashSet;

/// A 2D UV vertex paired with its shared 3D vertex index in the solid's watertight vertex pool.
#[derive(Debug, Clone, Copy)]
pub struct UvVertex {
    pub uv: [f64; 2],
    pub v3d: u32,
}

/// Output triangle in UV space + mapped 3D vertex indices.
#[derive(Debug, Clone, Copy)]
pub struct UvTriangle {
    pub uv_indices: [usize; 3],
    pub v3d: [u32; 3],
    pub centroid_uv: [f64; 2],
}

fn clean_uv_loop(pts: &[UvVertex]) -> Vec<UvVertex> {
    let mut out: Vec<UvVertex> = Vec::with_capacity(pts.len());
    for &v in pts {
        if let Some(last) = out.last() {
            if dist2(last.uv, v.uv) <= 1e-12 {
                continue;
            }
        }
        out.push(v);
    }
    while out.len() > 1 && dist2(out[0].uv, out.last().unwrap().uv) <= 1e-12 {
        out.pop();
    }
    out
}

#[inline]
fn point_in_or_on_ccw_tri(a: [f64; 2], b: [f64; 2], c: [f64; 2], p: [f64; 2]) -> bool {
    orient2d_exact(a, b, p) >= -1e-15
        && orient2d_exact(b, c, p) >= -1e-15
        && orient2d_exact(c, a, p) >= -1e-15
}

/// Exact point-in-polygon winding/crossing check in 2D UV space.
pub fn point_inside_uv_polygon(loop_pts: &[UvVertex], p: [f64; 2]) -> bool {
    let n = loop_pts.len();
    if n < 3 {
        return false;
    }
    let mut inside = false;
    let mut j = n - 1;
    for i in 0..n {
        let pi = loop_pts[i].uv;
        let pj = loop_pts[j].uv;
        if (pi[1] > p[1]) != (pj[1] > p[1]) {
            let x_cross = pj[0] + (p[1] - pj[1]) * (pi[0] - pj[0]) / (pi[1] - pj[1]);
            if p[0] < x_cross {
                inside = !inside;
            }
        }
        j = i;
    }
    inside
}

/// Minimum distance from `p` to any boundary segment of `loop_pts`.
pub fn min_dist_to_loop_edges(loop_pts: &[UvVertex], p: [f64; 2]) -> f64 {
    let n = loop_pts.len();
    if n == 0 {
        return f64::INFINITY;
    }
    let mut best = f64::INFINITY;
    for i in 0..n {
        let a = loop_pts[i].uv;
        let b = loop_pts[(i + 1) % n].uv;
        let ab = sub2(b, a);
        let ap = sub2(p, a);
        let len2 = ab[0] * ab[0] + ab[1] * ab[1];
        let d = if len2 <= 1e-24 {
            dist2(a, p)
        } else {
            let t = ((ap[0] * ab[0] + ap[1] * ab[1]) / len2).clamp(0.0, 1.0);
            let proj = [a[0] + t * ab[0], a[1] + t * ab[1]];
            dist2(proj, p)
        };
        if d < best {
            best = d;
        }
    }
    best
}

/// Bridges a CW hole into a CCW outer polygon using Eberly's exact horizontal visibility algorithm.
fn bridge_hole_into_polygon(poly: &mut Vec<UvVertex>, hole: &[UvVertex]) -> Result<(), SolidError> {
    if hole.len() < 3 || poly.len() < 3 {
        return Err(SolidError::InvalidGeometry(
            "degenerate outer or hole loop in UV triangulation".to_string(),
        ));
    }

    // Find rightmost vertex `M` of the hole
    let mut m_idx = 0usize;
    for (idx, v) in hole.iter().enumerate().skip(1) {
        if v.uv[0] > hole[m_idx].uv[0]
            || ((v.uv[0] - hole[m_idx].uv[0]).abs() <= 1e-14 && v.uv[1] < hole[m_idx].uv[1])
        {
            m_idx = idx;
        }
    }
    let m = hole[m_idx].uv;

    // Intersect horizontal ray `(m.x, m.y) -> (+inf, m.y)` with all edges of `poly`
    let n = poly.len();
    let mut best_x = f64::INFINITY;
    let mut best_edge_cand: Option<(usize, [f64; 2])> = None;

    for i in 0..n {
        let j = (i + 1) % n;
        let a = poly[i].uv;
        let b = poly[j].uv;

        // Check if horizontal line y = m[1] intersects segment a..b with downward or upward crossing
        if (a[1] - m[1]).abs() <= 1e-13 && (b[1] - m[1]).abs() <= 1e-13 {
            // Horizontal segment at same y
            let (cand_idx, cx) = if a[0] <= b[0] && a[0] >= m[0] - 1e-12 {
                (i, a[0])
            } else if b[0] >= m[0] - 1e-12 {
                (j, b[0])
            } else {
                continue;
            };
            if cx < best_x {
                best_x = cx;
                best_edge_cand = Some((cand_idx, [cx, m[1]]));
            }
            continue;
        }

        let min_y = a[1].min(b[1]);
        let max_y = a[1].max(b[1]);
        if m[1] < min_y - 1e-13 || m[1] > max_y + 1e-13 {
            continue;
        }

        // For a CCW polygon (with CW holes), the interior lies to the LEFT of directed edge `a -> b`,
        // so a `+X` ray from an interior hole vertex exits the polygon along an UPWARD edge (`b[1] > a[1]`).
        if b[1] <= a[1] {
            continue;
        }
        let dy = b[1] - a[1];
        if dy.abs() <= 1e-15 {
            continue;
        }
        let t = ((m[1] - a[1]) / dy).clamp(0.0, 1.0);
        let x_int = a[0] + t * (b[0] - a[0]);
        if x_int >= m[0] - 1e-11 && x_int < best_x {
            best_x = x_int;
            // Pick endpoint with larger X (Eberly rule) or exact vertex if ray hits endpoint
            let cand = if (m[1] - a[1]).abs() <= 1e-12 {
                i
            } else if (m[1] - b[1]).abs() <= 1e-12 {
                j
            } else if a[0] >= b[0] {
                i
            } else {
                j
            };
            best_edge_cand = Some((cand, [x_int, m[1]]));
        }
    }

    let (p_idx, intersect_pt) = best_edge_cand.unwrap_or_else(|| {
        // Fallback: closest vertex to the right of M, or globally closest vertex
        let mut fallback = 0usize;
        let mut best_d = f64::INFINITY;
        for (idx, v) in poly.iter().enumerate() {
            let d = dist2(m, v.uv);
            if v.uv[0] >= m[0] - 1e-9 && d < best_d {
                best_d = d;
                fallback = idx;
            }
        }
        if best_d.is_infinite() {
            for (idx, v) in poly.iter().enumerate() {
                let d = dist2(m, v.uv);
                if d < best_d {
                    best_d = d;
                    fallback = idx;
                }
            }
        }
        (fallback, poly[fallback].uv)
    });

    let p_uv = poly[p_idx].uv;
    let mut bridge_idx = p_idx;

    if dist2(intersect_pt, p_uv) > 1e-12 && dist2(m, p_uv) > 1e-12 {
        // Orient visibility triangle `(m, intersect_pt, p_uv)` CCW
        let o = orient2d_exact(m, intersect_pt, p_uv);
        if o.abs() > 1e-14 {
            let (t0, t1, t2) = if o > 0.0 {
                (m, intersect_pt, p_uv)
            } else {
                (m, p_uv, intersect_pt)
            };

            let mut best_angle = f64::INFINITY;
            let mut best_dist = f64::INFINITY;

            for r in 0..n {
                let r_uv = poly[r].uv;
                if dist2(r_uv, m) <= 1e-12 || dist2(r_uv, p_uv) <= 1e-12 {
                    continue;
                }
                // Check if `r` is reflex in `poly` (`orient2d(prev, curr, next) <= 0`)
                let prev_uv = poly[(r + n - 1) % n].uv;
                let next_uv = poly[(r + 1) % n].uv;
                if orient2d_exact(prev_uv, r_uv, next_uv) > 1e-12 {
                    continue;
                }
                if point_in_or_on_ccw_tri(t0, t1, t2, r_uv) {
                    let dx = (r_uv[0] - m[0]).max(0.0);
                    let dy = (r_uv[1] - m[1]).abs();
                    let ang = dy.atan2(dx);
                    let d = dist2(m, r_uv);
                    if ang < best_angle - 1e-12
                        || ((ang - best_angle).abs() <= 1e-12 && d < best_dist)
                    {
                        best_angle = ang;
                        best_dist = d;
                        bridge_idx = r;
                    }
                }
            }
        }
    }

    // Splice `poly[0..=bridge_idx] + hole[m_idx..] + hole[..=m_idx] + poly[bridge_idx..]`
    let mut merged = Vec::with_capacity(poly.len() + hole.len() + 2);
    merged.extend_from_slice(&poly[..=bridge_idx]);
    for k in 0..hole.len() {
        merged.push(hole[(m_idx + k) % hole.len()]);
    }
    merged.push(hole[m_idx]);
    merged.push(poly[bridge_idx]);
    merged.extend_from_slice(&poly[(bridge_idx + 1)..]);
    *poly = merged;
    Ok(())
}

/// Ear-clips a simple CCW polygon (which may contain zero-width hole-bridge edges) using exact `orient2d_exact`.
fn ear_clip_simple_polygon(poly: &[UvVertex]) -> Result<Vec<[usize; 3]>, SolidError> {
    let n = poly.len();
    if n < 3 {
        return Err(SolidError::InvalidGeometry(
            "polygon has fewer than 3 UV vertices".to_string(),
        ));
    }
    if n == 3 {
        return Ok(vec![[0, 1, 2]]);
    }

    let mut active: Vec<usize> = (0..n).collect();
    let mut tris: Vec<[usize; 3]> = Vec::with_capacity(n - 2);
    let mut guard = n * n * 4 + 32;

    while active.len() > 3 && guard > 0 {
        guard -= 1;
        let m = active.len();

        // First collapse any immediate duplicate or folded-back spike `(a, b, a)`
        let mut collapsed = false;
        for idx in 0..m {
            let prev = active[(idx + m - 1) % m];
            let curr = active[idx];
            let next = active[(idx + 1) % m];
            if dist2(poly[prev].uv, poly[curr].uv) <= 1e-13
                || dist2(poly[curr].uv, poly[next].uv) <= 1e-13
                || dist2(poly[prev].uv, poly[next].uv) <= 1e-13
            {
                active.remove(idx);
                collapsed = true;
                break;
            }
        }
        if collapsed {
            continue;
        }

        // Search for the highest-quality strictly valid ear
        let mut best_ear: Option<(usize, f64)> = None;
        for idx in 0..m {
            let prev = active[(idx + m - 1) % m];
            let curr = active[idx];
            let next = active[(idx + 1) % m];
            let a = poly[prev].uv;
            let b = poly[curr].uv;
            let c = poly[next].uv;

            let area2 = orient2d_exact(a, b, c);
            if area2 <= 1e-15 {
                continue;
            }

            let mut empty = true;
            for &other in &active {
                if other == prev || other == curr || other == next {
                    continue;
                }
                let p = poly[other].uv;
                // Vertices sharing the exact 2D coordinate of an ear corner (hole-bridge twin vertices)
                // are allowed at the corner itself; any distinct point inside or on an edge blocks the ear.
                if dist2(p, a) <= 1e-13 || dist2(p, b) <= 1e-13 || dist2(p, c) <= 1e-13 {
                    continue;
                }
                if point_in_or_on_ccw_tri(a, b, c, p) {
                    empty = false;
                    break;
                }
            }

            if empty {
                // Triangle compactness score: 2*area / (|ab|^2 + |bc|^2 + |ca|^2)
                let perim2 = dist2(a, b).powi(2) + dist2(b, c).powi(2) + dist2(c, a).powi(2);
                let quality = if perim2 > 1e-24 { area2 / perim2 } else { 0.0 };
                if best_ear.map_or(true, |(_, q)| quality > q) {
                    best_ear = Some((idx, quality));
                }
            }
        }

        if let Some((ear_pos, _)) = best_ear {
            let prev = active[(ear_pos + m - 1) % m];
            let curr = active[ear_pos];
            let next = active[(ear_pos + 1) % m];
            tris.push([prev, curr, next]);
            active.remove(ear_pos);
            continue;
        }

        // Relaxed fallback for nearly-collinear CAD tolerances: clip smallest positive/near-zero convex corner,
        // or if all remaining corners exhibit slight projection jitter, collapse any acute hairpin spike or
        // pick the least-concave valid corner without emitting inverted triangles.
        let mut fallback_pos: Option<(usize, f64)> = None;
        for idx in 0..m {
            let prev = active[(idx + m - 1) % m];
            let curr = active[idx];
            let next = active[(idx + 1) % m];
            let area2 = orient2d_exact(poly[prev].uv, poly[curr].uv, poly[next].uv);
            if area2 >= -1e-10 && fallback_pos.map_or(true, |(_, best_a)| area2 > best_a) {
                fallback_pos = Some((idx, area2));
            }
        }
        if let Some((ear_pos, area2)) = fallback_pos {
            let prev = active[(ear_pos + m - 1) % m];
            let curr = active[ear_pos];
            let next = active[(ear_pos + 1) % m];
            if area2 > 1e-16 {
                tris.push([prev, curr, next]);
            }
            active.remove(ear_pos);
        } else {
            // Try collapsing a folded-back hairline spike (`dot(ab, bc) < -0.9995 * |ab| * |bc|`)
            let mut spike_pos: Option<(usize, f64)> = None;
            for idx in 0..m {
                let prev = active[(idx + m - 1) % m];
                let curr = active[idx];
                let next = active[(idx + 1) % m];
                let ab = sub2(poly[curr].uv, poly[prev].uv);
                let bc = sub2(poly[next].uv, poly[curr].uv);
                let lab = (ab[0] * ab[0] + ab[1] * ab[1]).sqrt();
                let lbc = (bc[0] * bc[0] + bc[1] * bc[1]).sqrt();
                if lab > 1e-14 && lbc > 1e-14 {
                    let cos_turn = (ab[0] * bc[0] + ab[1] * bc[1]) / (lab * lbc);
                    if cos_turn < -0.9995 && spike_pos.map_or(true, |(_, best_c)| cos_turn < best_c)
                    {
                        spike_pos = Some((idx, cos_turn));
                    }
                }
            }
            if let Some((sp_idx, _)) = spike_pos {
                active.remove(sp_idx);
            } else {
                // Find the maximum-area2 corner with strictly empty interior or smallest negative jitter
                // relative to the polygon's UV bounding diagonal squared.
                let mut u_min = f64::INFINITY;
                let mut u_max = f64::NEG_INFINITY;
                let mut v_min = f64::INFINITY;
                let mut v_max = f64::NEG_INFINITY;
                for &idx_v in &active {
                    let uv = poly[idx_v].uv;
                    u_min = u_min.min(uv[0]);
                    u_max = u_max.max(uv[0]);
                    v_min = v_min.min(uv[1]);
                    v_max = v_max.max(uv[1]);
                }
                let diag2 = ((u_max - u_min).powi(2) + (v_max - v_min).powi(2)).max(1e-12);
                let scale_tol = 1e-5 * diag2;
                let mut best_rel: Option<(usize, f64)> = None;
                for idx in 0..m {
                    let prev = active[(idx + m - 1) % m];
                    let curr = active[idx];
                    let next = active[(idx + 1) % m];
                    let area2 = orient2d_exact(poly[prev].uv, poly[curr].uv, poly[next].uv);
                    if area2 >= -scale_tol && best_rel.map_or(true, |(_, best_a)| area2 > best_a) {
                        best_rel = Some((idx, area2));
                    }
                }
                if let Some((ear_pos, area2)) = best_rel {
                    let prev = active[(ear_pos + m - 1) % m];
                    let curr = active[ear_pos];
                    let next = active[(ear_pos + 1) % m];
                    if area2 > 1e-16 {
                        tris.push([prev, curr, next]);
                    }
                    active.remove(ear_pos);
                } else {
                    return Err(SolidError::InvalidGeometry(
                        "self-intersecting or unrecoverable UV trimming loop".to_string(),
                    ));
                }
            }
        }
    }

    if active.len() == 3 {
        let [a, b, c] = [active[0], active[1], active[2]];
        if orient2d_exact(poly[a].uv, poly[b].uv, poly[c].uv) > 1e-16 {
            tris.push([a, b, c]);
        }
    }

    Ok(tris)
}

#[inline]
fn edge_key(a: usize, b: usize) -> (usize, usize) {
    if a < b {
        (a, b)
    } else {
        (b, a)
    }
}

/// Runs Lawson Constrained Delaunay edge flips (`incircle_exact`) on all non-constrained interior edges
/// using an `O(T)` half-edge adjacency map.
fn lawson_delaunay_flips(
    pts: &[UvVertex],
    tris: &mut [[usize; 3]],
    locked_edges: &HashSet<(usize, usize)>,
) {
    use std::collections::HashMap;
    let num_tris = tris.len();
    if num_tris < 2 {
        return;
    }
    let max_passes = 64usize;
    let mut half_edges: HashMap<(usize, usize), (usize, usize)> =
        HashMap::with_capacity(num_tris * 3);
    for _ in 0..max_passes {
        half_edges.clear();
        for (ti, tri) in tris.iter().enumerate() {
            for e in 0..3 {
                half_edges.insert((tri[e], tri[(e + 1) % 3]), (ti, e));
            }
        }
        let mut flipped_any = false;
        for i in 0..num_tris {
            for e_i in 0..3 {
                let a = tris[i][e_i];
                let b = tris[i][(e_i + 1) % 3];
                let c = tris[i][(e_i + 2) % 3];
                if locked_edges.contains(&edge_key(a, b)) {
                    continue;
                }
                let Some(&(j, e_j)) = half_edges.get(&(b, a)) else {
                    continue;
                };
                if j <= i {
                    continue;
                }
                // Verify adjacency wasn't invalidated by an earlier flip in this pass
                if tris[j][e_j] != b || tris[j][(e_j + 1) % 3] != a {
                    continue;
                }
                let d = tris[j][(e_j + 2) % 3];
                let pa = pts[a].uv;
                let pb = pts[b].uv;
                let pc = pts[c].uv;
                let pd = pts[d].uv;

                // Ensure quad (c, a, d, b) is strictly convex before flipping (a, b) -> (c, d)
                if orient2d_exact(pc, pa, pd) > 1e-14
                    && orient2d_exact(pd, pb, pc) > 1e-14
                    && incircle_exact(pa, pb, pc, pd) > 1e-14
                {
                    half_edges.remove(&(a, b));
                    half_edges.remove(&(b, c));
                    half_edges.remove(&(c, a));
                    half_edges.remove(&(b, a));
                    half_edges.remove(&(a, d));
                    half_edges.remove(&(d, b));
                    tris[i] = [c, a, d];
                    tris[j] = [d, b, c];
                    for e in 0..3 {
                        half_edges.insert((tris[i][e], tris[i][(e + 1) % 3]), (i, e));
                        half_edges.insert((tris[j][e], tris[j][(e + 1) % 3]), (j, e));
                    }
                    flipped_any = true;
                    break;
                }
            }
        }
        if !flipped_any {
            break;
        }
    }
}

/// Triangulates a 2D UV trimming region (`outer` + `holes` + optional interior `steiner_points`)
/// via exact-predicate hole bridging, ear clipping, Steiner insertion, and Constrained Delaunay edge flipping.
pub fn triangulate_uv_region(
    outer_raw: &[UvVertex],
    holes_raw: &[Vec<UvVertex>],
    steiner_points: &[UvVertex],
) -> Result<(Vec<UvVertex>, Vec<UvTriangle>), SolidError> {
    let mut outer = clean_uv_loop(outer_raw);
    if outer.len() < 3 {
        return Err(SolidError::InvalidGeometry(
            "outer UV trimming loop has fewer than 3 distinct points".to_string(),
        ));
    }
    let outer_uvs: Vec<[f64; 2]> = outer.iter().map(|v| v.uv).collect();
    let outer_area = polygon_signed_area_2d(&outer_uvs);
    if outer_area.abs() <= 1e-16 {
        return Err(SolidError::InvalidGeometry(
            "outer UV trimming loop has zero area".to_string(),
        ));
    }
    if outer_area < 0.0 {
        outer.reverse();
    }

    let mut holes: Vec<Vec<UvVertex>> = Vec::with_capacity(holes_raw.len());
    for h_raw in holes_raw {
        let mut h = clean_uv_loop(h_raw);
        if h.len() < 3 {
            continue;
        }
        let h_uvs: Vec<[f64; 2]> = h.iter().map(|v| v.uv).collect();
        let h_area = polygon_signed_area_2d(&h_uvs);
        if h_area.abs() <= 1e-16 {
            continue;
        }
        if h_area > 0.0 {
            h.reverse();
        }
        holes.push(h);
    }

    // Sort holes descending by their maximum U (`x`) coordinate for Eberly visibility bridging
    holes.sort_by(|a, b| {
        let max_a = a.iter().map(|v| v.uv[0]).fold(f64::NEG_INFINITY, f64::max);
        let max_b = b.iter().map(|v| v.uv[0]).fold(f64::NEG_INFINITY, f64::max);
        max_b
            .partial_cmp(&max_a)
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    // Record true boundary segment endpoints by 2D UV coordinate pairs so bridge diagonals are NOT locked
    let mut boundary_uv_pairs: Vec<([f64; 2], [f64; 2])> = Vec::new();
    for i in 0..outer.len() {
        boundary_uv_pairs.push((outer[i].uv, outer[(i + 1) % outer.len()].uv));
    }
    for h in &holes {
        for i in 0..h.len() {
            boundary_uv_pairs.push((h[i].uv, h[(i + 1) % h.len()].uv));
        }
    }

    let mut merged_poly = outer;
    for h in &holes {
        bridge_hole_into_polygon(&mut merged_poly, h)?;
    }

    let mut raw_tris = ear_clip_simple_polygon(&merged_poly)?;

    // Build locked boundary constraint set over `merged_poly` vertex indices
    let mut locked_edges: HashSet<(usize, usize)> = HashSet::new();
    for i in 0..merged_poly.len() {
        let j = (i + 1) % merged_poly.len();
        let a_uv = merged_poly[i].uv;
        let b_uv = merged_poly[j].uv;
        let is_true_boundary = boundary_uv_pairs.iter().any(|&(p, q)| {
            (dist2(a_uv, p) <= 1e-13 && dist2(b_uv, q) <= 1e-13)
                || (dist2(a_uv, q) <= 1e-13 && dist2(b_uv, p) <= 1e-13)
        });
        if is_true_boundary {
            locked_edges.insert(edge_key(i, j));
        }
    }

    lawson_delaunay_flips(&merged_poly, &mut raw_tris, &locked_edges);

    // Insert interior Steiner points:
    // - Strictly inside a triangle -> 1-to-3 split
    // - On a non-locked interior edge shared by two triangles -> 2-to-4 split
    // (critical for regular (u, v) grid Steiner points that align on previously created edges!)
    // Run Lawson edge flips ONCE after all Steiner points are inserted for O(T) performance!
    let mut inserted_any = false;
    let on_edge_tol = 1e-10;
    for &sp in steiner_points {
        let mut containing_tri: Option<usize> = None;
        let mut edge_hit: Option<(usize, usize)> = None;
        let mut too_close_to_vert = false;

        for (ti, tri) in raw_tris.iter().enumerate() {
            let pa = merged_poly[tri[0]].uv;
            let pb = merged_poly[tri[1]].uv;
            let pc = merged_poly[tri[2]].uv;
            if dist2(pa, sp.uv) <= 1e-10 || dist2(pb, sp.uv) <= 1e-10 || dist2(pc, sp.uv) <= 1e-10 {
                too_close_to_vert = true;
                break;
            }
            let o0 = orient2d_exact(pa, pb, sp.uv);
            let o1 = orient2d_exact(pb, pc, sp.uv);
            let o2 = orient2d_exact(pc, pa, sp.uv);
            if o0 > on_edge_tol && o1 > on_edge_tol && o2 > on_edge_tol {
                containing_tri = Some(ti);
                break;
            }
            if o0 >= -on_edge_tol && o1 >= -on_edge_tol && o2 >= -on_edge_tol {
                // On one of the 3 edges (never split locked boundary edges)
                let e_idx = if o0.abs() <= on_edge_tol {
                    Some(0)
                } else if o1.abs() <= on_edge_tol {
                    Some(1)
                } else if o2.abs() <= on_edge_tol {
                    Some(2)
                } else {
                    None
                };
                if let Some(e) = e_idx {
                    let va = tri[e];
                    let vb = tri[(e + 1) % 3];
                    if !locked_edges.contains(&edge_key(va, vb)) {
                        edge_hit = Some((ti, e));
                        break;
                    }
                }
            }
        }

        if too_close_to_vert {
            continue;
        }

        if let Some(ti) = containing_tri {
            let [a, b, c] = raw_tris[ti];
            let s_idx = merged_poly.len();
            merged_poly.push(sp);
            raw_tris[ti] = [a, b, s_idx];
            raw_tris.push([b, c, s_idx]);
            raw_tris.push([c, a, s_idx]);
            inserted_any = true;
        } else if let Some((ti, e)) = edge_hit {
            let a = raw_tris[ti][e];
            let b = raw_tris[ti][(e + 1) % 3];
            let c = raw_tris[ti][(e + 2) % 3];
            // Find opposing triangle sharing directed half-edge `b -> a`
            let opp = raw_tris.iter().enumerate().find_map(|(tj, tri)| {
                if tj == ti {
                    return None;
                }
                (0..3)
                    .find(|&ej| tri[ej] == b && tri[(ej + 1) % 3] == a)
                    .map(|ej| (tj, tri[(ej + 2) % 3]))
            });
            if let Some((tj, d)) = opp {
                let s_idx = merged_poly.len();
                merged_poly.push(sp);
                raw_tris[ti] = [a, s_idx, c];
                raw_tris.push([s_idx, b, c]);
                raw_tris[tj] = [b, s_idx, d];
                raw_tris.push([s_idx, a, d]);
                inserted_any = true;
            }
        }
    }
    if inserted_any {
        lawson_delaunay_flips(&merged_poly, &mut raw_tris, &locked_edges);
    }

    // Filter out collapsed 3D triangles (such as degenerate pole/apex edge twins)
    let mut out_tris = Vec::with_capacity(raw_tris.len());
    for [i0, i1, i2] in raw_tris {
        let v0 = merged_poly[i0].v3d;
        let v1 = merged_poly[i1].v3d;
        let v2 = merged_poly[i2].v3d;
        if v0 == v1 || v1 == v2 || v2 == v0 {
            continue;
        }
        let uv0 = merged_poly[i0].uv;
        let uv1 = merged_poly[i1].uv;
        let uv2 = merged_poly[i2].uv;
        let centroid_uv = [
            (uv0[0] + uv1[0] + uv2[0]) / 3.0,
            (uv0[1] + uv1[1] + uv2[1]) / 3.0,
        ];
        out_tris.push(UvTriangle {
            uv_indices: [i0, i1, i2],
            v3d: [v0, v1, v2],
            centroid_uv,
        });
    }

    Ok((merged_poly, out_tris))
}
