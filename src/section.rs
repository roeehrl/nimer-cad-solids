use crate::error::SolidError;
use crate::math::*;
use crate::tessellate::TessellatedMesh;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// A closed (or open, for partial shells) 2D/3D cross-section loop produced by `section_by_plane`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SectionLoop {
    /// 3D world-space loop vertices on the section plane.
    pub points_3d: Vec<[f64; 3]>,
    /// 2D section-plane coordinates `(u, v)` relative to `plane_origin`, `axis_u`, `axis_v`.
    pub points_2d: Vec<[f64; 2]>,
    /// `true` if the loop closes back to its start vertex.
    pub is_closed: bool,
    /// Signed 2D area in `(axis_u, axis_v)` coordinates (positive = CCW outer boundary, negative = CW inner hole).
    pub signed_area_2d: f64,
    /// `true` when `is_closed && signed_area_2d < 0.0` (an inner cutout/cavity in the section cut).
    pub is_hole: bool,
}

/// Result of slicing a 3D tessellated solid by a plane (`DESIGN.md` §§3, 6, 8).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SectionResult {
    pub plane_origin: [f64; 3],
    pub plane_normal: [f64; 3],
    pub axis_u: [f64; 3],
    pub axis_v: [f64; 3],
    /// Chained closed loops (outer boundaries + holes) and any open polylines (if slicing an open/partial shell).
    pub loops: Vec<SectionLoop>,
    /// Net filled architectural cut area (sum of signed areas of closed loops, clamped >= 0).
    pub cut_area: f64,
}

/// Slices `mesh` with the plane through `plane_origin` with outward normal `plane_normal`,
/// using exact `orient3d_exact` + Simulation-of-Simplicity (SoS) side classification and edge-keyed
/// intersection caching to chain watertight closed 2D/3D section loops.
pub fn section_by_plane(
    mesh: &TessellatedMesh,
    plane_origin: [f64; 3],
    plane_normal: [f64; 3],
) -> Result<SectionResult, SolidError> {
    let (axis_u, axis_v, unit_normal) = orthonormal_basis(plane_normal).ok_or_else(|| {
        SolidError::InvalidGeometry("section plane normal must be non-zero".to_string())
    })?;

    // Three non-collinear reference points on the plane such that `(p_b - p_a) × (p_c - p_a) == +unit_normal`.
    // In `robust::orient3d(a, b, c, d)`, note `orient3d` is positive when `d` lies BELOW plane `(a, b, c)`
    // (left-hand determinant), and negative when `d` lies on the `+unit_normal` side!
    // Let's verify directly via signed height `dot(p - origin, unit_normal)` for distance & `orient3d_exact` for exact zero/sign!
    let p_a = plane_origin;
    let p_b = add3(plane_origin, axis_u);
    let p_c = add3(plane_origin, axis_v);
    // Check sign of `orient3d_exact(p_a, p_b, p_c, plane_origin + unit_normal)` once so sign convention is 100% certain!
    let ref_sign = orient3d_exact(p_a, p_b, p_c, add3(plane_origin, unit_normal)).signum();

    let n_verts = mesh.vertices.len();
    let mut signed_dist = Vec::with_capacity(n_verts);
    // SoS boolean side: `true` if strictly above OR exactly on the plane (`exact_val >= 0`), `false` if strictly below (`< 0`).
    let mut is_pos_side = Vec::with_capacity(n_verts);

    for &v in &mesh.vertices {
        let d = dot3(sub3(v, plane_origin), unit_normal);
        let exact = orient3d_exact(p_a, p_b, p_c, v) * ref_sign;
        signed_dist.push(d);
        is_pos_side.push(exact >= 0.0);
    }

    let project_2d = |p3: [f64; 3]| -> [f64; 2] {
        let rel = sub3(p3, plane_origin);
        [dot3(rel, axis_u), dot3(rel, axis_v)]
    };

    // Edge-keyed intersection node pool so adjacent triangles sharing mesh edge `(u, v)` reuse the exact same section node!
    let mut section_pts_3d: Vec<[f64; 3]> = Vec::new();
    let mut edge_node_cache: HashMap<(u32, u32), usize> = HashMap::new();

    let mut get_edge_crossing = |va: u32, vb: u32, pool: &mut Vec<[f64; 3]>| -> (usize, [f64; 3]) {
        let key = if va < vb { (va, vb) } else { (vb, va) };
        if let Some(&node) = edge_node_cache.get(&key) {
            return (node, pool[node]);
        }
        let (i0, i1) = (key.0 as usize, key.1 as usize);
        let d0 = signed_dist[i0];
        let d1 = signed_dist[i1];
        let denom = d0 - d1;
        let t = if denom.abs() > 1e-18 {
            (d0 / denom).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let p0 = mesh.vertices[i0];
        let p1 = mesh.vertices[i1];
        let p = [
            p0[0] + t * (p1[0] - p0[0]),
            p0[1] + t * (p1[1] - p0[1]),
            p0[2] + t * (p1[2] - p0[2]),
        ];
        let node = pool.len();
        pool.push(p);
        edge_node_cache.insert(key, node);
        (node, p)
    };

    let mut segments: Vec<(usize, usize)> = Vec::new();

    for &[v0, v1, v2] in &mesh.triangles {
        let s0 = is_pos_side[v0 as usize];
        let s1 = is_pos_side[v1 as usize];
        let s2 = is_pos_side[v2 as usize];

        if (s0 && s1 && s2) || (!s0 && !s1 && !s2) {
            continue;
        }

        let edges = [(v0, v1, s0, s1), (v1, v2, s1, s2), (v2, v0, s2, s0)];
        let mut crossings = Vec::with_capacity(2);
        for &(ea, eb, sa, sb) in &edges {
            if sa != sb {
                crossings.push(get_edge_crossing(ea, eb, &mut section_pts_3d));
            }
        }
        if crossings.len() != 2 || crossings[0].0 == crossings[1].0 {
            continue;
        }

        let (n_a, pa) = crossings[0];
        let (n_b, pb) = crossings[1];
        if dist3(pa, pb) <= 1e-13 {
            continue;
        }

        let p0 = mesh.vertices[v0 as usize];
        let p1 = mesh.vertices[v1 as usize];
        let p2 = mesh.vertices[v2 as usize];
        let tri_out_n = cross3(sub3(p1, p0), sub3(p2, p0));
        let desired_dir = cross3(unit_normal, tri_out_n);
        let seg_vec = sub3(pb, pa);

        if dot3(seg_vec, desired_dir) >= 0.0 {
            segments.push((n_a, n_b));
        } else {
            segments.push((n_b, n_a));
        }
    }

    // Merge coincident 3D section nodes across disconnected faces (within 1e-9) so loops close even if a mesh wasn't pre-welded
    let n_nodes = section_pts_3d.len();
    let mut canonical: Vec<usize> = (0..n_nodes).collect();
    for i in 0..n_nodes {
        for j in 0..i {
            if dist3(section_pts_3d[i], section_pts_3d[j]) <= 1e-9 {
                canonical[i] = canonical[j];
                break;
            }
        }
    }

    let mut outgoing: HashMap<usize, Vec<usize>> = HashMap::new();
    let mut incoming_count: HashMap<usize, usize> = HashMap::new();
    let mut clean_segments: Vec<(usize, usize)> = Vec::with_capacity(segments.len());

    for (a, b) in segments {
        let ca = canonical[a];
        let cb = canonical[b];
        if ca == cb {
            continue;
        }
        let seg_idx = clean_segments.len();
        clean_segments.push((ca, cb));
        outgoing.entry(ca).or_default().push(seg_idx);
        *incoming_count.entry(cb).or_insert(0) += 1;
    }

    let mut used = vec![false; clean_segments.len()];
    let mut loops: Vec<SectionLoop> = Vec::new();

    // First trace any open chains starting at nodes with `in_degree == 0` (occurs only on open/partial shells)
    for start_seg in 0..clean_segments.len() {
        let start_node = clean_segments[start_seg].0;
        if incoming_count.get(&start_node).copied().unwrap_or(0) == 0 && !used[start_seg] {
            loops.push(trace_section_chain(
                start_seg,
                &clean_segments,
                &outgoing,
                &mut used,
                &section_pts_3d,
                &project_2d,
            ));
        }
    }

    // Next trace all remaining closed section loops
    for start_seg in 0..clean_segments.len() {
        if !used[start_seg] {
            loops.push(trace_section_chain(
                start_seg,
                &clean_segments,
                &outgoing,
                &mut used,
                &section_pts_3d,
                &project_2d,
            ));
        }
    }

    let net_area: f64 = loops
        .iter()
        .filter(|l| l.is_closed)
        .map(|l| l.signed_area_2d)
        .sum();

    Ok(SectionResult {
        plane_origin,
        plane_normal: unit_normal,
        axis_u,
        axis_v,
        loops,
        cut_area: net_area.abs(),
    })
}

fn trace_section_chain<F>(
    start_seg: usize,
    segments: &[(usize, usize)],
    outgoing: &HashMap<usize, Vec<usize>>,
    used: &mut [bool],
    pts_3d_pool: &[[f64; 3]],
    project_2d: &F,
) -> SectionLoop
where
    F: Fn([f64; 3]) -> [f64; 2],
{
    used[start_seg] = true;
    let start_node = segments[start_seg].0;
    let mut curr_node = segments[start_seg].1;
    let mut node_chain = vec![start_node, curr_node];
    let mut is_closed = false;

    loop {
        if curr_node == start_node {
            is_closed = true;
            break;
        }
        let next_seg_opt = outgoing
            .get(&curr_node)
            .and_then(|list| list.iter().copied().find(|&si| !used[si]));
        if let Some(ns) = next_seg_opt {
            used[ns] = true;
            curr_node = segments[ns].1;
            node_chain.push(curr_node);
        } else {
            break;
        }
    }

    if is_closed && node_chain.len() > 1 && node_chain.first() == node_chain.last() {
        node_chain.pop();
    }

    let points_3d: Vec<[f64; 3]> = node_chain.iter().map(|&ni| pts_3d_pool[ni]).collect();
    let points_2d: Vec<[f64; 2]> = points_3d.iter().map(|&p| project_2d(p)).collect();
    let signed_area_2d = if is_closed && points_2d.len() >= 3 {
        polygon_signed_area_2d(&points_2d)
    } else {
        0.0
    };
    let is_hole = is_closed && signed_area_2d < 0.0;

    SectionLoop {
        points_3d,
        points_2d,
        is_closed,
        signed_area_2d,
        is_hole,
    }
}
