use crate::cdt::{
    min_dist_to_loop_edges, point_inside_uv_polygon, triangulate_uv_region, UvVertex,
};
use crate::error::SolidError;
use crate::eval::{
    eval_curve, eval_pcurve_uv, eval_surface, project_point_to_curve_param,
    project_point_to_surface_uv, surface_domain, unwrap_periodic_angle,
};
use crate::math::*;
use crate::model::*;
use crate::report::{FaceFallbackReport, SolidReport};
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};
use std::f64::consts::{PI, TAU};

/// Accuracy and subdivision controls for B-rep curve and surface tessellation.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct TessellationOptions {
    /// Maximum 3D chordal deviation from true analytic/NURBS curve or surface (in model units).
    pub chord_tol: f64,
    /// Maximum angular turn (in radians) between consecutive curve tangents or surface normals.
    pub angle_tol_rad: f64,
    /// Upper bound on subdivisions along one parameter axis.
    pub max_subdivisions: usize,
}

impl Default for TessellationOptions {
    fn default() -> Self {
        Self {
            chord_tol: 0.005,
            angle_tol_rad: 0.15, // ~8.6 degrees
            max_subdivisions: 64,
        }
    }
}

/// Flat typed display buffers for coarse WASM/GPU transfer.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RenderBatch3D {
    pub positions_f32: Vec<f32>,
    pub normals_f32: Vec<f32>,
    pub uvs_f32: Vec<f32>,
    pub indices_u32: Vec<u32>,
    pub edge_indices_u32: Vec<u32>,
}

/// Watertight tessellation output for a single ACIS `Body`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TessellatedMesh {
    /// Shared watertight 3D vertex pool (each topological vertex and discretized shared edge point appears once).
    pub vertices: Vec<[f64; 3]>,
    /// Oriented 3D triangles indexing into `vertices` (CCW outward).
    pub triangles: Vec<[u32; 3]>,
    /// Exact analytic/NURBS outward normals for each triangle's 3 corners.
    pub triangle_normals: Vec<[[f64; 3]; 3]>,
    /// Parameter-space `(u, v)` coordinates for each triangle's 3 corners.
    pub triangle_uvs: Vec<[[f64; 2]; 3]>,
    /// Source `Face` record index for each triangle.
    pub face_record_ids: Vec<usize>,
    /// Sharp topological B-rep edge segments `[v_a, v_b]` indexing into `vertices`.
    pub brep_edge_segments: Vec<[u32; 2]>,
    /// Wireframe polylines (from wire bodies OR faces that fell back to stored wireframe/edge curves).
    pub wireframe_polylines: Vec<Vec<[f64; 3]>>,
    /// Honest diagnostic & closure report.
    pub report: SolidReport,
}

impl TessellatedMesh {
    /// Expands face-split crisp normals & UVs into flat `f32`/`u32` GPU display-list buffers.
    pub fn to_render_batch(&self) -> RenderBatch3D {
        let tri_count = self.triangles.len();
        let mut positions_f32 = Vec::with_capacity(tri_count * 9);
        let mut normals_f32 = Vec::with_capacity(tri_count * 9);
        let mut uvs_f32 = Vec::with_capacity(tri_count * 6);
        let mut indices_u32 = Vec::with_capacity(tri_count * 3);

        for (ti, tri) in self.triangles.iter().enumerate() {
            let norms = self
                .triangle_normals
                .get(ti)
                .copied()
                .unwrap_or([[0.0, 0.0, 1.0]; 3]);
            let uvs = self
                .triangle_uvs
                .get(ti)
                .copied()
                .unwrap_or([[0.0, 0.0]; 3]);
            for c in 0..3 {
                let p = self.vertices[tri[c] as usize];
                let n = norms[c];
                let uv = uvs[c];
                let idx = (positions_f32.len() / 3) as u32;
                positions_f32.push(p[0] as f32);
                positions_f32.push(p[1] as f32);
                positions_f32.push(p[2] as f32);
                normals_f32.push(n[0] as f32);
                normals_f32.push(n[1] as f32);
                normals_f32.push(n[2] as f32);
                uvs_f32.push(uv[0] as f32);
                uvs_f32.push(uv[1] as f32);
                indices_u32.push(idx);
            }
        }

        // Map topological B-rep edge segments into render buffer vertex indices (or emit paired positions)
        let mut first_render_idx_for_v3d: HashMap<u32, u32> = HashMap::new();
        for (ti, tri) in self.triangles.iter().enumerate() {
            for (c, &v_idx) in tri.iter().enumerate() {
                first_render_idx_for_v3d
                    .entry(v_idx)
                    .or_insert((ti * 3 + c) as u32);
            }
        }
        let mut edge_indices_u32 = Vec::with_capacity(self.brep_edge_segments.len() * 2);
        for &[a, b] in &self.brep_edge_segments {
            if let (Some(&ra), Some(&rb)) = (
                first_render_idx_for_v3d.get(&a),
                first_render_idx_for_v3d.get(&b),
            ) {
                edge_indices_u32.push(ra);
                edge_indices_u32.push(rb);
            }
        }

        RenderBatch3D {
            positions_f32,
            normals_f32,
            uvs_f32,
            indices_u32,
            edge_indices_u32,
        }
    }
}

#[derive(Debug, Clone)]
struct DiscretizedEdge {
    /// Shared 3D vertex indices from `start_vertex` to `end_vertex` along the topological edge direction.
    v3d_indices: Vec<u32>,
    /// Curve parameter at each sample point.
    curve_params: Vec<f64>,
}

/// Tessellates every `Body` in `doc` using shared-edge crack-free discretization and exact predicates.
pub fn tessellate_document(
    doc: &AcisDocument,
    opts: &TessellationOptions,
) -> Result<Vec<TessellatedMesh>, SolidError> {
    let body_ids = doc.body_ids();
    let mut results = Vec::with_capacity(body_ids.len());
    for bid in body_ids {
        results.push(tessellate_body(doc, bid, opts)?);
    }
    Ok(results)
}

/// Tessellates a single `Body` record (`body_id`) in `doc`.
pub fn tessellate_body(
    doc: &AcisDocument,
    body_id: usize,
    opts: &TessellationOptions,
) -> Result<TessellatedMesh, SolidError> {
    let body_rec = doc.get(Some(body_id)).ok_or(SolidError::InvalidReference {
        index: body_id as i64,
        expected: "body",
    })?;
    let EntityKind::Body(ref body) = body_rec.kind else {
        return Err(SolidError::InvalidReference {
            index: body_id as i64,
            expected: "body",
        });
    };

    let body_xf = match doc.get(body.transform).map(|r| &r.kind) {
        Some(EntityKind::Transform(t)) => t.affine,
        _ => AffineTransform3::identity(),
    };

    // Collect all faces and wires belonging to this body
    let mut face_ids: Vec<usize> = Vec::new();
    let mut seen_faces: HashSet<usize> = HashSet::new();
    let mut wire_ids: Vec<usize> = Vec::new();

    collect_chain_ids(
        doc,
        body.wire,
        |k| match k {
            EntityKind::Wire(w) => w.next_wire,
            _ => None,
        },
        &mut wire_ids,
    );

    let mut lump_ids = Vec::new();
    collect_chain_ids(
        doc,
        body.lump,
        |k| match k {
            EntityKind::Lump(l) => l.next_lump,
            _ => None,
        },
        &mut lump_ids,
    );

    for lid in lump_ids {
        if let Some(EntityKind::Lump(lump)) = doc.get(Some(lid)).map(|r| &r.kind) {
            let mut shell_ids = Vec::new();
            collect_chain_ids(
                doc,
                lump.shell,
                |k| match k {
                    EntityKind::Shell(s) => s.next_shell,
                    _ => None,
                },
                &mut shell_ids,
            );

            for sid in shell_ids {
                if let Some(EntityKind::Shell(shell)) = doc.get(Some(sid)).map(|r| &r.kind) {
                    collect_faces_from_list(doc, shell.face, &mut face_ids, &mut seen_faces);
                    collect_faces_from_subshells(
                        doc,
                        shell.subshell,
                        &mut face_ids,
                        &mut seen_faces,
                        &mut HashSet::new(),
                    );
                    collect_chain_ids(
                        doc,
                        shell.wire,
                        |k| match k {
                            EntityKind::Wire(w) => w.next_wire,
                            _ => None,
                        },
                        &mut wire_ids,
                    );
                }
            }
        }
    }

    // Local (untransformed) shared 3D vertex pool -> transformed at the end so all analytic evaluations run in local space!
    let mut local_vertices: Vec<[f64; 3]> = Vec::new();
    let mut vertex_map: HashMap<usize, u32> = HashMap::new();
    let mut edge_cache: HashMap<usize, DiscretizedEdge> = HashMap::new();
    let mut brep_edge_segments: Vec<[u32; 2]> = Vec::new();

    // Pre-discretize all topological edges referenced by faces or wires ONCE for guaranteed shared-edge watertightness!
    let mut all_coedge_chains: Vec<usize> = Vec::new();
    for &fid in &face_ids {
        if let Some(EntityKind::Face(f)) = doc.get(Some(fid)).map(|r| &r.kind) {
            let mut lids = Vec::new();
            collect_chain_ids(
                doc,
                f.loop_ref,
                |k| match k {
                    EntityKind::Loop(lp) => lp.next_loop,
                    _ => None,
                },
                &mut lids,
            );
            for lp_id in lids {
                if let Some(EntityKind::Loop(lp)) = doc.get(Some(lp_id)).map(|r| &r.kind) {
                    if let Some(c0) = lp.coedge {
                        all_coedge_chains.push(c0);
                    }
                }
            }
        }
    }
    for &wid in &wire_ids {
        if let Some(EntityKind::Wire(w)) = doc.get(Some(wid)).map(|r| &r.kind) {
            if let Some(c0) = w.coedge {
                all_coedge_chains.push(c0);
            }
        }
    }

    let mut edge_errors: HashMap<usize, String> = HashMap::new();
    for c_start in all_coedge_chains {
        let coedges = collect_coedge_ring(doc, c_start);
        for cid in coedges {
            if let Some(EntityKind::Coedge(ce)) = doc.get(Some(cid)).map(|r| &r.kind) {
                if let Some(eid) = ce.edge {
                    if let std::collections::hash_map::Entry::Vacant(e) = edge_cache.entry(eid) {
                        match discretize_topological_edge(
                            doc,
                            eid,
                            opts,
                            &mut local_vertices,
                            &mut vertex_map,
                        ) {
                            Ok(disc) => {
                                for w in disc.v3d_indices.windows(2) {
                                    if w[0] != w[1] {
                                        brep_edge_segments.push([w[0], w[1]]);
                                    }
                                }
                                e.insert(disc);
                            }
                            Err(err) => {
                                edge_errors.entry(eid).or_insert_with(|| err.to_string());
                            }
                        }
                    }
                }
            }
        }
    }

    let mut triangles: Vec<[u32; 3]> = Vec::new();
    let mut triangle_normals: Vec<[[f64; 3]; 3]> = Vec::new();
    let mut triangle_uvs: Vec<[[f64; 2]; 3]> = Vec::new();
    let mut face_record_ids: Vec<usize> = Vec::new();
    let mut wireframe_polylines: Vec<Vec<[f64; 3]>> = Vec::new();
    let mut wireframe_fallbacks: Vec<FaceFallbackReport> = Vec::new();

    // Emit pure wire bodies / shell wires into `wireframe_polylines`
    for &wid in &wire_ids {
        if let Some(EntityKind::Wire(w)) = doc.get(Some(wid)).map(|r| &r.kind) {
            if let Some(c0) = w.coedge {
                let poly = extract_coedge_chain_polyline(doc, c0, &edge_cache, &local_vertices);
                if poly.len() >= 2 {
                    wireframe_polylines.push(poly);
                }
            }
        }
    }

    let faces_expected = face_ids.len();
    let mut faces_drawn = 0usize;
    let mut faces_failed = 0usize;
    let mut any_double_sided = false;

    for &fid in &face_ids {
        let Some(EntityKind::Face(face)) = doc.get(Some(fid)).map(|r| &r.kind) else {
            faces_failed += 1;
            continue;
        };
        if face.sidedness == Sidedness::Double {
            any_double_sided = true;
        }

        match tessellate_single_face(doc, fid, face, opts, &edge_cache, &mut local_vertices) {
            Ok(ft) if !ft.triangles.is_empty() => {
                faces_drawn += 1;
                for (ti, tri) in ft.triangles.into_iter().enumerate() {
                    triangles.push(tri);
                    triangle_normals.push(ft.normals[ti]);
                    triangle_uvs.push(ft.uvs[ti]);
                    face_record_ids.push(fid);
                }
            }
            Ok(_) => {
                // Honest stored-wireframe & edge-loop fallback.
                faces_failed += 1;
                let reason = tessellate_single_face_err_reason(doc, face, &edge_errors)
                    .unwrap_or_else(|| "face triangulation produced 0 triangles".to_string());
                let fallback_polys =
                    collect_face_fallback_polylines(doc, face, &edge_cache, &local_vertices);
                let polyline_count = fallback_polys.len();
                wireframe_polylines.extend(fallback_polys);
                wireframe_fallbacks.push(FaceFallbackReport {
                    face_record_id: fid,
                    reason: reason.clone(),
                    polyline_count,
                    message_he: format!(
                        "משטח #{fid} לא רושת בשלמותו ({reason}) — מוצגת שלדת הקווים השמורה ({polyline_count} קווים)"
                    ),
                    message_en: format!(
                        "Face #{fid} could not be triangulated ({reason}) — showing stored wireframe fallback ({polyline_count} polylines)"
                    ),
                });
            }
            Err(err) => {
                // Honest stored-wireframe & edge-loop fallback.
                faces_failed += 1;
                let reason = tessellate_single_face_err_reason(doc, face, &edge_errors)
                    .unwrap_or_else(|| err.to_string());
                let fallback_polys =
                    collect_face_fallback_polylines(doc, face, &edge_cache, &local_vertices);
                let polyline_count = fallback_polys.len();
                wireframe_polylines.extend(fallback_polys);
                wireframe_fallbacks.push(FaceFallbackReport {
                    face_record_id: fid,
                    reason: reason.clone(),
                    polyline_count,
                    message_he: format!(
                        "משטח #{fid} לא רושת בשלמותו ({reason}) — מוצגת שלדת הקווים השמורה ({polyline_count} קווים)"
                    ),
                    message_en: format!(
                        "Face #{fid} could not be triangulated ({reason}) — showing stored wireframe fallback ({polyline_count} polylines)"
                    ),
                });
            }
        }
    }

    // Apply body affine transform to all 3D vertices, normals, and wireframe polylines!
    let vertices: Vec<[f64; 3]> = local_vertices
        .iter()
        .map(|&p| body_xf.apply_point(p))
        .collect();

    if body_xf.reflect {
        // Reflection reverses right-hand winding: swap corners 1 & 2 and reflect normals
        for ti in 0..triangles.len() {
            triangles[ti].swap(1, 2);
            triangle_normals[ti].swap(1, 2);
            triangle_uvs[ti].swap(1, 2);
            for n in &mut triangle_normals[ti] {
                *n = body_xf.apply_normal(*n);
            }
        }
    } else if body_xf.rotate || (body_xf.scale - 1.0).abs() > 1e-12 {
        for norms in &mut triangle_normals {
            for n in norms {
                *n = body_xf.apply_normal(*n);
            }
        }
    }

    for poly in &mut wireframe_polylines {
        for p in poly {
            *p = body_xf.apply_point(*p);
        }
    }

    // Compute AABB, surface area, topological watertight closure, and signed divergence volume
    let mut aabb = Aabb3::empty();
    for &tri in &triangles {
        for &vi in &tri {
            aabb.include_point(vertices[vi as usize]);
        }
    }
    for poly in &wireframe_polylines {
        for &p in poly {
            aabb.include_point(p);
        }
    }

    let mut surface_area = 0.0;
    let mut signed_vol6 = 0.0;
    for &tri in &triangles {
        let p0 = vertices[tri[0] as usize];
        let p1 = vertices[tri[1] as usize];
        let p2 = vertices[tri[2] as usize];
        let cr = cross3(sub3(p1, p0), sub3(p2, p0));
        surface_area += 0.5 * len3(cr);
        signed_vol6 += dot3(p0, cross3(p1, p2));
    }

    let partial = faces_failed > 0 || faces_drawn < faces_expected;
    let mesh_manifold_closed = !partial
        && faces_expected > 0
        && !any_double_sided
        && is_triangle_mesh_watertight(&triangles);
    let volume = mesh_manifold_closed.then(|| (signed_vol6 / 6.0).abs());
    let unknown_records = doc.unknown_record_count();

    let (message_he, message_en) = if partial {
        (
            format!(
                "גוף תלת־ממדי חלקי: רושתו {faces_drawn} מתוך {faces_expected} משטחים; {faces_failed} משטחים מוצגים כשלדת קווים"
            ),
            format!(
                "Partial 3D solid: {faces_drawn} of {faces_expected} faces tessellated; {faces_failed} faces shown as wireframe"
            ),
        )
    } else if mesh_manifold_closed {
        (
            format!("גוף תלת־ממדי סגור ותקין ({faces_drawn} משטחים)"),
            format!("Closed watertight 3D solid ({faces_drawn} faces)"),
        )
    } else if faces_expected == 0 && !wireframe_polylines.is_empty() {
        (
            format!("גוף קווי ({} מסלולים)", wireframe_polylines.len()),
            format!("Wireframe body ({} polylines)", wireframe_polylines.len()),
        )
    } else {
        (
            format!("משטח פתוח ({faces_drawn} משטחים)"),
            format!("Open surface shell ({faces_drawn} faces)"),
        )
    };

    let report = SolidReport {
        body_record_id: body_id,
        faces_expected,
        faces_drawn,
        faces_failed,
        partial,
        is_closed: mesh_manifold_closed,
        volume,
        surface_area,
        aabb: aabb.zero_if_empty(),
        unknown_records,
        wireframe_fallbacks,
        message_he,
        message_en,
    };

    Ok(TessellatedMesh {
        vertices,
        triangles,
        triangle_normals,
        triangle_uvs,
        face_record_ids,
        brep_edge_segments,
        wireframe_polylines,
        report,
    })
}

/// Checks whether `triangles` forms a closed 2-manifold without boundary cracks:
/// every directed half-edge `(a, b)` must be balanced by an equal count of opposite half-edges `(b, a)`.
pub fn is_triangle_mesh_watertight(triangles: &[[u32; 3]]) -> bool {
    if triangles.is_empty() {
        return false;
    }
    let mut half_edge_balance: HashMap<(u32, u32), i32> =
        HashMap::with_capacity(triangles.len() * 2);
    for &[a, b, c] in triangles {
        if a == b || b == c || c == a {
            return false;
        }
        for (u, v) in [(a, b), (b, c), (c, a)] {
            if u < v {
                *half_edge_balance.entry((u, v)).or_insert(0) += 1;
            } else {
                *half_edge_balance.entry((v, u)).or_insert(0) -= 1;
            }
        }
    }
    !half_edge_balance.is_empty() && half_edge_balance.values().all(|&bal| bal == 0)
}

struct FaceTessOutput {
    triangles: Vec<[u32; 3]>,
    normals: Vec<[[f64; 3]; 3]>,
    uvs: Vec<[[f64; 2]; 3]>,
}

fn collect_face_fallback_polylines(
    doc: &AcisDocument,
    face: &FaceData,
    edge_cache: &HashMap<usize, DiscretizedEdge>,
    local_vertices: &[[f64; 3]],
) -> Vec<Vec<[f64; 3]>> {
    let mut fallback_polys: Vec<Vec<[f64; 3]>> = face.stored_wireframe.clone();
    if fallback_polys.is_empty() {
        let mut lids = Vec::new();
        collect_chain_ids(
            doc,
            face.loop_ref,
            |k| match k {
                EntityKind::Loop(lp) => lp.next_loop,
                _ => None,
            },
            &mut lids,
        );
        for lp_id in lids {
            if let Some(EntityKind::Loop(lp)) = doc.get(Some(lp_id)).map(|r| &r.kind) {
                if let Some(c0) = lp.coedge {
                    let poly = extract_coedge_chain_polyline(doc, c0, edge_cache, local_vertices);
                    if poly.len() >= 2 {
                        fallback_polys.push(poly);
                    }
                }
            }
        }
    }
    fallback_polys
}

fn tessellate_single_face_err_reason(
    doc: &AcisDocument,
    face: &FaceData,
    edge_errors: &HashMap<usize, String>,
) -> Option<String> {
    let Some(surf_rec) = doc.get(face.surface) else {
        return Some("missing surface reference".to_string());
    };
    if let EntityKind::Unknown(u) = &surf_rec.kind {
        return Some(format!("unsupported surface type '{}'", u.type_name));
    }
    if !edge_errors.is_empty() {
        let mut lids = Vec::new();
        collect_chain_ids(
            doc,
            face.loop_ref,
            |k| match k {
                EntityKind::Loop(lp) => lp.next_loop,
                _ => None,
            },
            &mut lids,
        );
        for lp_id in lids {
            if let Some(EntityKind::Loop(lp)) = doc.get(Some(lp_id)).map(|r| &r.kind) {
                if let Some(c0) = lp.coedge {
                    for cid in collect_coedge_ring(doc, c0) {
                        if let Some(EntityKind::Coedge(ce)) = doc.get(Some(cid)).map(|r| &r.kind) {
                            if let Some(eid) = ce.edge {
                                if let Some(msg) = edge_errors.get(&eid) {
                                    return Some(format!(
                                        "edge #{eid} curve tessellation failed: {msg}"
                                    ));
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    None
}

fn get_or_alloc_vertex(
    doc: &AcisDocument,
    vert_ref: RecordRef,
    local_vertices: &mut Vec<[f64; 3]>,
    vertex_map: &mut HashMap<usize, u32>,
) -> Result<(u32, [f64; 3]), SolidError> {
    let vid = vert_ref.ok_or(SolidError::InvalidReference {
        index: -1,
        expected: "vertex",
    })?;
    if let Some(&idx) = vertex_map.get(&vid) {
        return Ok((idx, local_vertices[idx as usize]));
    }
    let vrec = doc.get(Some(vid)).ok_or(SolidError::InvalidReference {
        index: vid as i64,
        expected: "vertex",
    })?;
    let EntityKind::Vertex(ref vdata) = vrec.kind else {
        return Err(SolidError::InvalidReference {
            index: vid as i64,
            expected: "vertex",
        });
    };
    let prec = doc.get(vdata.point).ok_or(SolidError::InvalidReference {
        index: vdata.point.map(|x| x as i64).unwrap_or(-1),
        expected: "point",
    })?;
    let EntityKind::Point(ref pdata) = prec.kind else {
        return Err(SolidError::InvalidReference {
            index: prec.id as i64,
            expected: "point",
        });
    };
    let idx = local_vertices.len() as u32;
    local_vertices.push(pdata.coords);
    vertex_map.insert(vid, idx);
    Ok((idx, pdata.coords))
}

fn discretize_topological_edge(
    doc: &AcisDocument,
    edge_id: usize,
    opts: &TessellationOptions,
    local_vertices: &mut Vec<[f64; 3]>,
    vertex_map: &mut HashMap<usize, u32>,
) -> Result<DiscretizedEdge, SolidError> {
    let erec = doc.get(Some(edge_id)).ok_or(SolidError::InvalidReference {
        index: edge_id as i64,
        expected: "edge",
    })?;
    let EntityKind::Edge(ref edge) = erec.kind else {
        return Err(SolidError::InvalidReference {
            index: edge_id as i64,
            expected: "edge",
        });
    };
    let (v_start_idx, p_start) =
        get_or_alloc_vertex(doc, edge.start_vertex, local_vertices, vertex_map)?;
    let (v_end_idx, p_end) = get_or_alloc_vertex(doc, edge.end_vertex, local_vertices, vertex_map)?;

    let Some(curve_rec) = doc.get(edge.curve) else {
        // Straight fallback between start & end vertices if curve is null
        return Ok(DiscretizedEdge {
            v3d_indices: vec![v_start_idx, v_end_idx],
            curve_params: vec![0.0, 1.0],
        });
    };
    let curve = &curve_rec.kind;

    // Straight edges need zero interior subdivisions!
    if matches!(curve, EntityKind::StraightCurve(_)) && v_start_idx != v_end_idx {
        let t0 = edge
            .start_param
            .or_else(|| project_point_to_curve_param(curve, p_start, None).ok())
            .unwrap_or(0.0);
        let t1 = edge
            .end_param
            .or_else(|| project_point_to_curve_param(curve, p_end, Some(t0)).ok())
            .unwrap_or(1.0);
        return Ok(DiscretizedEdge {
            v3d_indices: vec![v_start_idx, v_end_idx],
            curve_params: vec![t0, t1],
        });
    }

    let closed_single_vert = edge.start_vertex == edge.end_vertex;

    // Determine curve parameter interval `[t_start, t_end]` matching `(p_start -> p_end)` and `edge.sense`.
    let (t_start, t_end) =
        resolve_edge_curve_interval(edge, curve, p_start, p_end, closed_single_vert)?;

    // Determine initial seed subdivisions
    let initial_segs = if closed_single_vert {
        ((TAU / opts.angle_tol_rad.max(0.02)).ceil() as usize)
            .clamp(16, opts.max_subdivisions.max(16))
    } else if matches!(curve, EntityKind::EllipseCurve(_)) {
        let span = (t_end - t_start).abs();
        ((span / opts.angle_tol_rad.max(0.02)).ceil() as usize)
            .clamp(4, opts.max_subdivisions.max(8))
    } else {
        8usize.min(opts.max_subdivisions.max(4))
    };

    let mut params: Vec<f64> = (0..=initial_segs)
        .map(|i| t_start + (i as f64) / (initial_segs as f64) * (t_end - t_start))
        .collect();

    // Adaptive chordal & angular refinement up to `opts.max_subdivisions * 2`
    let max_pts = (opts.max_subdivisions * 2).max(24);
    let mut refined = true;
    let mut pass = 0;
    while refined && params.len() < max_pts && pass < 5 {
        refined = false;
        pass += 1;
        let mut next_params = Vec::with_capacity(params.len() * 2);
        for w in params.windows(2) {
            let ta = w[0];
            let tb = w[1];
            next_params.push(ta);
            if next_params.len() < max_pts {
                let tm = 0.5 * (ta + tb);
                if let (Ok(sa), Ok(sm), Ok(sb)) = (
                    eval_curve(curve, ta),
                    eval_curve(curve, tm),
                    eval_curve(curve, tb),
                ) {
                    let chord_mid = scale3(add3(sa.pos, sb.pos), 0.5);
                    let chord_err = dist3(sm.pos, chord_mid);
                    let ang_err = match (normalize3(sa.tangent), normalize3(sb.tangent)) {
                        (Some(na), Some(nb)) => dot3(na, nb).clamp(-1.0, 1.0).acos(),
                        _ => 0.0,
                    };
                    if chord_err > opts.chord_tol || ang_err > opts.angle_tol_rad {
                        next_params.push(tm);
                        refined = true;
                    }
                }
            }
        }
        next_params.push(*params.last().unwrap());
        params = next_params;
    }

    let mut v3d_indices = Vec::with_capacity(params.len());
    v3d_indices.push(v_start_idx);
    for &t in &params[1..(params.len() - 1)] {
        let s = eval_curve(curve, t)?;
        let idx = local_vertices.len() as u32;
        local_vertices.push(s.pos);
        v3d_indices.push(idx);
    }
    v3d_indices.push(v_end_idx);

    Ok(DiscretizedEdge {
        v3d_indices,
        curve_params: params,
    })
}

fn resolve_edge_curve_interval(
    edge: &EdgeData,
    curve: &EntityKind,
    p_start: [f64; 3],
    p_end: [f64; 3],
    closed_single_vert: bool,
) -> Result<(f64, f64), SolidError> {
    if let (Some(p0), Some(p1)) = (edge.start_param, edge.end_param) {
        if closed_single_vert {
            // In ACIS, reversed edge on closed ellipse often has negated params `[-2pi, 0]` or `[0, 2pi]`
            let span = (p1 - p0).abs();
            let eff_span = if span > 1e-9 { span } else { TAU };
            let cands = [
                (p0, p0 + eff_span),
                (p0, p0 - eff_span),
                (-p0, -p0 - eff_span),
                (-p0, -p0 + eff_span),
            ];
            let want_dir = if edge.sense == Sense::Forward {
                1.0
            } else {
                -1.0
            };
            for &(ta, tb) in &cands {
                if (tb - ta).signum() == want_dir {
                    if let Ok(sa) = eval_curve(curve, ta) {
                        if dist3(sa.pos, p_start) <= 1e-3 {
                            return Ok((ta, tb));
                        }
                    }
                }
            }
            let t0 = project_point_to_curve_param(curve, p_start, None).unwrap_or(0.0);
            return Ok(if edge.sense == Sense::Forward {
                (t0, t0 + eff_span)
            } else {
                (t0, t0 - eff_span)
            });
        }

        // Open edge with inline parameters: first check `(p0, p1)` honoring `edge.sense`
        // (essential for 180° semicircles where `(p0, p1)` and `(-p0, -p1)` share antipodal endpoints!).
        let want_dir = if edge.sense == Sense::Forward {
            1.0
        } else {
            -1.0
        };
        let end_tol = 1e-3 * (1.0 + dist3(p_start, p_end)).max(1.0);
        if (p1 - p0).signum() == want_dir || (p1 - p0).abs() <= 1e-12 {
            if let (Ok(sa), Ok(sb)) = (eval_curve(curve, p0), eval_curve(curve, p1)) {
                if dist3(sa.pos, p_start) + dist3(sb.pos, p_end) <= end_tol {
                    return Ok((p0, p1));
                }
            }
        }
        // Fallback: pick sign convention (`(p0, p1)` vs `(-p0, -p1)` vs `(p1, p0)` vs `(-p1, -p0)`)
        // whose evaluated endpoints match `(p_start, p_end)` closest (preferring matching `edge.sense` on ties).
        let candidates = [(p0, p1), (p1, p0), (-p0, -p1), (-p1, -p0)];
        let mut best = (p0, p1);
        let mut best_err = f64::INFINITY;
        let mut best_dir_ok = false;
        for &(ta, tb) in &candidates {
            if let (Ok(sa), Ok(sb)) = (eval_curve(curve, ta), eval_curve(curve, tb)) {
                let err = dist3(sa.pos, p_start) + dist3(sb.pos, p_end);
                let dir_ok = (tb - ta).signum() == want_dir;
                let better = err + 1e-9 < best_err
                    || ((err - best_err).abs() <= 1e-9 && dir_ok && !best_dir_ok);
                if better {
                    best_err = err;
                    best = (ta, tb);
                    best_dir_ok = dir_ok;
                }
            }
        }
        return Ok(best);
    }

    // ACIS v400 (no inline edge params): project endpoints onto curve
    let t0 = project_point_to_curve_param(curve, p_start, None)?;
    if closed_single_vert {
        if let EntityKind::IntcurveCurve(ic) = curve {
            let n = ic.poles.len();
            let d0 = ic.knots[ic.degree];
            let d1 = ic.knots[n];
            return Ok(if edge.sense == Sense::Forward {
                (d0, d1)
            } else {
                (d1, d0)
            });
        }
        return Ok(if edge.sense == Sense::Forward {
            (t0, t0 + TAU)
        } else {
            (t0, t0 - TAU)
        });
    }

    let mut t1 = project_point_to_curve_param(curve, p_end, Some(t0))?;
    if matches!(curve, EntityKind::EllipseCurve(_)) {
        if edge.sense == Sense::Forward && t1 <= t0 + 1e-12 {
            t1 += TAU;
        } else if edge.sense == Sense::Reversed && t1 >= t0 - 1e-12 {
            t1 -= TAU;
        }
    }
    Ok((t0, t1))
}

#[derive(Debug, Clone)]
struct ProjectedLoop {
    /// Open or closed sequence of `(uv, v3d)`. Note: for a periodic circumferential loop (`|delta_v| ≈ 2π`),
    /// `vertices.first().v3d == vertices.last().v3d` while `vertices.last().uv[1] - vertices.first().uv[1] ≈ ±2π`!
    vertices: Vec<UvVertex>,
    delta_u: f64,
    delta_v: f64,
}

fn tessellate_single_face(
    doc: &AcisDocument,
    _face_id: usize,
    face: &FaceData,
    opts: &TessellationOptions,
    edge_cache: &HashMap<usize, DiscretizedEdge>,
    local_vertices: &mut Vec<[f64; 3]>,
) -> Result<FaceTessOutput, SolidError> {
    let surf_rec = doc.get(face.surface).ok_or(SolidError::InvalidReference {
        index: face.surface.map(|x| x as i64).unwrap_or(-1),
        expected: "surface",
    })?;
    let surf = &surf_rec.kind;
    let dom = surface_domain(surf)?;

    // Gather all loops on this face
    let mut loop_ids = Vec::new();
    collect_chain_ids(
        doc,
        face.loop_ref,
        |k| match k {
            EntityKind::Loop(lp) => lp.next_loop,
            _ => None,
        },
        &mut loop_ids,
    );

    // Case 1: Untrimmed closed/sheet surface (`loop_ids.is_empty()`)
    if loop_ids.is_empty() {
        return tessellate_untrimmed_surface(surf, face.sense, &dom, opts, local_vertices);
    }

    // Project every coedge loop into continuous unwrapped `(u, v)` coordinates
    let mut proj_loops: Vec<ProjectedLoop> = Vec::with_capacity(loop_ids.len());
    for lp_id in loop_ids {
        let Some(EntityKind::Loop(lp)) = doc.get(Some(lp_id)).map(|r| &r.kind) else {
            continue;
        };
        let Some(c0) = lp.coedge else {
            continue;
        };
        let pl = project_loop_to_uv(doc, c0, surf, edge_cache, local_vertices)?;
        if pl.vertices.len() >= 3 {
            proj_loops.push(pl);
        }
    }

    if proj_loops.is_empty() {
        return Err(SolidError::InvalidGeometry(
            "face has loops but none yielded >= 3 vertices".to_string(),
        ));
    }

    // Partition loops into circumferential periodic-winding loops:
    // - `v_periodic_loops`: `|delta_v| > PI` (cylinders, cones, spheres, major-ring torus bands)
    // - `u_periodic_loops`: `|delta_u| > PI` (minor-ring torus bands / pipe elbows)
    // vs ordinary closed planar-like UV loops (`|delta_u| <= PI && |delta_v| <= PI`).
    let mut v_periodic_loops: Vec<ProjectedLoop> = Vec::new();
    let mut u_periodic_loops: Vec<ProjectedLoop> = Vec::new();
    let mut standard_loops: Vec<Vec<UvVertex>> = Vec::new();

    for mut pl in proj_loops {
        let is_v_per = dom.v_period.is_some() && pl.delta_v.abs() > PI;
        let is_u_per = dom.u_period.is_some() && pl.delta_u.abs() > PI;
        if is_v_per {
            v_periodic_loops.push(pl);
        } else if is_u_per {
            u_periodic_loops.push(pl);
        } else {
            // Drop trailing wrap-around vertex if it duplicates the first UV vertex
            if pl.vertices.len() > 3
                && dist2(pl.vertices[0].uv, pl.vertices.last().unwrap().uv) <= 1e-9
            {
                pl.vertices.pop();
            }
            if pl.vertices.len() >= 3 {
                standard_loops.push(pl.vertices);
            }
        }
    }

    // Build `(outer_uv_loop, hole_uv_loops)` regions to triangulate!
    let regions: Vec<(Vec<UvVertex>, Vec<Vec<UvVertex>>)> = if !v_periodic_loops.is_empty() {
        build_periodic_v_band_regions(
            surf,
            face.sense,
            &v_periodic_loops,
            &standard_loops,
            opts,
            local_vertices,
        )?
    } else if !u_periodic_loops.is_empty() {
        build_periodic_u_band_regions(
            surf,
            &u_periodic_loops,
            &standard_loops,
            opts,
            local_vertices,
        )?
    } else {
        classify_outer_and_hole_uv_loops(standard_loops)?
    };

    let mut out_tris = Vec::new();
    let mut out_norms = Vec::new();
    let mut out_uvs = Vec::new();

    for (outer_loop, hole_loops) in regions {
        let steiner = if dom.is_planar {
            Vec::new()
        } else {
            generate_interior_steiner_points(surf, &outer_loop, &hole_loops, opts, local_vertices)
        };

        let (merged_pts, uv_tris) = triangulate_uv_region(&outer_loop, &hole_loops, &steiner)?;
        if uv_tris.is_empty() {
            continue;
        }

        // Determine uniform face-wide winding sign so `(P1 - P0) × (P2 - P0)` aligns with outward face normal!
        let flip_winding =
            should_flip_uv_triangles(surf, face.sense, &merged_pts, &uv_tris, local_vertices);

        for ut in uv_tris {
            let idxs = if flip_winding {
                [ut.uv_indices[0], ut.uv_indices[2], ut.uv_indices[1]]
            } else {
                ut.uv_indices
            };
            let v3d = [
                merged_pts[idxs[0]].v3d,
                merged_pts[idxs[1]].v3d,
                merged_pts[idxs[2]].v3d,
            ];
            let uvs = [
                merged_pts[idxs[0]].uv,
                merged_pts[idxs[1]].uv,
                merged_pts[idxs[2]].uv,
            ];
            let mut norms = [[0.0; 3]; 3];
            for c in 0..3 {
                let s = eval_surface(surf, uvs[c][0], uvs[c][1])?;
                norms[c] = if face.sense == Sense::Forward {
                    s.normal
                } else {
                    scale3(s.normal, -1.0)
                };
            }
            out_tris.push(v3d);
            out_norms.push(norms);
            out_uvs.push(uvs);
        }
    }

    if out_tris.is_empty() {
        return Err(SolidError::InvalidGeometry(
            "face triangulation produced 0 non-degenerate triangles".to_string(),
        ));
    }

    Ok(FaceTessOutput {
        triangles: out_tris,
        normals: out_norms,
        uvs: out_uvs,
    })
}

fn should_flip_uv_triangles(
    surf: &EntityKind,
    face_sense: Sense,
    merged_pts: &[UvVertex],
    uv_tris: &[crate::cdt::UvTriangle],
    local_vertices: &[[f64; 3]],
) -> bool {
    // Vote weighted by 3D triangle area across up to 16 triangles so degenerate near-pole slivers never dominate
    let mut vote = 0.0;
    for ut in uv_tris.iter().take(16) {
        let p0 = local_vertices[ut.v3d[0] as usize];
        let p1 = local_vertices[ut.v3d[1] as usize];
        let p2 = local_vertices[ut.v3d[2] as usize];
        let geom_n = cross3(sub3(p1, p0), sub3(p2, p0));
        if len_sq3(geom_n) <= 1e-22 {
            continue;
        }
        let uv_c = ut.centroid_uv;
        if let Ok(s) = eval_surface(surf, uv_c[0], uv_c[1]) {
            let target_n = if face_sense == Sense::Forward {
                s.normal
            } else {
                scale3(s.normal, -1.0)
            };
            vote += dot3(geom_n, target_n);
        } else {
            let _ = merged_pts;
        }
    }
    vote < 0.0
}

fn project_loop_to_uv(
    doc: &AcisDocument,
    first_coedge: usize,
    surf: &EntityKind,
    edge_cache: &HashMap<usize, DiscretizedEdge>,
    local_vertices: &[[f64; 3]],
) -> Result<ProjectedLoop, SolidError> {
    let coedge_ids = collect_coedge_ring(doc, first_coedge);
    let mut vertices: Vec<UvVertex> = Vec::new();
    let mut last_uv: Option<[f64; 2]> = None;

    for cid in coedge_ids {
        let Some(EntityKind::Coedge(ce)) = doc.get(Some(cid)).map(|r| &r.kind) else {
            continue;
        };
        let Some(eid) = ce.edge else {
            continue;
        };
        let disc = edge_cache.get(&eid).ok_or_else(|| {
            SolidError::InvalidGeometry(format!("missing discretized edge ${eid}"))
        })?;

        let pcurve_opt = doc.get(ce.pcurve).and_then(|r| match &r.kind {
            EntityKind::Pcurve(pc) if !pc.poles_uv.is_empty() => Some(pc),
            _ => None,
        });

        let iter_indices: Vec<usize> = if ce.sense == Sense::Forward {
            (0..disc.v3d_indices.len()).collect()
        } else {
            (0..disc.v3d_indices.len()).rev().collect()
        };

        for (step, &k) in iter_indices.iter().enumerate() {
            let v3d = disc.v3d_indices[k];
            // Skip duplicate transition vertex between consecutive coedges if 3D index matches previous
            if step == 0 {
                if let Some(prev) = vertices.last() {
                    if prev.v3d == v3d {
                        continue;
                    }
                }
            }
            let pt3d = local_vertices[v3d as usize];
            let uv = if let Some(pc) = pcurve_opt {
                let t = disc.curve_params[k];
                if let Some(mut p_uv) = eval_pcurve_uv(pc, t) {
                    if let Some(h) = last_uv {
                        if let Ok(dom) = surface_domain(surf) {
                            if let Some(up) = dom.u_period {
                                p_uv[0] = unwrap_periodic_angle(p_uv[0], h[0], up);
                            }
                            if let Some(vp) = dom.v_period {
                                p_uv[1] = unwrap_periodic_angle(p_uv[1], h[1], vp);
                            }
                        }
                    }
                    // Sanity check: confirm pcurve UV evaluates accurately to `pt3d`; otherwise project 3D point directly.
                    // Never scale tolerance proportionally to large world offsets (e.g. 1e7 mm coordinates on a small fillet!).
                    let pc_err = eval_surface(surf, p_uv[0], p_uv[1])
                        .map(|s| dist3(s.pos, pt3d))
                        .unwrap_or(f64::INFINITY);
                    let pos_tol = (1e-4 * (1.0 + len3(pt3d) * 1e-8)).min(1e-2);
                    if pc_err <= pos_tol {
                        p_uv
                    } else {
                        project_point_to_surface_uv(surf, pt3d, last_uv)?
                    }
                } else {
                    project_point_to_surface_uv(surf, pt3d, last_uv)?
                }
            } else {
                project_point_to_surface_uv(surf, pt3d, last_uv)?
            };

            last_uv = Some(uv);
            vertices.push(UvVertex { uv, v3d });
        }
    }

    if vertices.len() < 2 {
        return Err(SolidError::InvalidGeometry(
            "projected coedge loop has fewer than 2 vertices".to_string(),
        ));
    }

    let first = vertices[0].uv;
    let last = vertices.last().unwrap().uv;
    let delta_u = last[0] - first[0];
    let delta_v = last[1] - first[1];

    Ok(ProjectedLoop {
        vertices,
        delta_u,
        delta_v,
    })
}

/// Bridges 1 or 2 circumferential `v`-periodic loops (`|Δv| ≈ 2π`, e.g., cylinder/cone top & bottom circles,
/// cone base + apex, sphere cap + pole) into a single simple closed 2D UV polygon sharing identical 3D
/// vertex indices along the left and right virtual seam!
fn build_periodic_v_band_regions(
    surf: &EntityKind,
    face_sense: Sense,
    v_loops: &[ProjectedLoop],
    hole_candidates: &[Vec<UvVertex>],
    opts: &TessellationOptions,
    local_vertices: &mut Vec<[f64; 3]>,
) -> Result<Vec<UvRegion>, SolidError> {
    if v_loops.len() <= 2 {
        return Ok(vec![build_periodic_v_band_region(
            surf,
            face_sense,
            v_loops,
            hole_candidates,
            opts,
            local_vertices,
        )?]);
    }
    let avg_u = |pl: &ProjectedLoop| -> f64 {
        pl.vertices.iter().map(|p| p.uv[0]).sum::<f64>() / (pl.vertices.len().max(1) as f64)
    };
    let mut sorted: Vec<ProjectedLoop> = v_loops.to_vec();
    sorted.sort_by(|a, b| avg_u(a).total_cmp(&avg_u(b)));
    let mut bands: Vec<(f64, f64, Vec<ProjectedLoop>)> = Vec::new();
    let mut i = 0;
    while i < sorted.len() {
        if i + 1 < sorted.len() {
            let u0 = avg_u(&sorted[i]);
            let u1 = avg_u(&sorted[i + 1]);
            bands.push((u0, u1, vec![sorted[i].clone(), sorted[i + 1].clone()]));
            i += 2;
        } else {
            let u0 = avg_u(&sorted[i]);
            bands.push((u0, u0, vec![sorted[i].clone()]));
            i += 1;
        }
    }
    let mut band_holes: Vec<Vec<Vec<UvVertex>>> = vec![Vec::new(); bands.len()];
    for h in hole_candidates {
        let hu = h.iter().map(|p| p.uv[0]).sum::<f64>() / (h.len().max(1) as f64);
        let best = bands
            .iter()
            .enumerate()
            .min_by(|(_, a), (_, b)| {
                let da = if hu < a.0 {
                    a.0 - hu
                } else if hu > a.1 {
                    hu - a.1
                } else {
                    0.0
                };
                let db = if hu < b.0 {
                    b.0 - hu
                } else if hu > b.1 {
                    hu - b.1
                } else {
                    0.0
                };
                da.total_cmp(&db)
            })
            .map(|(idx, _)| idx)
            .unwrap_or(0);
        band_holes[best].push(h.clone());
    }
    let mut out = Vec::with_capacity(bands.len());
    for (idx, (_, _, pair)) in bands.into_iter().enumerate() {
        out.push(build_periodic_v_band_region(
            surf,
            face_sense,
            &pair,
            &band_holes[idx],
            opts,
            local_vertices,
        )?);
    }
    Ok(out)
}

fn build_periodic_v_band_region(
    surf: &EntityKind,
    face_sense: Sense,
    v_loops: &[ProjectedLoop],
    hole_candidates: &[Vec<UvVertex>],
    opts: &TessellationOptions,
    local_vertices: &mut Vec<[f64; 3]>,
) -> Result<(Vec<UvVertex>, Vec<Vec<UvVertex>>), SolidError> {
    // Helper: normalize a circumferential loop `[p_0, ..., p_m]` (`p_m.v3d == p_0.v3d`) so `v` increases
    // monotonically from `v_start` to `v_start + 2π`.
    let normalize_increasing_v = |pl: &ProjectedLoop| -> Vec<UvVertex> {
        let mut pts = pl.vertices.clone();
        if pl.delta_v < 0.0 {
            pts.reverse();
        }
        pts
    };

    let (mut low_row, mut high_row) = if v_loops.len() >= 2 {
        let mut r0 = normalize_increasing_v(&v_loops[0]);
        let mut r1 = normalize_increasing_v(&v_loops[1]);

        let avg_u0 = r0.iter().map(|p| p.uv[0]).sum::<f64>() / (r0.len() as f64);
        let avg_u1 = r1.iter().map(|p| p.uv[0]).sum::<f64>() / (r1.len() as f64);
        if avg_u0 > avg_u1 {
            std::mem::swap(&mut r0, &mut r1);
        }

        // Rotate `r1`'s cyclic start so `r1[0].uv[1]` is closest to `r0[0].uv[1]` (minimizes virtual seam twist!)
        let target_v0 = r0[0].uv[1];
        let ring_len = r1.len() - 1; // last element is cyclic wrap of index 0
        if ring_len >= 2 {
            let mut best_k = 0usize;
            let mut best_diff = f64::INFINITY;
            for (k, item) in r1.iter().enumerate().take(ring_len) {
                let wrapped = unwrap_periodic_angle(item.uv[1], target_v0, TAU);
                let diff = (wrapped - target_v0).abs();
                if diff < best_diff {
                    best_diff = diff;
                    best_k = k;
                }
            }
            let mut rotated = Vec::with_capacity(ring_len + 1);
            let mut prev_v = unwrap_periodic_angle(r1[best_k].uv[1], target_v0, TAU);
            for step in 0..=ring_len {
                let src = r1[(best_k + step) % ring_len];
                let v = if step == 0 {
                    prev_v
                } else {
                    let nv = unwrap_periodic_angle(src.uv[1], prev_v, TAU);
                    prev_v = if nv >= prev_v { nv } else { nv + TAU };
                    prev_v
                };
                rotated.push(UvVertex {
                    uv: [src.uv[0], v],
                    v3d: src.v3d,
                });
            }
            r1 = rotated;
        }
        (r0, r1)
    } else {
        // Single circumferential loop -> closes at cone apex or sphere pole!
        let r0 = normalize_increasing_v(&v_loops[0]);
        let avg_u0 = r0.iter().map(|p| p.uv[0]).sum::<f64>() / (r0.len() as f64);

        let (u_sing, sing_pos) = match surf {
            EntityKind::ConeSurface(c) if c.sin_angle.abs() > 1e-12 => {
                let r_base = len3(c.major_axis);
                let u_sc = if c.u_scale.abs() > 1e-15 {
                    c.u_scale
                } else {
                    1.0
                };
                let u_apex = -r_base / (u_sc * c.sin_angle);
                let s = eval_surface(surf, u_apex, 0.0)?;
                (u_apex, s.pos)
            }
            EntityKind::SphereSurface(_) => {
                // Choose pole (+PI/2 vs -PI/2): check loop circulation around pole_dir!
                // If `avg_u0 >= 0` and cap is near north pole, or decide from loop sense:
                let u_pole =
                    if determine_sphere_cap_pole(&v_loops[0], surf, face_sense, local_vertices)
                        > 0.0
                    {
                        0.5 * PI
                    } else {
                        -0.5 * PI
                    };
                let s = eval_surface(surf, u_pole, 0.0)?;
                (u_pole, s.pos)
            }
            _ => {
                return Err(SolidError::InvalidGeometry(
                    "single periodic loop on surface without apex or pole singularity".to_string(),
                ));
            }
        };

        // Reuse existing vertex at `sing_pos` if within tolerance, else allocate once
        let sing_v3d = local_vertices
            .iter()
            .position(|&p| dist3(p, sing_pos) <= 1e-6)
            .map(|i| i as u32)
            .unwrap_or_else(|| {
                let idx = local_vertices.len() as u32;
                local_vertices.push(sing_pos);
                idx
            });

        let sing_row: Vec<UvVertex> = r0
            .iter()
            .map(|v| UvVertex {
                uv: [u_sing, v.uv[1]],
                v3d: sing_v3d,
            })
            .collect();

        if avg_u0 <= u_sing {
            (r0, sing_row)
        } else {
            (sing_row, r0)
        }
    };

    // Build shared intermediate seam vertices along `u` between `low_row` and `high_row` when curved in `u`!
    let u_low_end = low_row.last().unwrap().uv[0];
    let u_high_end = high_row.last().unwrap().uv[0];
    let v_left = low_row[0].uv[1];
    let v_right = low_row.last().unwrap().uv[1];

    let seam_subdivs = match surf {
        EntityKind::SphereSurface(_)
        | EntityKind::TorusSurface(_)
        | EntityKind::SplineSurface(_) => {
            (((u_high_end - u_low_end).abs() / opts.angle_tol_rad.max(0.05)).ceil() as usize)
                .clamp(1, opts.max_subdivisions)
        }
        _ => 1usize,
    };

    let mut seam_mid_v3ds: Vec<(f64, u32)> = Vec::new();
    for s in 1..seam_subdivs {
        let f = (s as f64) / (seam_subdivs as f64);
        let u_m = low_row[0].uv[0] + f * (high_row[0].uv[0] - low_row[0].uv[0]);
        let v_m = low_row[0].uv[1] + f * (high_row[0].uv[1] - low_row[0].uv[1]);
        let sample = eval_surface(surf, u_m, v_m)?;
        let idx = local_vertices.len() as u32;
        local_vertices.push(sample.pos);
        seam_mid_v3ds.push((f, idx));
    }

    // Assemble CCW outer UV polygon:
    // 1. `low_row` from `v_left` -> `v_right`
    // 2. Right virtual seam upward (`seam_mid_v3ds` at `v_right`)
    // 3. `high_row` reversed from `v_right` -> `v_left`
    // 4. Left virtual seam downward (`seam_mid_v3ds` reversed at `v_left`, sharing identical `v3d`!)
    let mut outer = Vec::with_capacity(low_row.len() + high_row.len() + seam_mid_v3ds.len() * 2);
    outer.extend_from_slice(&low_row);
    for &(f, mid_v3d) in &seam_mid_v3ds {
        let u_r = low_row.last().unwrap().uv[0]
            + f * (high_row.last().unwrap().uv[0] - low_row.last().unwrap().uv[0]);
        let v_r = v_right + f * (high_row.last().unwrap().uv[1] - v_right);
        outer.push(UvVertex {
            uv: [u_r, v_r],
            v3d: mid_v3d,
        });
    }
    for v in high_row.iter().rev() {
        outer.push(*v);
    }
    for &(f, mid_v3d) in seam_mid_v3ds.iter().rev() {
        let u_l = low_row[0].uv[0] + f * (high_row[0].uv[0] - low_row[0].uv[0]);
        let v_l = v_left + f * (high_row[0].uv[1] - v_left);
        outer.push(UvVertex {
            uv: [u_l, v_l],
            v3d: mid_v3d,
        });
    }

    // Shift any ordinary hole loops by multiples of `2π` in `v` so they sit inside `[v_left, v_right]`
    let v_mid_band = 0.5 * (v_left + v_right);
    let mut holes = Vec::with_capacity(hole_candidates.len());
    for h in hole_candidates {
        let h_v_avg = h.iter().map(|p| p.uv[1]).sum::<f64>() / (h.len() as f64);
        let target_avg = unwrap_periodic_angle(h_v_avg, v_mid_band, TAU);
        let shift = target_avg - h_v_avg;
        holes.push(
            h.iter()
                .map(|p| UvVertex {
                    uv: [p.uv[0], p.uv[1] + shift],
                    v3d: p.v3d,
                })
                .collect(),
        );
    }

    let _ = (&mut low_row, &mut high_row);
    Ok((outer, holes))
}

/// Bridges 2 `u`-periodic loops (`|Δu| ≈ 2π`, e.g., minor-tube circular ends of a torus elbow)
/// into a single simple closed 2D UV polygon sharing identical 3D vertices along the virtual seam.
fn build_periodic_u_band_regions(
    surf: &EntityKind,
    u_loops: &[ProjectedLoop],
    hole_candidates: &[Vec<UvVertex>],
    opts: &TessellationOptions,
    local_vertices: &mut Vec<[f64; 3]>,
) -> Result<Vec<UvRegion>, SolidError> {
    if u_loops.len() <= 2 {
        return Ok(vec![build_periodic_u_band_region(
            surf,
            u_loops,
            hole_candidates,
            opts,
            local_vertices,
        )?]);
    }
    let avg_v_raw = |pl: &ProjectedLoop| -> f64 {
        pl.vertices.iter().map(|p| p.uv[1]).sum::<f64>() / (pl.vertices.len().max(1) as f64)
    };
    let ref_v = avg_v_raw(&u_loops[0]);
    let mut sorted: Vec<(f64, ProjectedLoop)> = u_loops
        .iter()
        .map(|pl| {
            let v = unwrap_periodic_angle(avg_v_raw(pl), ref_v, TAU);
            (v, pl.clone())
        })
        .collect();
    sorted.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut bands: Vec<(f64, f64, Vec<ProjectedLoop>)> = Vec::new();
    let mut i = 0;
    while i + 1 < sorted.len() {
        bands.push((
            sorted[i].0,
            sorted[i + 1].0,
            vec![sorted[i].1.clone(), sorted[i + 1].1.clone()],
        ));
        i += 2;
    }
    let mut band_holes: Vec<Vec<Vec<UvVertex>>> = vec![Vec::new(); bands.len()];
    for h in hole_candidates {
        let hv = unwrap_periodic_angle(
            h.iter().map(|p| p.uv[1]).sum::<f64>() / (h.len().max(1) as f64),
            ref_v,
            TAU,
        );
        let best = bands
            .iter()
            .enumerate()
            .min_by(|(_, a), (_, b)| {
                let da = if hv < a.0 {
                    a.0 - hv
                } else if hv > a.1 {
                    hv - a.1
                } else {
                    0.0
                };
                let db = if hv < b.0 {
                    b.0 - hv
                } else if hv > b.1 {
                    hv - b.1
                } else {
                    0.0
                };
                da.total_cmp(&db)
            })
            .map(|(idx, _)| idx)
            .unwrap_or(0);
        band_holes[best].push(h.clone());
    }
    let mut out = Vec::with_capacity(bands.len());
    for (idx, (_, _, pair)) in bands.into_iter().enumerate() {
        out.push(build_periodic_u_band_region(
            surf,
            &pair,
            &band_holes[idx],
            opts,
            local_vertices,
        )?);
    }
    Ok(out)
}

fn build_periodic_u_band_region(
    surf: &EntityKind,
    u_loops: &[ProjectedLoop],
    hole_candidates: &[Vec<UvVertex>],
    opts: &TessellationOptions,
    local_vertices: &mut Vec<[f64; 3]>,
) -> Result<(Vec<UvVertex>, Vec<Vec<UvVertex>>), SolidError> {
    if u_loops.len() < 2 {
        return Err(SolidError::InvalidGeometry(
            "single u-periodic loop on surface without pole singularity".to_string(),
        ));
    }

    let normalize_increasing_u = |pl: &ProjectedLoop| -> Vec<UvVertex> {
        let mut pts = pl.vertices.clone();
        if pl.delta_u < 0.0 {
            pts.reverse();
        }
        pts
    };

    let mut r0 = normalize_increasing_u(&u_loops[0]);
    let mut r1 = normalize_increasing_u(&u_loops[1]);

    // Unwrap r1's v relative to r0's v if torus v is periodic
    let avg_v0 = r0.iter().map(|p| p.uv[1]).sum::<f64>() / (r0.len() as f64);
    let avg_v1_raw = r1.iter().map(|p| p.uv[1]).sum::<f64>() / (r1.len() as f64);
    let avg_v1 = unwrap_periodic_angle(avg_v1_raw, avg_v0, TAU);
    let v_shift = avg_v1 - avg_v1_raw;
    for p in &mut r1 {
        p.uv[1] += v_shift;
    }
    if avg_v0 > avg_v1 {
        std::mem::swap(&mut r0, &mut r1);
    }

    // Rotate `r1`'s cyclic start so `r1[0].uv[0]` is closest to `r0[0].uv[0]`
    let target_u0 = r0[0].uv[0];
    let ring_len = r1.len() - 1;
    if ring_len >= 2 {
        let mut best_k = 0usize;
        let mut best_diff = f64::INFINITY;
        for (k, item) in r1.iter().enumerate().take(ring_len) {
            let wrapped = unwrap_periodic_angle(item.uv[0], target_u0, TAU);
            let diff = (wrapped - target_u0).abs();
            if diff < best_diff {
                best_diff = diff;
                best_k = k;
            }
        }
        let mut rotated = Vec::with_capacity(ring_len + 1);
        let mut prev_u = unwrap_periodic_angle(r1[best_k].uv[0], target_u0, TAU);
        for step in 0..=ring_len {
            let src = r1[(best_k + step) % ring_len];
            let u = if step == 0 {
                prev_u
            } else {
                let nu = unwrap_periodic_angle(src.uv[0], prev_u, TAU);
                prev_u = if nu >= prev_u { nu } else { nu + TAU };
                prev_u
            };
            rotated.push(UvVertex {
                uv: [u, src.uv[1]],
                v3d: src.v3d,
            });
        }
        r1 = rotated;
    }

    let v_low_end = r0.last().unwrap().uv[1];
    let v_high_end = r1.last().unwrap().uv[1];
    let u_left = r0[0].uv[0];
    let u_right = r0.last().unwrap().uv[0];

    let seam_subdivs = (((v_high_end - v_low_end).abs() / opts.angle_tol_rad.max(0.05)).ceil()
        as usize)
        .clamp(1, opts.max_subdivisions);

    let mut seam_mid_v3ds: Vec<(f64, u32)> = Vec::new();
    for s in 1..seam_subdivs {
        let f = (s as f64) / (seam_subdivs as f64);
        let u_m = r0[0].uv[0] + f * (r1[0].uv[0] - r0[0].uv[0]);
        let v_m = r0[0].uv[1] + f * (r1[0].uv[1] - r0[0].uv[1]);
        let sample = eval_surface(surf, u_m, v_m)?;
        let idx = local_vertices.len() as u32;
        local_vertices.push(sample.pos);
        seam_mid_v3ds.push((f, idx));
    }

    let mut outer = Vec::with_capacity(r0.len() + r1.len() + seam_mid_v3ds.len() * 2);
    outer.extend_from_slice(&r0);
    for &(f, mid_v3d) in &seam_mid_v3ds {
        let u_r = u_right + f * (r1.last().unwrap().uv[0] - u_right);
        let v_r = v_low_end + f * (v_high_end - v_low_end);
        outer.push(UvVertex {
            uv: [u_r, v_r],
            v3d: mid_v3d,
        });
    }
    for v in r1.iter().rev() {
        outer.push(*v);
    }
    for &(f, mid_v3d) in seam_mid_v3ds.iter().rev() {
        let u_l = u_left + f * (r1[0].uv[0] - u_left);
        let v_l = r0[0].uv[1] + f * (r1[0].uv[1] - r0[0].uv[1]);
        outer.push(UvVertex {
            uv: [u_l, v_l],
            v3d: mid_v3d,
        });
    }

    let u_mid_band = 0.5 * (u_left + u_right);
    let mut holes = Vec::with_capacity(hole_candidates.len());
    for h in hole_candidates {
        let h_u_avg = h.iter().map(|p| p.uv[0]).sum::<f64>() / (h.len() as f64);
        let target_avg = unwrap_periodic_angle(h_u_avg, u_mid_band, TAU);
        let shift = target_avg - h_u_avg;
        holes.push(
            h.iter()
                .map(|p| UvVertex {
                    uv: [p.uv[0] + shift, p.uv[1]],
                    v3d: p.v3d,
                })
                .collect(),
        );
    }

    Ok((outer, holes))
}

fn determine_sphere_cap_pole(
    pl: &ProjectedLoop,
    surf: &EntityKind,
    face_sense: Sense,
    local_vertices: &[[f64; 3]],
) -> f64 {
    let EntityKind::SphereSurface(s) = surf else {
        return 1.0;
    };
    let Some(p_unit) = normalize3(s.pole_dir) else {
        return 1.0;
    };
    // Newell area vector of the 3D coedge loop: by right-hand rule around outward face normal,
    // if `face_sense == Forward` (outward from sphere), CCW traversal around north pole gives `+p_unit`!
    let mut area_vec = [0.0; 3];
    for w in pl.vertices.windows(2) {
        let a = sub3(local_vertices[w[0].v3d as usize], s.center);
        let b = sub3(local_vertices[w[1].v3d as usize], s.center);
        area_vec = add3(area_vec, cross3(a, b));
    }
    let mut sign = dot3(area_vec, p_unit);
    if face_sense == Sense::Reversed {
        sign = -sign;
    }
    if s.radius < 0.0 {
        sign = -sign;
    }
    if sign >= 0.0 {
        1.0
    } else {
        -1.0
    }
}

type UvRegion = (Vec<UvVertex>, Vec<Vec<UvVertex>>);

fn classify_outer_and_hole_uv_loops(
    mut loops: Vec<Vec<UvVertex>>,
) -> Result<Vec<UvRegion>, SolidError> {
    if loops.is_empty() {
        return Err(SolidError::InvalidGeometry(
            "no closed UV loops to classify".to_string(),
        ));
    }
    if loops.len() == 1 {
        return Ok(vec![(loops.pop().unwrap(), Vec::new())]);
    }

    // Sort descending by absolute 2D UV area
    loops.sort_by(|a, b| {
        let aa = polygon_signed_area_2d(&a.iter().map(|v| v.uv).collect::<Vec<_>>()).abs();
        let ab = polygon_signed_area_2d(&b.iter().map(|v| v.uv).collect::<Vec<_>>()).abs();
        ab.partial_cmp(&aa).unwrap_or(std::cmp::Ordering::Equal)
    });

    // Determine nesting depth and immediate parent of each loop
    let n = loops.len();
    let mut parent: Vec<Option<usize>> = vec![None; n];
    let mut depth: Vec<usize> = vec![0; n];

    for i in 1..n {
        let li = &loops[i];
        // Collect multiple probes (centroid + evenly spaced edge midpoints) so a
        // vertex touching a parent boundary cannot misclassify containment.
        let mut probes: Vec<[f64; 2]> = Vec::with_capacity(9);
        if !li.is_empty() {
            let cx = li.iter().map(|v| v.uv[0]).sum::<f64>() / (li.len() as f64);
            let cy = li.iter().map(|v| v.uv[1]).sum::<f64>() / (li.len() as f64);
            probes.push([cx, cy]);
            let step = (li.len() / 8).max(1);
            let mut k = 0;
            while k < li.len() && probes.len() < 9 {
                let a = li[k].uv;
                let b = li[(k + 1) % li.len()].uv;
                probes.push([0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])]);
                k += step;
            }
        }
        for j in (0..i).rev() {
            let mut inside_votes = 0usize;
            let mut outside_votes = 0usize;
            for &probe in &probes {
                if min_dist_to_loop_edges(&loops[j], probe) <= 1e-9 {
                    continue;
                }
                if point_inside_uv_polygon(&loops[j], probe) {
                    inside_votes += 1;
                } else {
                    outside_votes += 1;
                }
            }
            let is_inside = if inside_votes + outside_votes > 0 {
                inside_votes > outside_votes
            } else {
                point_inside_uv_polygon(&loops[j], li[0].uv)
            };
            if is_inside {
                if parent[i].is_none() {
                    parent[i] = Some(j);
                }
                depth[i] += 1;
            }
        }
    }

    let mut regions: Vec<(Vec<UvVertex>, Vec<Vec<UvVertex>>)> = Vec::new();
    let mut outer_region_slot: HashMap<usize, usize> = HashMap::new();

    for i in 0..n {
        if depth[i] % 2 == 0 {
            let slot = regions.len();
            outer_region_slot.insert(i, slot);
            regions.push((loops[i].clone(), Vec::new()));
        } else if let Some(p) = parent[i] {
            if let Some(&slot) = outer_region_slot.get(&p) {
                regions[slot].1.push(loops[i].clone());
            }
        }
    }

    Ok(regions)
}

fn generate_interior_steiner_points(
    surf: &EntityKind,
    outer: &[UvVertex],
    holes: &[Vec<UvVertex>],
    opts: &TessellationOptions,
    local_vertices: &mut Vec<[f64; 3]>,
) -> Vec<UvVertex> {
    let mut u_min = f64::INFINITY;
    let mut u_max = f64::NEG_INFINITY;
    let mut v_min = f64::INFINITY;
    let mut v_max = f64::NEG_INFINITY;
    for p in outer {
        u_min = u_min.min(p.uv[0]);
        u_max = u_max.max(p.uv[0]);
        v_min = v_min.min(p.uv[1]);
        v_max = v_max.max(p.uv[1]);
    }
    let du_span = u_max - u_min;
    let dv_span = v_max - v_min;
    if du_span <= 1e-12 || dv_span <= 1e-12 {
        return Vec::new();
    }

    let (mut nu, mut nv) = estimate_surface_grid_steps(surf, [u_min, u_max], [v_min, v_max], opts);
    if nu <= 1 && nv <= 1 {
        return Vec::new();
    }
    // Bound interior Steiner density so large world-coordinate patches stay fast and crisp.
    while nu * nv > 1024 && (nu > 4 || nv > 4) {
        if nu >= nv && nu > 4 {
            nu = (nu * 3 / 4).max(4);
        } else if nv > 4 {
            nv = (nv * 3 / 4).max(4);
        } else {
            break;
        }
    }

    let du = du_span / (nu as f64);
    let dv = dv_span / (nv as f64);
    let min_clearance = 0.25 * du.min(dv);

    let mut steiner = Vec::new();
    for iu in 1..nu {
        let u = u_min + (iu as f64) * du;
        for iv in 1..nv {
            let v = v_min + (iv as f64) * dv;
            let uv = [u, v];
            if !point_inside_uv_polygon(outer, uv) {
                continue;
            }
            if min_dist_to_loop_edges(outer, uv) < min_clearance {
                continue;
            }
            if holes.iter().any(|h| {
                point_inside_uv_polygon(h, uv) || min_dist_to_loop_edges(h, uv) < min_clearance
            }) {
                continue;
            }
            if let Ok(s) = eval_surface(surf, u, v) {
                let idx = local_vertices.len() as u32;
                local_vertices.push(s.pos);
                steiner.push(UvVertex { uv, v3d: idx });
            }
        }
    }
    steiner
}

fn estimate_surface_grid_steps(
    surf: &EntityKind,
    u_range: [f64; 2],
    v_range: [f64; 2],
    opts: &TessellationOptions,
) -> (usize, usize) {
    let du = (u_range[1] - u_range[0]).abs();
    let dv = (v_range[1] - v_range[0]).abs();
    let ang_tol = opts.angle_tol_rad.max(0.03);
    let max_s = opts.max_subdivisions.max(8);

    match surf {
        EntityKind::PlaneSurface(_) => (1, 1),
        EntityKind::ConeSurface(c) => {
            // Rulings along `u` are straight lines (`chord_error == 0`), so `nu = 1` for cylinders
            // and `nu = 2..4` for cones so normal interpolation across taper stays sharp!
            let nu = if c.sin_angle.abs() > 1e-9 { 4 } else { 1 };
            let nv = ((dv / ang_tol).ceil() as usize).clamp(4, max_s);
            (nu, nv)
        }
        EntityKind::SphereSurface(s) => {
            let chord_ang = if s.radius.abs() > opts.chord_tol {
                2.0 * (1.0 - opts.chord_tol / s.radius.abs())
                    .clamp(-1.0, 1.0)
                    .acos()
            } else {
                ang_tol
            };
            let step = ang_tol.min(chord_ang.max(0.03));
            let nu = ((du / step).ceil() as usize).clamp(4, max_s);
            let nv = ((dv / step).ceil() as usize).clamp(8, max_s);
            (nu, nv)
        }
        EntityKind::TorusSurface(t) => {
            let r_min = t.minor_radius.abs().max(1e-6);
            let r_maj = (t.major_radius.abs() + r_min).max(1e-6);
            let step_u =
                ang_tol.min((2.0 * (1.0 - (opts.chord_tol / r_min).min(0.5)).acos()).max(0.04));
            let step_v =
                ang_tol.min((2.0 * (1.0 - (opts.chord_tol / r_maj).min(0.5)).acos()).max(0.04));
            let nu = ((du / step_u).ceil() as usize).clamp(6, max_s);
            let nv = ((dv / step_v).ceil() as usize).clamp(8, max_s);
            (nu, nv)
        }
        EntityKind::SplineSurface(sp) => {
            // Adaptive estimate by sampling 4x4 midpoints vs bilinear chord + normal turn
            let mut nu = (sp.poles.len() * 2).max(4);
            let mut nv = (sp.poles.first().map(|r| r.len()).unwrap_or(2) * 2).max(4);

            for _ in 0..3 {
                let mut refine_u = false;
                let mut refine_v = false;
                let su = du / (nu as f64);
                let sv = dv / (nv as f64);
                for iu in 0..nu.min(8) {
                    let ua = u_range[0] + (iu as f64) * su;
                    let ub = ua + su;
                    let um = 0.5 * (ua + ub);
                    let vm = 0.5 * (v_range[0] + v_range[1]);
                    if let (Ok(sa), Ok(sm), Ok(sb)) = (
                        eval_surface(surf, ua, vm),
                        eval_surface(surf, um, vm),
                        eval_surface(surf, ub, vm),
                    ) {
                        let mid = scale3(add3(sa.pos, sb.pos), 0.5);
                        let ang = dot3(sa.normal, sb.normal).clamp(-1.0, 1.0).acos();
                        if dist3(sm.pos, mid) > opts.chord_tol || ang > ang_tol {
                            refine_u = true;
                        }
                    }
                }
                for iv in 0..nv.min(8) {
                    let va = v_range[0] + (iv as f64) * sv;
                    let vb = va + sv;
                    let vm = 0.5 * (va + vb);
                    let um = 0.5 * (u_range[0] + u_range[1]);
                    if let (Ok(sa), Ok(sm), Ok(sb)) = (
                        eval_surface(surf, um, va),
                        eval_surface(surf, um, vm),
                        eval_surface(surf, um, vb),
                    ) {
                        let mid = scale3(add3(sa.pos, sb.pos), 0.5);
                        let ang = dot3(sa.normal, sb.normal).clamp(-1.0, 1.0).acos();
                        if dist3(sm.pos, mid) > opts.chord_tol || ang > ang_tol {
                            refine_v = true;
                        }
                    }
                }
                if refine_u && nu < max_s {
                    nu = (nu * 2).min(max_s);
                }
                if refine_v && nv < max_s {
                    nv = (nv * 2).min(max_s);
                }
                if !refine_u && !refine_v {
                    break;
                }
            }
            (nu, nv)
        }
        _ => (4, 4),
    }
}

/// Tessellates an untrimmed closed or open surface (`SphereSurface`, `TorusSurface`, or untrimmed `SplineSurface`).
fn tessellate_untrimmed_surface(
    surf: &EntityKind,
    face_sense: Sense,
    dom: &crate::eval::SurfaceDomain,
    opts: &TessellationOptions,
    local_vertices: &mut Vec<[f64; 3]>,
) -> Result<FaceTessOutput, SolidError> {
    let [u0, u1] = dom.u_bounds.ok_or_else(|| {
        SolidError::InvalidGeometry("unbounded surface has no trimming loops".to_string())
    })?;
    let [v0, v1] = dom.v_bounds.ok_or_else(|| {
        SolidError::InvalidGeometry("unbounded surface has no trimming loops".to_string())
    })?;

    let (nu, nv) = estimate_surface_grid_steps(surf, [u0, u1], [v0, v1], opts);
    let nu = nu.max(8);
    let nv = nv.max(12);

    let is_sphere = matches!(surf, EntityKind::SphereSurface(_));
    let wrap_u = dom.u_period.is_some() && !is_sphere;
    let wrap_v = dom.v_period.is_some();

    let rows = if wrap_u { nu } else { nu + 1 };
    let cols = if wrap_v { nv } else { nv + 1 };

    let south_pole_v3d = if is_sphere {
        let s = eval_surface(surf, u0, 0.0)?;
        let idx = local_vertices.len() as u32;
        local_vertices.push(s.pos);
        Some(idx)
    } else {
        None
    };
    let north_pole_v3d = if is_sphere {
        let s = eval_surface(surf, u1, 0.0)?;
        let idx = local_vertices.len() as u32;
        local_vertices.push(s.pos);
        Some(idx)
    } else {
        None
    };

    let mut grid_v3d = vec![vec![0u32; cols]; rows];
    for (iu, row_cells) in grid_v3d.iter_mut().enumerate() {
        let u = u0 + (iu as f64) / (nu as f64) * (u1 - u0);
        if is_sphere && iu == 0 {
            row_cells.fill(south_pole_v3d.unwrap());
            continue;
        }
        if is_sphere && iu == nu {
            row_cells.fill(north_pole_v3d.unwrap());
            continue;
        }
        for (iv, cell) in row_cells.iter_mut().enumerate() {
            let v = v0 + (iv as f64) / (nv as f64) * (v1 - v0);
            let s = eval_surface(surf, u, v)?;
            let idx = local_vertices.len() as u32;
            local_vertices.push(s.pos);
            *cell = idx;
        }
    }

    let mut triangles = Vec::with_capacity(nu * nv * 2);
    let mut normals = Vec::with_capacity(nu * nv * 2);
    let mut uvs = Vec::with_capacity(nu * nv * 2);

    for iu in 0..nu {
        let iu1 = if wrap_u { (iu + 1) % rows } else { iu + 1 };
        let ua = u0 + (iu as f64) / (nu as f64) * (u1 - u0);
        let ub = u0 + ((iu + 1) as f64) / (nu as f64) * (u1 - u0);

        for iv in 0..nv {
            let iv1 = if wrap_v { (iv + 1) % cols } else { iv + 1 };
            let va = v0 + (iv as f64) / (nv as f64) * (v1 - v0);
            let vb = v0 + ((iv + 1) as f64) / (nv as f64) * (v1 - v0);

            let idx00 = grid_v3d[iu][iv];
            let idx10 = grid_v3d[iu1][iv];
            let idx11 = grid_v3d[iu1][iv1];
            let idx01 = grid_v3d[iu][iv1];

            let uv00 = [ua, va];
            let uv10 = [ub, va];
            let uv11 = [ub, vb];
            let uv01 = [ua, vb];

            for (cand_v, cand_uv) in [
                ([idx00, idx10, idx11], [uv00, uv10, uv11]),
                ([idx00, idx11, idx01], [uv00, uv11, uv01]),
            ] {
                if cand_v[0] == cand_v[1] || cand_v[1] == cand_v[2] || cand_v[2] == cand_v[0] {
                    continue;
                }
                let p0 = local_vertices[cand_v[0] as usize];
                let p1 = local_vertices[cand_v[1] as usize];
                let p2 = local_vertices[cand_v[2] as usize];
                let uc = (cand_uv[0][0] + cand_uv[1][0] + cand_uv[2][0]) / 3.0;
                let vc = (cand_uv[0][1] + cand_uv[1][1] + cand_uv[2][1]) / 3.0;
                let sc = eval_surface(surf, uc, vc)?;
                let target_n = if face_sense == Sense::Forward {
                    sc.normal
                } else {
                    scale3(sc.normal, -1.0)
                };
                let geom_n = cross3(sub3(p1, p0), sub3(p2, p0));
                let (fin_v, fin_uv) = if dot3(geom_n, target_n) < 0.0 {
                    (
                        [cand_v[0], cand_v[2], cand_v[1]],
                        [cand_uv[0], cand_uv[2], cand_uv[1]],
                    )
                } else {
                    (cand_v, cand_uv)
                };
                let mut tri_n = [[0.0; 3]; 3];
                for c in 0..3 {
                    let s = eval_surface(surf, fin_uv[c][0], fin_uv[c][1])?;
                    tri_n[c] = if face_sense == Sense::Forward {
                        s.normal
                    } else {
                        scale3(s.normal, -1.0)
                    };
                }
                triangles.push(fin_v);
                normals.push(tri_n);
                uvs.push(fin_uv);
            }
        }
    }

    Ok(FaceTessOutput {
        triangles,
        normals,
        uvs,
    })
}

fn collect_chain_ids<F>(doc: &AcisDocument, start: RecordRef, next_fn: F, out: &mut Vec<usize>)
where
    F: Fn(&EntityKind) -> RecordRef,
{
    let mut visited = HashSet::new();
    let mut curr = start;
    while let Some(id) = curr {
        if !visited.insert(id) {
            break;
        }
        let Some(rec) = doc.get(Some(id)) else {
            break;
        };
        out.push(id);
        curr = next_fn(&rec.kind);
    }
}

fn collect_faces_from_list(
    doc: &AcisDocument,
    start: RecordRef,
    out: &mut Vec<usize>,
    seen: &mut HashSet<usize>,
) {
    let mut curr = start;
    while let Some(fid) = curr {
        if !seen.insert(fid) {
            break;
        }
        let Some(rec) = doc.get(Some(fid)) else {
            break;
        };
        if let EntityKind::Face(ref f) = rec.kind {
            out.push(fid);
            curr = f.next_face;
        } else {
            break;
        }
    }
}

fn collect_faces_from_subshells(
    doc: &AcisDocument,
    start: RecordRef,
    out: &mut Vec<usize>,
    seen_faces: &mut HashSet<usize>,
    seen_subshells: &mut HashSet<usize>,
) {
    let mut curr = start;
    while let Some(ssid) = curr {
        if !seen_subshells.insert(ssid) {
            break;
        }
        let Some(rec) = doc.get(Some(ssid)) else {
            break;
        };
        if let EntityKind::Subshell(ref ss) = rec.kind {
            collect_faces_from_list(doc, ss.face, out, seen_faces);
            collect_faces_from_subshells(doc, ss.child_subshell, out, seen_faces, seen_subshells);
            curr = ss.next_subshell;
        } else {
            break;
        }
    }
}

pub(crate) fn collect_coedge_ring(doc: &AcisDocument, start: usize) -> Vec<usize> {
    let mut ring = Vec::new();
    let mut visited = HashSet::new();
    let mut curr = Some(start);
    while let Some(cid) = curr {
        if !visited.insert(cid) {
            break;
        }
        let Some(rec) = doc.get(Some(cid)) else {
            break;
        };
        if let EntityKind::Coedge(ref ce) = rec.kind {
            ring.push(cid);
            if ce.next_coedge == Some(start) {
                break;
            }
            curr = ce.next_coedge;
        } else {
            break;
        }
    }
    ring
}

fn extract_coedge_chain_polyline(
    doc: &AcisDocument,
    first_coedge: usize,
    edge_cache: &HashMap<usize, DiscretizedEdge>,
    local_vertices: &[[f64; 3]],
) -> Vec<[f64; 3]> {
    let coedges = collect_coedge_ring(doc, first_coedge);
    let mut pts: Vec<[f64; 3]> = Vec::new();
    for cid in coedges {
        let Some(EntityKind::Coedge(ce)) = doc.get(Some(cid)).map(|r| &r.kind) else {
            continue;
        };
        let Some(eid) = ce.edge else {
            continue;
        };
        if let Some(disc) = edge_cache.get(&eid) {
            let iter: Box<dyn Iterator<Item = &u32>> = if ce.sense == Sense::Forward {
                Box::new(disc.v3d_indices.iter())
            } else {
                Box::new(disc.v3d_indices.iter().rev())
            };
            for &vi in iter {
                let p = local_vertices[vi as usize];
                if pts.last().map_or(true, |&last| dist3(last, p) > 1e-12) {
                    pts.push(p);
                }
            }
        }
    }
    pts
}
