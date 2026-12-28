use crate::error::SolidError;
use crate::eval::project_point_to_surface_uv;
use crate::math::*;
use crate::model::*;
use crate::tessellate::{collect_coedge_ring, tessellate_body, TessellationOptions};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// Applies a rigid translation `delta` to `body_id`'s `Transform` record without altering underlying B-rep geometry.
pub fn translate_body(
    doc: &mut AcisDocument,
    body_id: usize,
    delta: [f64; 3],
) -> Result<(), SolidError> {
    compose_body_transform(doc, body_id, &AffineTransform3::from_translation(delta))
}

/// Applies a rigid rotation around `(axis_origin, axis_dir)` by `angle_rad` to `body_id`'s `Transform` record.
pub fn rotate_body(
    doc: &mut AcisDocument,
    body_id: usize,
    axis_origin: [f64; 3],
    axis_dir: [f64; 3],
    angle_rad: f64,
) -> Result<(), SolidError> {
    let rot = AffineTransform3::from_axis_angle(axis_origin, axis_dir, angle_rad);
    compose_body_transform(doc, body_id, &rot)
}

/// Applies a uniform scale `factor` about `center` to `body_id`'s `Transform` record.
pub fn scale_body(
    doc: &mut AcisDocument,
    body_id: usize,
    center: [f64; 3],
    factor: f64,
) -> Result<(), SolidError> {
    if factor.abs() <= 1e-15 || !factor.is_finite() {
        return Err(SolidError::InvalidGeometry(
            "scale factor must be finite and non-zero".to_string(),
        ));
    }
    let sc = AffineTransform3::from_uniform_scale(center, factor);
    compose_body_transform(doc, body_id, &sc)
}

/// Composes `next_xf` onto `body_id`'s ACIS `transform` record (allocating one if `$-1`).
pub fn compose_body_transform(
    doc: &mut AcisDocument,
    body_id: usize,
    next_xf: &AffineTransform3,
) -> Result<(), SolidError> {
    let existing_tf_ref = match doc.get(Some(body_id)).map(|r| &r.kind) {
        Some(EntityKind::Body(b)) => b.transform,
        _ => {
            return Err(SolidError::InvalidReference {
                index: body_id as i64,
                expected: "body",
            })
        }
    };

    if let Some(tf_id) = existing_tf_ref {
        if let Some(EntityKind::Transform(ref mut tdata)) =
            doc.get_mut(Some(tf_id)).map(|r| &mut r.kind)
        {
            tdata.affine = tdata.affine.then(next_xf);
            return Ok(());
        }
    }

    let new_tf_id = doc.push_record(EntityKind::Transform(TransformData { affine: *next_xf }));
    if let Some(EntityKind::Body(ref mut b)) = doc.get_mut(Some(body_id)).map(|r| &mut r.kind) {
        b.transform = Some(new_tf_id);
    }
    Ok(())
}

/// One incident face-loop occurrence around a Weiler radial edge.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RadialEdgeUse {
    pub face_id: u32,
    /// `0` for outer loop, `1..=K` for inner hole loops.
    pub loop_index: u32,
    /// `true` if loop traversal runs `v_start -> v_end`, `false` if `v_end -> v_start`.
    pub same_direction: bool,
}

/// A Weiler radial edge capable of hosting 1, 2, 3, or N incident faces (`DESIGN.md` §6, `ENGINE_SPEC.md` §3.2).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RadialEdge {
    pub id: u32,
    pub v_start: u32,
    pub v_end: u32,
    pub incident_faces: Vec<RadialEdgeUse>,
}

/// A planar polygon face (with optional inner hole loops) inside a `RadialFaceSet`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RadialFace {
    pub id: u32,
    pub source_face_record: Option<usize>,
    pub normal: [f64; 3],
    /// Vertex indices into `RadialFaceSet::vertices` forming the CCW outer boundary.
    pub outer_loop: Vec<u32>,
    /// Vertex indices into `RadialFaceSet::vertices` forming CW inner hole loops.
    pub hole_loops: Vec<Vec<u32>>,
    /// Planar `(u, v)` coordinates per vertex of `outer_loop`.
    pub outer_uvs: Vec<[f64; 2]>,
    pub was_exact_planar: bool,
}

/// Optional analytic recipe preserved alongside facets (`ENGINE_SPEC.md` §3.2 `smart`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum SmartRecipe {
    Box {
        min: [f64; 3],
        max: [f64; 3],
    },
    Cylinder {
        center: [f64; 3],
        axis: [f64; 3],
        radius: f64,
        height: f64,
    },
    Extrude {
        height: f64,
        has_holes: bool,
    },
}

/// Weiler Radial-Edge `FaceSet` (`DESIGN.md` §§4, 6 & `ENGINE_SPEC.md` §3.2 `FreeShape`).
/// Always carries `converted: true` when converted from an imported ACIS/ASM solid so the studio
/// edits it as a converted copy and saves it as a new body.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RadialFaceSet {
    /// Always `true` for converted foreign solids (`DESIGN.md` §4).
    pub converted: bool,
    pub vertices: Vec<[f64; 3]>,
    pub edges: Vec<RadialEdge>,
    pub faces: Vec<RadialFace>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub smart: Option<SmartRecipe>,
}

/// Converts a solid `Body` into a Weiler radial-edge polygon `RadialFaceSet` marked `converted: true`.
/// - Planar faces bounded purely by straight edges are preserved directly as exact n-gon outer + hole loops
///   (no artificial diagonal splits on walls, boxes, or slabs!).
/// - Curved faces (or planar faces with curved arc boundaries) are converted from the watertight shared-edge
///   tessellation so adjacent planar and curved faces share exact vertex & radial-edge topology!
pub fn convert_to_faceset(
    doc: &AcisDocument,
    body_id: usize,
    opts: &TessellationOptions,
) -> Result<RadialFaceSet, SolidError> {
    let mesh = tessellate_body(doc, body_id, opts)?;
    let vertices = mesh.vertices.clone();

    // Build quantised 3D point -> `mesh.vertices` lookup so exact planar polygons bind to the exact same vertex indices!
    let mut pt_lookup: HashMap<(i64, i64, i64), u32> = HashMap::with_capacity(vertices.len());
    for (idx, &p) in vertices.iter().enumerate() {
        pt_lookup.insert(quantize_pt(p), idx as u32);
    }

    let body_xf = match doc.get(Some(body_id)).map(|r| &r.kind) {
        Some(EntityKind::Body(b)) => match doc.get(b.transform).map(|r| &r.kind) {
            Some(EntityKind::Transform(t)) => t.affine,
            _ => AffineTransform3::identity(),
        },
        _ => AffineTransform3::identity(),
    };

    // Group tessellated triangles by `source_face_record`
    let mut tris_by_face: HashMap<usize, Vec<usize>> = HashMap::new();
    for (ti, &fid) in mesh.face_record_ids.iter().enumerate() {
        tris_by_face.entry(fid).or_default().push(ti);
    }

    let mut visited_face_ids: Vec<usize> = Vec::new();
    for &fid in &mesh.face_record_ids {
        if !visited_face_ids.contains(&fid) {
            visited_face_ids.push(fid);
        }
    }

    let mut radial_faces: Vec<RadialFace> = Vec::new();
    let mut has_cone_surface = false;
    let mut all_faces_planar = !visited_face_ids.is_empty();

    for fid in visited_face_ids {
        let face_opt = doc.get(Some(fid)).and_then(|r| match &r.kind {
            EntityKind::Face(f) => Some(f),
            _ => None,
        });

        let surf_opt = face_opt.and_then(|f| doc.get(f.surface)).map(|r| &r.kind);
        if matches!(surf_opt, Some(EntityKind::ConeSurface(_))) {
            has_cone_surface = true;
        }
        if !matches!(surf_opt, Some(EntityKind::PlaneSurface(_))) {
            all_faces_planar = false;
        }

        // Check if this face is a `PlaneSurface` whose edges are all `StraightCurve`!
        if let (Some(face), Some(EntityKind::PlaneSurface(plane))) = (face_opt, surf_opt) {
            if let Some(exact_face) = try_extract_exact_planar_ngon(
                doc,
                fid,
                face,
                plane,
                &body_xf,
                &pt_lookup,
                &vertices,
                radial_faces.len() as u32,
            ) {
                radial_faces.push(exact_face);
                continue;
            }
        }

        // Curved face or curved-boundary planar face -> emit triangles from watertight mesh
        if let Some(tri_indices) = tris_by_face.get(&fid) {
            for &ti in tri_indices {
                let tri = mesh.triangles[ti];
                let p0 = vertices[tri[0] as usize];
                let p1 = vertices[tri[1] as usize];
                let p2 = vertices[tri[2] as usize];
                let normal = normalize3(cross3(sub3(p1, p0), sub3(p2, p0)))
                    .unwrap_or(mesh.triangle_normals[ti][0]);
                let uvs = mesh.triangle_uvs[ti];
                let face_id = radial_faces.len() as u32;
                radial_faces.push(RadialFace {
                    id: face_id,
                    source_face_record: Some(fid),
                    normal,
                    outer_loop: vec![tri[0], tri[1], tri[2]],
                    hole_loops: Vec::new(),
                    outer_uvs: vec![uvs[0], uvs[1], uvs[2]],
                    was_exact_planar: false,
                });
            }
        }
    }

    // Build Weiler radial-edge table recording all 1..N incident faces per undirected edge!
    let mut edges: Vec<RadialEdge> = Vec::new();
    let mut edge_lookup: HashMap<(u32, u32), u32> = HashMap::new();

    let mut register_loop_edges = |face_id: u32, loop_idx: u32, loop_verts: &[u32]| {
        let m = loop_verts.len();
        if m < 2 {
            return;
        }
        for i in 0..m {
            let a = loop_verts[i];
            let b = loop_verts[(i + 1) % m];
            if a == b {
                continue;
            }
            let (key, same_dir) = if a < b {
                ((a, b), true)
            } else {
                ((b, a), false)
            };
            let eid = *edge_lookup.entry(key).or_insert_with(|| {
                let id = edges.len() as u32;
                edges.push(RadialEdge {
                    id,
                    v_start: key.0,
                    v_end: key.1,
                    incident_faces: Vec::new(),
                });
                id
            });
            edges[eid as usize].incident_faces.push(RadialEdgeUse {
                face_id,
                loop_index: loop_idx,
                same_direction: same_dir,
            });
        }
    };

    for rf in &radial_faces {
        register_loop_edges(rf.id, 0, &rf.outer_loop);
        for (hi, hloop) in rf.hole_loops.iter().enumerate() {
            register_loop_edges(rf.id, (hi + 1) as u32, hloop);
        }
    }

    let smart = detect_smart_recipe(&radial_faces, &mesh, all_faces_planar, has_cone_surface);

    Ok(RadialFaceSet {
        converted: true,
        vertices,
        edges,
        faces: radial_faces,
        smart,
    })
}

fn quantize_pt(p: [f64; 3]) -> (i64, i64, i64) {
    (
        (p[0] * 1e7).round() as i64,
        (p[1] * 1e7).round() as i64,
        (p[2] * 1e7).round() as i64,
    )
}

#[allow(clippy::too_many_arguments)]
fn try_extract_exact_planar_ngon(
    doc: &AcisDocument,
    fid: usize,
    face: &FaceData,
    plane: &PlaneSurfaceData,
    body_xf: &AffineTransform3,
    pt_lookup: &HashMap<(i64, i64, i64), u32>,
    vertices: &[[f64; 3]],
    out_face_id: u32,
) -> Option<RadialFace> {
    let mut loops_v3d: Vec<(Vec<u32>, Vec<[f64; 2]>)> = Vec::new();
    let surf_kind = EntityKind::PlaneSurface(plane.clone());

    let mut curr_lp = face.loop_ref;
    let mut guard = 0usize;
    while let Some(lp_id) = curr_lp {
        guard += 1;
        if guard > 1024 {
            return None;
        }
        let EntityKind::Loop(ref lp) = doc.get(Some(lp_id))?.kind else {
            return None;
        };
        curr_lp = lp.next_loop;
        let c0 = lp.coedge?;
        let coedges = collect_coedge_ring(doc, c0);
        let mut ring_v = Vec::with_capacity(coedges.len());
        let mut ring_uv = Vec::with_capacity(coedges.len());

        for cid in coedges {
            let EntityKind::Coedge(ref ce) = doc.get(Some(cid))?.kind else {
                return None;
            };
            let EntityKind::Edge(ref ed) = doc.get(ce.edge)?.kind else {
                return None;
            };
            // Only extract exact polygon when every edge is a StraightCurve!
            if !matches!(
                doc.get(ed.curve).map(|r| &r.kind),
                Some(EntityKind::StraightCurve(_))
            ) {
                return None;
            }
            let v_ref = if ce.sense == Sense::Forward {
                ed.start_vertex
            } else {
                ed.end_vertex
            };
            let EntityKind::Vertex(ref vd) = doc.get(v_ref)?.kind else {
                return None;
            };
            let EntityKind::Point(ref pd) = doc.get(vd.point)?.kind else {
                return None;
            };
            let world_p = body_xf.apply_point(pd.coords);
            let v_idx = if let Some(&idx) = pt_lookup.get(&quantize_pt(world_p)) {
                idx
            } else {
                // Linear fallback within 1e-6
                vertices.iter().position(|&vp| dist3(vp, world_p) <= 1e-6)? as u32
            };
            let uv = project_point_to_surface_uv(&surf_kind, pd.coords, None).ok()?;
            ring_v.push(v_idx);
            ring_uv.push(uv);
        }
        if ring_v.len() >= 3 {
            loops_v3d.push((ring_v, ring_uv));
        }
    }

    if loops_v3d.is_empty() {
        return None;
    }

    // Compute outward world normal
    let mut local_n = normalize3(plane.normal)?;
    if face.sense == Sense::Reversed {
        local_n = scale3(local_n, -1.0);
    }
    let world_n = body_xf.apply_normal(local_n);

    // Sort loops descending by 2D projected area so index 0 is outer boundary and `1..` are holes
    loops_v3d.sort_by(|a, b| {
        let aa = polygon_signed_area_2d(&a.1).abs();
        let ab = polygon_signed_area_2d(&b.1).abs();
        ab.partial_cmp(&aa).unwrap_or(std::cmp::Ordering::Equal)
    });

    // Orient outer loop CCW around `world_n` and holes CW around `world_n`
    let orient_ring = |verts: &mut Vec<u32>, uvs: &mut Vec<[f64; 2]>, want_ccw: bool| {
        let mut newell = [0.0; 3];
        let m = verts.len();
        let origin = vertices[verts[0] as usize];
        for i in 1..(m - 1) {
            let a = sub3(vertices[verts[i] as usize], origin);
            let b = sub3(vertices[verts[i + 1] as usize], origin);
            newell = add3(newell, cross3(a, b));
        }
        let is_ccw = dot3(newell, world_n) >= 0.0;
        if is_ccw != want_ccw {
            verts.reverse();
            uvs.reverse();
        }
    };

    let (mut outer_loop, mut outer_uvs) = loops_v3d.remove(0);
    orient_ring(&mut outer_loop, &mut outer_uvs, true);

    let mut hole_loops = Vec::with_capacity(loops_v3d.len());
    for (mut hl, mut huv) in loops_v3d {
        orient_ring(&mut hl, &mut huv, false);
        hole_loops.push(hl);
    }

    Some(RadialFace {
        id: out_face_id,
        source_face_record: Some(fid),
        normal: world_n,
        outer_loop,
        hole_loops,
        outer_uvs,
        was_exact_planar: true,
    })
}

fn detect_smart_recipe(
    faces: &[RadialFace],
    mesh: &crate::tessellate::TessellatedMesh,
    all_planar: bool,
    has_cone: bool,
) -> Option<SmartRecipe> {
    if !mesh.report.is_closed || mesh.report.partial {
        return None;
    }
    let aabb = mesh.report.aabb;
    if all_planar
        && faces.len() == 6
        && faces
            .iter()
            .all(|f| f.outer_loop.len() == 4 && f.hole_loops.is_empty())
    {
        // Check if volume matches AABB volume (axis-aligned box)
        let dx = aabb.max[0] - aabb.min[0];
        let dy = aabb.max[1] - aabb.min[1];
        let dz = aabb.max[2] - aabb.min[2];
        let box_vol = dx * dy * dz;
        if let Some(vol) = mesh.report.volume {
            if (vol - box_vol).abs() <= 1e-5 * box_vol.max(1.0) {
                return Some(SmartRecipe::Box {
                    min: aabb.min,
                    max: aabb.max,
                });
            }
        }
    }
    if all_planar && faces.len() >= 5 {
        let has_holes = faces.iter().any(|f| !f.hole_loops.is_empty());
        let dz = aabb.max[2] - aabb.min[2];
        if dz > 1e-6 {
            return Some(SmartRecipe::Extrude {
                height: dz,
                has_holes,
            });
        }
    }
    if has_cone {
        let dz = aabb.max[2] - aabb.min[2];
        let rx = 0.5 * (aabb.max[0] - aabb.min[0]);
        let ry = 0.5 * (aabb.max[1] - aabb.min[1]);
        if (rx - ry).abs() <= 1e-3 * rx.max(1.0) && dz > 1e-6 {
            return Some(SmartRecipe::Cylinder {
                center: [
                    0.5 * (aabb.min[0] + aabb.max[0]),
                    0.5 * (aabb.min[1] + aabb.max[1]),
                    aabb.min[2],
                ],
                axis: [0.0, 0.0, 1.0],
                radius: rx,
                height: dz,
            });
        }
    }
    None
}
