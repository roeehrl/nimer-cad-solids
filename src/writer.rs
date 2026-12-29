use crate::error::SolidError;
use crate::math::*;
use crate::model::*;
use crate::report::{FileReport, ReportItem, ReportStatus};
use crate::sab::*;
use std::collections::HashMap;
use std::f64::consts::TAU;
use std::fmt::Write as _;

/// Builds a closed, watertight ACIS B-rep `AcisDocument` for an axis-aligned 3D box `[min, max]`.
pub fn build_box(min: [f64; 3], max: [f64; 3]) -> Result<AcisDocument, SolidError> {
    if min[0] >= max[0] - 1e-12 || min[1] >= max[1] - 1e-12 || min[2] >= max[2] - 1e-12 {
        return Err(SolidError::InvalidGeometry(format!(
            "box min {min:?} must be strictly less than max {max:?} on all 3 axes"
        )));
    }
    let outer = vec![
        [min[0], min[1]],
        [max[0], min[1]],
        [max[0], max[1]],
        [min[0], max[1]],
    ];
    let mut doc = build_extrusion(&outer, &[], max[2] - min[2])?;
    if min[2].abs() > 1e-15 {
        crate::faceset::translate_body(&mut doc, 0, [0.0, 0.0, min[2]])?;
    }
    Ok(doc)
}

/// Builds a closed, watertight ACIS B-rep `AcisDocument` for a planar 2D polygon extruded along `+Z`
/// from `z = 0` to `z = height`, supporting `0..K` inner hole loops (e.g., walls with door/window cutouts,
/// floor slabs with stair/shaft openings).
pub fn build_extrusion(
    outer_xy: &[[f64; 2]],
    holes_xy: &[Vec<[f64; 2]>],
    height: f64,
) -> Result<AcisDocument, SolidError> {
    if height <= 1e-12 || !height.is_finite() {
        return Err(SolidError::InvalidGeometry(
            "extrusion height must be positive and finite".to_string(),
        ));
    }

    let mut outer = sanitize_2d_ring(outer_xy);
    if outer.len() < 3 {
        return Err(SolidError::InvalidGeometry(
            "extrusion outer polygon must have at least 3 distinct vertices".to_string(),
        ));
    }
    let outer_area = polygon_signed_area_2d(&outer);
    if outer_area.abs() <= 1e-14 {
        return Err(SolidError::InvalidGeometry(
            "extrusion outer polygon has zero area".to_string(),
        ));
    }
    if outer_area < 0.0 {
        outer.reverse(); // Normalize CCW in XY
    }

    let mut holes: Vec<Vec<[f64; 2]>> = Vec::with_capacity(holes_xy.len());
    for h_in in holes_xy {
        let mut h = sanitize_2d_ring(h_in);
        if h.len() < 3 {
            return Err(SolidError::InvalidGeometry(
                "extrusion hole loop must have at least 3 distinct vertices".to_string(),
            ));
        }
        let ha = polygon_signed_area_2d(&h);
        if ha.abs() <= 1e-14 {
            return Err(SolidError::InvalidGeometry(
                "extrusion hole loop has zero area".to_string(),
            ));
        }
        if ha > 0.0 {
            h.reverse(); // Normalize CW in XY!
        }
        holes.push(h);
    }

    let mut all_rings: Vec<Vec<[f64; 2]>> = Vec::with_capacity(1 + holes.len());
    all_rings.push(outer);
    all_rings.extend(holes);

    let mut doc = AcisDocument::new(AcisHeader::default());

    // Reserve Body (0), Lump (1), Shell (2) at top so body_id is always 0!
    let body_id = doc.push_record(EntityKind::Body(BodyData {
        lump: None,
        wire: None,
        transform: None,
    }));
    let lump_id = doc.push_record(EntityKind::Lump(LumpData {
        next_lump: None,
        shell: None,
        body: Some(body_id),
    }));
    let shell_id = doc.push_record(EntityKind::Shell(ShellData {
        next_shell: None,
        subshell: None,
        face: None,
        wire: None,
        lump: Some(lump_id),
    }));
    if let EntityKind::Body(ref mut b) = doc.records[body_id].kind {
        b.lump = Some(lump_id);
    }
    if let EntityKind::Lump(ref mut l) = doc.records[lump_id].kind {
        l.shell = Some(shell_id);
    }

    // Create bottom & top vertices + vertical edges + bottom/top horizontal edges for each ring
    struct RingTopo {
        bot_verts: Vec<usize>,
        top_verts: Vec<usize>,
        bot_edges: Vec<usize>,
        top_edges: Vec<usize>,
        vert_edges: Vec<usize>,
        pts_xy: Vec<[f64; 2]>,
    }

    let mut ring_topos = Vec::with_capacity(all_rings.len());
    for pts in all_rings {
        let m = pts.len();
        let mut bot_verts = Vec::with_capacity(m);
        let mut top_verts = Vec::with_capacity(m);
        for &[x, y] in &pts {
            let pb = doc.push_record(EntityKind::Point(PointData {
                coords: [x, y, 0.0],
            }));
            let vb = doc.push_record(EntityKind::Vertex(VertexData {
                coedge_or_edge: None,
                point: Some(pb),
            }));
            bot_verts.push(vb);

            let pt = doc.push_record(EntityKind::Point(PointData {
                coords: [x, y, height],
            }));
            let vt = doc.push_record(EntityKind::Vertex(VertexData {
                coedge_or_edge: None,
                point: Some(pt),
            }));
            top_verts.push(vt);
        }

        let mut bot_edges = Vec::with_capacity(m);
        let mut top_edges = Vec::with_capacity(m);
        let mut vert_edges = Vec::with_capacity(m);

        for i in 0..m {
            let j = (i + 1) % m;
            let [x0, y0] = pts[i];
            let [x1, y1] = pts[j];
            let seg = [x1 - x0, y1 - y0, 0.0];
            let seg_len = len3(seg);
            let dir_unit = scale3(seg, 1.0 / seg_len);

            // Bottom horizontal edge `i -> j`
            let cb = doc.push_record(EntityKind::StraightCurve(StraightCurveData {
                root: [x0, y0, 0.0],
                dir: dir_unit,
                param_range: None,
            }));
            let eb = doc.push_record(EntityKind::Edge(EdgeData {
                start_vertex: Some(bot_verts[i]),
                start_param: Some(0.0),
                end_vertex: Some(bot_verts[j]),
                end_param: Some(seg_len),
                coedge: None,
                curve: Some(cb),
                sense: Sense::Forward,
            }));
            if let EntityKind::Vertex(ref mut v) = doc.records[bot_verts[i]].kind {
                if v.coedge_or_edge.is_none() {
                    v.coedge_or_edge = Some(eb);
                }
            }
            bot_edges.push(eb);

            // Top horizontal edge `i -> j`
            let ct = doc.push_record(EntityKind::StraightCurve(StraightCurveData {
                root: [x0, y0, height],
                dir: dir_unit,
                param_range: None,
            }));
            let et = doc.push_record(EntityKind::Edge(EdgeData {
                start_vertex: Some(top_verts[i]),
                start_param: Some(0.0),
                end_vertex: Some(top_verts[j]),
                end_param: Some(seg_len),
                coedge: None,
                curve: Some(ct),
                sense: Sense::Forward,
            }));
            if let EntityKind::Vertex(ref mut v) = doc.records[top_verts[i]].kind {
                if v.coedge_or_edge.is_none() {
                    v.coedge_or_edge = Some(et);
                }
            }
            top_edges.push(et);

            // Vertical edge `bot_verts[i] -> top_verts[i]`
            let cv = doc.push_record(EntityKind::StraightCurve(StraightCurveData {
                root: [x0, y0, 0.0],
                dir: [0.0, 0.0, 1.0],
                param_range: None,
            }));
            let ev = doc.push_record(EntityKind::Edge(EdgeData {
                start_vertex: Some(bot_verts[i]),
                start_param: Some(0.0),
                end_vertex: Some(top_verts[i]),
                end_param: Some(height),
                coedge: None,
                curve: Some(cv),
                sense: Sense::Forward,
            }));
            vert_edges.push(ev);
        }

        ring_topos.push(RingTopo {
            bot_verts,
            top_verts,
            bot_edges,
            top_edges,
            vert_edges,
            pts_xy: pts,
        });
    }

    let mut face_list: Vec<usize> = Vec::new();
    // Track coedges per edge so we link radial partner coedges (`coedge.partner_coedge`) and `edge.coedge`!
    let mut coedges_by_edge: HashMap<usize, Vec<usize>> = HashMap::new();

    // 1. Top Cap Face (`z = height`, outward normal `+Z`)
    // Looking down `+Z`, outer ring (CCW in XY) traverses `top_edges` Forward (`0..m`),
    // and each hole ring (CW in XY) ALSO traverses its `top_edges` Forward (`0..m`, which is CW in XY!).
    let top_surf = doc.push_record(EntityKind::PlaneSurface(PlaneSurfaceData {
        root: [0.0, 0.0, height],
        normal: [0.0, 0.0, 1.0],
        u_dir: [1.0, 0.0, 0.0],
        reverse_v: false,
    }));
    let top_face = doc.push_record(EntityKind::Face(FaceData {
        next_face: None,
        loop_ref: None,
        shell: Some(shell_id),
        subshell: None,
        surface: Some(top_surf),
        sense: Sense::Forward,
        sidedness: Sidedness::Single,
        stored_wireframe: Vec::new(),
    }));
    face_list.push(top_face);

    let mut top_loops = Vec::with_capacity(ring_topos.len());
    for rt in &ring_topos {
        let edges_and_senses: Vec<(usize, Sense)> =
            rt.top_edges.iter().map(|&e| (e, Sense::Forward)).collect();
        let lp = build_coedge_loop(&mut doc, top_face, &edges_and_senses, &mut coedges_by_edge);
        top_loops.push(lp);
    }
    chain_loops(&mut doc, top_face, &top_loops);

    // 2. Bottom Cap Face (`z = 0`, outward normal `-Z`)
    // Looking down `-Z` (from below), CCW around `-Z` is CW in XY!
    // Since outer ring is CCW in XY and hole rings are CW in XY, reversing ring traversal (`(0..m).rev()` with `Sense::Reversed`)
    // makes outer ring CW in XY (= CCW around `-Z`!) and hole rings CCW in XY (= CW around `-Z`!)!
    let bot_surf = doc.push_record(EntityKind::PlaneSurface(PlaneSurfaceData {
        root: [0.0, 0.0, 0.0],
        normal: [0.0, 0.0, -1.0],
        u_dir: [1.0, 0.0, 0.0],
        reverse_v: false,
    }));
    let bot_face = doc.push_record(EntityKind::Face(FaceData {
        next_face: None,
        loop_ref: None,
        shell: Some(shell_id),
        subshell: None,
        surface: Some(bot_surf),
        sense: Sense::Forward,
        sidedness: Sidedness::Single,
        stored_wireframe: Vec::new(),
    }));
    face_list.push(bot_face);

    let mut bot_loops = Vec::with_capacity(ring_topos.len());
    for rt in &ring_topos {
        let edges_and_senses: Vec<(usize, Sense)> = rt
            .bot_edges
            .iter()
            .rev()
            .map(|&e| (e, Sense::Reversed))
            .collect();
        let lp = build_coedge_loop(&mut doc, bot_face, &edges_and_senses, &mut coedges_by_edge);
        bot_loops.push(lp);
    }
    chain_loops(&mut doc, bot_face, &bot_loops);

    // 3. Lateral Vertical Quad Faces for every segment of outer ring AND every hole ring!
    // For any directed segment `P_i -> P_j` where the solid interior lies to the LEFT in XY
    // (which is true for BOTH CCW outer ring AND CW hole rings!):
    // - Outward wall normal is `(dy, -dx, 0) / len` (pointing RIGHT of `P_i -> P_j`!).
    // - Quad loop CCW around outward normal `(dy, -dx, 0)`:
    //   `bot_edge[i]` (`Forward`: `bot_i -> bot_j`)
    //   -> `vert_edge[j]` (`Forward`: `bot_j -> top_j`)
    //   -> `top_edge[i]` (`Reversed`: `top_j -> top_i`)
    //   -> `vert_edge[i]` (`Reversed`: `top_i -> bot_i`)!
    // Notice every single edge in the entire solid now has 1 `Forward` coedge and 1 `Reversed` coedge!!
    for rt in &ring_topos {
        let m = rt.pts_xy.len();
        for i in 0..m {
            let j = (i + 1) % m;
            let [x0, y0] = rt.pts_xy[i];
            let [x1, y1] = rt.pts_xy[j];
            let dx = x1 - x0;
            let dy = y1 - y0;
            let seg_len = (dx * dx + dy * dy).sqrt();
            let u_dir = [dx / seg_len, dy / seg_len, 0.0];
            let out_n = [dy / seg_len, -dx / seg_len, 0.0];

            let side_surf = doc.push_record(EntityKind::PlaneSurface(PlaneSurfaceData {
                root: [x0, y0, 0.0],
                normal: out_n,
                u_dir,
                reverse_v: false,
            }));
            let side_face = doc.push_record(EntityKind::Face(FaceData {
                next_face: None,
                loop_ref: None,
                shell: Some(shell_id),
                subshell: None,
                surface: Some(side_surf),
                sense: Sense::Forward,
                sidedness: Sidedness::Single,
                stored_wireframe: Vec::new(),
            }));
            face_list.push(side_face);

            let quad_coedges = [
                (rt.bot_edges[i], Sense::Forward),
                (rt.vert_edges[j], Sense::Forward),
                (rt.top_edges[i], Sense::Reversed),
                (rt.vert_edges[i], Sense::Reversed),
            ];
            let lp = build_coedge_loop(&mut doc, side_face, &quad_coedges, &mut coedges_by_edge);
            chain_loops(&mut doc, side_face, &[lp]);
            let _ = (&rt.bot_verts, &rt.top_verts);
        }
    }

    // Chain all faces onto `shell` and wire radial partner coedges
    chain_shell_faces(&mut doc, shell_id, &face_list);
    wire_partner_coedges(&mut doc, &coedges_by_edge);

    doc.header.num_records = doc.records.len();
    doc.header.num_entities = 1;
    Ok(doc)
}

/// Builds a closed, watertight ACIS B-rep `AcisDocument` for a circular cylinder with `base_center`,
/// `axis_dir`, `radius`, and `height`.
pub fn build_cylinder(
    base_center: [f64; 3],
    axis_dir: [f64; 3],
    radius: f64,
    height: f64,
) -> Result<AcisDocument, SolidError> {
    if radius <= 1e-12 || !radius.is_finite() || height <= 1e-12 || !height.is_finite() {
        return Err(SolidError::InvalidGeometry(
            "cylinder radius and height must be positive and finite".to_string(),
        ));
    }
    let (u_unit, v_unit, axis_unit) = orthonormal_basis(axis_dir).ok_or_else(|| {
        SolidError::InvalidGeometry("cylinder axis_dir must be non-zero".to_string())
    })?;
    let major = scale3(u_unit, radius);
    let top_center = add3(base_center, scale3(axis_unit, height));

    let mut doc = AcisDocument::new(AcisHeader::default());
    let body_id = doc.push_record(EntityKind::Body(BodyData {
        lump: None,
        wire: None,
        transform: None,
    }));
    let lump_id = doc.push_record(EntityKind::Lump(LumpData {
        next_lump: None,
        shell: None,
        body: Some(body_id),
    }));
    let shell_id = doc.push_record(EntityKind::Shell(ShellData {
        next_shell: None,
        subshell: None,
        face: None,
        wire: None,
        lump: Some(lump_id),
    }));
    if let EntityKind::Body(ref mut b) = doc.records[body_id].kind {
        b.lump = Some(lump_id);
    }
    if let EntityKind::Lump(ref mut l) = doc.records[lump_id].kind {
        l.shell = Some(shell_id);
    }

    // Two seam-anchor vertices at angle `t = 0` on bottom and top circles
    let p_bot = doc.push_record(EntityKind::Point(PointData {
        coords: add3(base_center, major),
    }));
    let v_bot = doc.push_record(EntityKind::Vertex(VertexData {
        coedge_or_edge: None,
        point: Some(p_bot),
    }));

    let p_top = doc.push_record(EntityKind::Point(PointData {
        coords: add3(top_center, major),
    }));
    let v_top = doc.push_record(EntityKind::Vertex(VertexData {
        coedge_or_edge: None,
        point: Some(p_top),
    }));

    // Closed bottom & top circular `EllipseCurve` edges (`0..2π` CCW around `+axis_unit`)
    let c_bot = doc.push_record(EntityKind::EllipseCurve(EllipseCurveData {
        center: base_center,
        normal: axis_unit,
        major_axis: major,
        radius_ratio: 1.0,
        param_range: None,
    }));
    let e_bot = doc.push_record(EntityKind::Edge(EdgeData {
        start_vertex: Some(v_bot),
        start_param: Some(0.0),
        end_vertex: Some(v_bot),
        end_param: Some(TAU),
        coedge: None,
        curve: Some(c_bot),
        sense: Sense::Forward,
    }));
    if let EntityKind::Vertex(ref mut v) = doc.records[v_bot].kind {
        v.coedge_or_edge = Some(e_bot);
    }

    let c_top = doc.push_record(EntityKind::EllipseCurve(EllipseCurveData {
        center: top_center,
        normal: axis_unit,
        major_axis: major,
        radius_ratio: 1.0,
        param_range: None,
    }));
    let e_top = doc.push_record(EntityKind::Edge(EdgeData {
        start_vertex: Some(v_top),
        start_param: Some(0.0),
        end_vertex: Some(v_top),
        end_param: Some(TAU),
        coedge: None,
        curve: Some(c_top),
        sense: Sense::Forward,
    }));
    if let EntityKind::Vertex(ref mut v) = doc.records[v_top].kind {
        v.coedge_or_edge = Some(e_top);
    }

    let mut coedges_by_edge: HashMap<usize, Vec<usize>> = HashMap::new();

    // 1. Cylindrical Lateral Face (`ConeSurface` with `cos_angle = 1.0, sin_angle = 0.0`)
    let lat_surf = doc.push_record(EntityKind::ConeSurface(ConeSurfaceData {
        root: base_center,
        axis: axis_unit,
        major_axis: major,
        radius_ratio: 1.0,
        cos_angle: 1.0,
        sin_angle: 0.0,
        u_scale: 1.0,
        reverse_v: false,
    }));
    let lat_face = doc.push_record(EntityKind::Face(FaceData {
        next_face: None,
        loop_ref: None,
        shell: Some(shell_id),
        subshell: None,
        surface: Some(lat_surf),
        sense: Sense::Forward,
        sidedness: Sidedness::Single,
        stored_wireframe: Vec::new(),
    }));
    let lp_lat_bot = build_coedge_loop(
        &mut doc,
        lat_face,
        &[(e_bot, Sense::Forward)],
        &mut coedges_by_edge,
    );
    let lp_lat_top = build_coedge_loop(
        &mut doc,
        lat_face,
        &[(e_top, Sense::Reversed)],
        &mut coedges_by_edge,
    );
    chain_loops(&mut doc, lat_face, &[lp_lat_bot, lp_lat_top]);

    // 2. Top Planar Cap (`outward normal = +axis_unit`, `e_top` traversed `Forward`)
    let top_surf = doc.push_record(EntityKind::PlaneSurface(PlaneSurfaceData {
        root: top_center,
        normal: axis_unit,
        u_dir: u_unit,
        reverse_v: false,
    }));
    let top_face = doc.push_record(EntityKind::Face(FaceData {
        next_face: None,
        loop_ref: None,
        shell: Some(shell_id),
        subshell: None,
        surface: Some(top_surf),
        sense: Sense::Forward,
        sidedness: Sidedness::Single,
        stored_wireframe: Vec::new(),
    }));
    let lp_top = build_coedge_loop(
        &mut doc,
        top_face,
        &[(e_top, Sense::Forward)],
        &mut coedges_by_edge,
    );
    chain_loops(&mut doc, top_face, &[lp_top]);

    // 3. Bottom Planar Cap (`outward normal = -axis_unit`, `e_bot` traversed `Reversed`)
    let bot_surf = doc.push_record(EntityKind::PlaneSurface(PlaneSurfaceData {
        root: base_center,
        normal: scale3(axis_unit, -1.0),
        u_dir: v_unit,
        reverse_v: false,
    }));
    let bot_face = doc.push_record(EntityKind::Face(FaceData {
        next_face: None,
        loop_ref: None,
        shell: Some(shell_id),
        subshell: None,
        surface: Some(bot_surf),
        sense: Sense::Forward,
        sidedness: Sidedness::Single,
        stored_wireframe: Vec::new(),
    }));
    let lp_bot = build_coedge_loop(
        &mut doc,
        bot_face,
        &[(e_bot, Sense::Reversed)],
        &mut coedges_by_edge,
    );
    chain_loops(&mut doc, bot_face, &[lp_bot]);

    chain_shell_faces(&mut doc, shell_id, &[lat_face, top_face, bot_face]);
    wire_partner_coedges(&mut doc, &coedges_by_edge);

    doc.header.num_records = doc.records.len();
    doc.header.num_entities = 1;
    Ok(doc)
}

fn sanitize_2d_ring(pts: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let mut out: Vec<[f64; 2]> = Vec::with_capacity(pts.len());
    for &p in pts {
        if out.last().map_or(true, |&last| dist2(last, p) > 1e-10) {
            out.push(p);
        }
    }
    while out.len() > 1 && dist2(out[0], *out.last().unwrap()) <= 1e-10 {
        out.pop();
    }
    out
}

fn build_coedge_loop(
    doc: &mut AcisDocument,
    face_id: usize,
    edges_and_senses: &[(usize, Sense)],
    coedges_by_edge: &mut HashMap<usize, Vec<usize>>,
) -> usize {
    let loop_id = doc.push_record(EntityKind::Loop(LoopData {
        next_loop: None,
        coedge: None,
        face: Some(face_id),
    }));

    let m = edges_and_senses.len();
    let mut cids = Vec::with_capacity(m);
    for &(eid, sense) in edges_and_senses {
        let cid = doc.push_record(EntityKind::Coedge(CoedgeData {
            next_coedge: None,
            prev_coedge: None,
            partner_coedge: None,
            edge: Some(eid),
            sense,
            owner_loop_or_wire: Some(loop_id),
            pcurve: None,
        }));
        coedges_by_edge.entry(eid).or_default().push(cid);
        cids.push(cid);
    }

    for i in 0..m {
        let next_c = cids[(i + 1) % m];
        let prev_c = cids[(i + m - 1) % m];
        if let EntityKind::Coedge(ref mut ce) = doc.records[cids[i]].kind {
            ce.next_coedge = Some(next_c);
            ce.prev_coedge = Some(prev_c);
        }
    }

    if let EntityKind::Loop(ref mut lp) = doc.records[loop_id].kind {
        lp.coedge = cids.first().copied();
    }
    loop_id
}

fn chain_loops(doc: &mut AcisDocument, face_id: usize, loop_ids: &[usize]) {
    if loop_ids.is_empty() {
        return;
    }
    if let EntityKind::Face(ref mut f) = doc.records[face_id].kind {
        f.loop_ref = Some(loop_ids[0]);
    }
    for w in loop_ids.windows(2) {
        if let EntityKind::Loop(ref mut lp) = doc.records[w[0]].kind {
            lp.next_loop = Some(w[1]);
        }
    }
}

fn chain_shell_faces(doc: &mut AcisDocument, shell_id: usize, face_ids: &[usize]) {
    if face_ids.is_empty() {
        return;
    }
    if let EntityKind::Shell(ref mut s) = doc.records[shell_id].kind {
        s.face = Some(face_ids[0]);
    }
    for w in face_ids.windows(2) {
        if let EntityKind::Face(ref mut f) = doc.records[w[0]].kind {
            f.next_face = Some(w[1]);
        }
    }
}

fn wire_partner_coedges(doc: &mut AcisDocument, coedges_by_edge: &HashMap<usize, Vec<usize>>) {
    for (&eid, cids) in coedges_by_edge {
        if let Some(&first_c) = cids.first() {
            if let EntityKind::Edge(ref mut ed) = doc.records[eid].kind {
                ed.coedge = Some(first_c);
            }
        }
        let k = cids.len();
        if k >= 2 {
            for i in 0..k {
                let partner = cids[(i + 1) % k];
                if let EntityKind::Coedge(ref mut ce) = doc.records[cids[i]].kind {
                    ce.partner_coedge = Some(partner);
                }
            }
        }
    }
}

fn fmt_ptr(r: RecordRef) -> String {
    match r {
        Some(idx) => format!("${idx}"),
        None => "$-1".to_string(),
    }
}

fn fmt_f64(v: f64) -> String {
    let clean = if v.abs() < 1e-18 { 0.0 } else { v };
    let s = format!("{clean}");
    if !s.contains('.') && !s.contains('e') && !s.contains('E') {
        format!("{s}.0")
    } else {
        s
    }
}

fn fmt_vec3(v: [f64; 3]) -> String {
    format!("{} {} {}", fmt_f64(v[0]), fmt_f64(v[1]), fmt_f64(v[2]))
}

fn closure_str(c: ParamClosure) -> &'static str {
    match c {
        ParamClosure::Open => "open",
        ParamClosure::Closed => "closed",
        ParamClosure::Periodic => "periodic",
    }
}

fn singularity_str(s: PoleSingularity) -> &'static str {
    match s {
        PoleSingularity::None => "none",
        PoleSingularity::Low => "low",
        PoleSingularity::High => "high",
        PoleSingularity::Both => "both",
    }
}

/// Writes `doc` as clean, valid ACIS **SAT v700** plain text, preserving any `UnknownRecord` slots intact.
pub fn write_sat(doc: &AcisDocument) -> Result<(String, FileReport), SolidError> {
    let mut out = String::with_capacity(doc.records.len() * 96 + 256);
    let num_bodies = doc.body_ids().len().max(1);
    let num_records = doc.records.len();

    // Header Line 1: `700 <num_records> <num_bodies> 0`
    writeln!(out, "700 {num_records} {num_bodies} 0")
        .map_err(|e| SolidError::Serialization(e.to_string()))?;

    // Header Line 2: `@len product_id @len ACIS 7.0 @len date`
    let prod = if doc.header.product_id.is_empty() {
        "nimer-cad-solids"
    } else {
        &doc.header.product_id
    };
    let ver_str = "ACIS 7.0";
    let date_str = if doc.header.date.is_empty() {
        "Sun Dec 28 00:00:00 2026"
    } else {
        &doc.header.date
    };
    writeln!(
        out,
        "@{} {} @{} {} @{} {}",
        prod.chars().count(),
        prod,
        ver_str.chars().count(),
        ver_str,
        date_str.chars().count(),
        date_str
    )
    .map_err(|e| SolidError::Serialization(e.to_string()))?;

    // Header Line 3: `<mm_per_unit> <resabs> <resnor>`
    writeln!(
        out,
        "{} {} {}",
        fmt_f64(doc.header.mm_per_unit),
        fmt_f64(doc.header.resabs),
        fmt_f64(doc.header.resnor)
    )
    .map_err(|e| SolidError::Serialization(e.to_string()))?;

    let mut report = FileReport::new("sat", "700", "write");

    for rec in &doc.records {
        let id = rec.id;
        let att = fmt_ptr(rec.attrib);

        match &rec.kind {
            EntityKind::Body(b) => {
                report.counts.understood += 1;
                writeln!(
                    out,
                    "-{id} body {att} {} {} {} #",
                    fmt_ptr(b.lump),
                    fmt_ptr(b.wire),
                    fmt_ptr(b.transform)
                )
            }
            EntityKind::Lump(l) => {
                report.counts.understood += 1;
                writeln!(
                    out,
                    "-{id} lump {att} {} {} {} #",
                    fmt_ptr(l.next_lump),
                    fmt_ptr(l.shell),
                    fmt_ptr(l.body)
                )
            }
            EntityKind::Shell(s) => {
                report.counts.understood += 1;
                writeln!(
                    out,
                    "-{id} shell {att} {} {} {} {} {} #",
                    fmt_ptr(s.next_shell),
                    fmt_ptr(s.subshell),
                    fmt_ptr(s.face),
                    fmt_ptr(s.wire),
                    fmt_ptr(s.lump)
                )
            }
            EntityKind::Subshell(ss) => {
                report.counts.understood += 1;
                writeln!(
                    out,
                    "-{id} subshell {att} {} {} {} {} #",
                    fmt_ptr(ss.parent),
                    fmt_ptr(ss.next_subshell),
                    fmt_ptr(ss.child_subshell),
                    fmt_ptr(ss.face)
                )
            }
            EntityKind::Face(f) => {
                report.counts.understood += 1;
                writeln!(
                    out,
                    "-{id} face {att} {} {} {} {} {} {} {} #",
                    fmt_ptr(f.next_face),
                    fmt_ptr(f.loop_ref),
                    fmt_ptr(f.shell),
                    fmt_ptr(f.subshell),
                    fmt_ptr(f.surface),
                    f.sense.as_sat_str(),
                    f.sidedness.as_sat_str()
                )
            }
            EntityKind::Wire(w) => {
                report.counts.understood += 1;
                writeln!(
                    out,
                    "-{id} wire {att} {} {} {} #",
                    fmt_ptr(w.next_wire),
                    fmt_ptr(w.coedge),
                    fmt_ptr(w.owner)
                )
            }
            EntityKind::Loop(lp) => {
                report.counts.understood += 1;
                writeln!(
                    out,
                    "-{id} loop {att} {} {} {} #",
                    fmt_ptr(lp.next_loop),
                    fmt_ptr(lp.coedge),
                    fmt_ptr(lp.face)
                )
            }
            EntityKind::Coedge(ce) => {
                report.counts.understood += 1;
                writeln!(
                    out,
                    "-{id} coedge {att} {} {} {} {} {} {} {} #",
                    fmt_ptr(ce.next_coedge),
                    fmt_ptr(ce.prev_coedge),
                    fmt_ptr(ce.partner_coedge),
                    fmt_ptr(ce.edge),
                    ce.sense.as_sat_str(),
                    fmt_ptr(ce.owner_loop_or_wire),
                    fmt_ptr(ce.pcurve)
                )
            }
            EntityKind::Edge(ed) => {
                report.counts.understood += 1;
                let sp = fmt_f64(ed.start_param.unwrap_or(0.0));
                let ep = fmt_f64(ed.end_param.unwrap_or(1.0));
                writeln!(
                    out,
                    "-{id} edge {att} {} {sp} {} {ep} {} {} {} #",
                    fmt_ptr(ed.start_vertex),
                    fmt_ptr(ed.end_vertex),
                    fmt_ptr(ed.coedge),
                    fmt_ptr(ed.curve),
                    ed.sense.as_sat_str()
                )
            }
            EntityKind::Vertex(v) => {
                report.counts.understood += 1;
                writeln!(
                    out,
                    "-{id} vertex {att} {} {} #",
                    fmt_ptr(v.coedge_or_edge),
                    fmt_ptr(v.point)
                )
            }
            EntityKind::Transform(t) => {
                report.counts.understood += 1;
                let a = &t.affine;
                writeln!(
                    out,
                    "-{id} transform {att} {} {} {} {} {} {} {} {} #",
                    fmt_vec3(a.matrix[0]),
                    fmt_vec3(a.matrix[1]),
                    fmt_vec3(a.matrix[2]),
                    fmt_vec3(a.translation),
                    fmt_f64(a.scale),
                    if a.rotate { "rotate" } else { "no_rotate" },
                    if a.reflect { "reflect" } else { "no_reflect" },
                    if a.shear { "shear" } else { "no_shear" },
                )
            }
            EntityKind::Point(p) => {
                report.counts.understood += 1;
                writeln!(out, "-{id} point {att} {} #", fmt_vec3(p.coords))
            }
            EntityKind::StraightCurve(c) => {
                report.counts.understood += 1;
                writeln!(
                    out,
                    "-{id} straight-curve {att} {} {} I I #",
                    fmt_vec3(c.root),
                    fmt_vec3(c.dir)
                )
            }
            EntityKind::EllipseCurve(e) => {
                report.counts.understood += 1;
                writeln!(
                    out,
                    "-{id} ellipse-curve {att} {} {} {} {} I I #",
                    fmt_vec3(e.center),
                    fmt_vec3(e.normal),
                    fmt_vec3(e.major_axis),
                    fmt_f64(e.radius_ratio)
                )
            }
            EntityKind::PlaneSurface(p) => {
                report.counts.understood += 1;
                writeln!(
                    out,
                    "-{id} plane-surface {att} {} {} {} {} I I I I #",
                    fmt_vec3(p.root),
                    fmt_vec3(p.normal),
                    fmt_vec3(p.u_dir),
                    if p.reverse_v {
                        "reverse_v"
                    } else {
                        "forward_v"
                    }
                )
            }
            EntityKind::ConeSurface(c) => {
                report.counts.understood += 1;
                writeln!(
                    out,
                    "-{id} cone-surface {att} {} {} {} {} I I {} {} {} {} I I I I #",
                    fmt_vec3(c.root),
                    fmt_vec3(c.axis),
                    fmt_vec3(c.major_axis),
                    fmt_f64(c.radius_ratio),
                    fmt_f64(c.cos_angle),
                    fmt_f64(c.sin_angle),
                    fmt_f64(c.u_scale),
                    if c.reverse_v {
                        "reverse_v"
                    } else {
                        "forward_v"
                    }
                )
            }
            EntityKind::SphereSurface(s) => {
                report.counts.understood += 1;
                writeln!(
                    out,
                    "-{id} sphere-surface {att} {} {} I I {} {} {} I I I I #",
                    fmt_vec3(s.center),
                    fmt_f64(s.radius),
                    fmt_vec3(s.uv_oridir),
                    fmt_vec3(s.pole_dir),
                    if s.reverse_v {
                        "reverse_v"
                    } else {
                        "forward_v"
                    }
                )
            }
            EntityKind::TorusSurface(t) => {
                report.counts.understood += 1;
                writeln!(
                    out,
                    "-{id} torus-surface {att} {} {} {} {} I I {} {} I I I I #",
                    fmt_vec3(t.center),
                    fmt_vec3(t.normal),
                    fmt_f64(t.major_radius),
                    fmt_f64(t.minor_radius),
                    fmt_vec3(t.uv_oridir),
                    if t.reverse_v {
                        "reverse_v"
                    } else {
                        "forward_v"
                    }
                )
            }
            EntityKind::SplineSurface(sp) => {
                report.counts.understood += 1;
                write!(
                    out,
                    "-{id} spline-surface {att} {} {{ {} full {} {} {} {} {} {} {} {} {}",
                    sp.sense.as_sat_str(),
                    sp.subtype,
                    sp.degree_u,
                    sp.degree_v,
                    if sp.rational_u {
                        "rational"
                    } else {
                        "nonrational"
                    },
                    if sp.rational_v {
                        "rational"
                    } else {
                        "nonrational"
                    },
                    closure_str(sp.closure_u),
                    closure_str(sp.closure_v),
                    singularity_str(sp.singularity_u),
                    singularity_str(sp.singularity_v),
                    sp.knot_mults_u.len()
                )
                .map_err(|e| SolidError::Serialization(e.to_string()))?;
                for &(kv, km) in &sp.knot_mults_u {
                    write!(out, " {} {km}", fmt_f64(kv))
                        .map_err(|e| SolidError::Serialization(e.to_string()))?;
                }
                write!(out, " {}", sp.knot_mults_v.len())
                    .map_err(|e| SolidError::Serialization(e.to_string()))?;
                for &(kv, km) in &sp.knot_mults_v {
                    write!(out, " {} {km}", fmt_f64(kv))
                        .map_err(|e| SolidError::Serialization(e.to_string()))?;
                }
                let nu = sp.poles.len();
                let nv = sp.poles.first().map(|r| r.len()).unwrap_or(0);
                let has_w = sp.rational_u || sp.rational_v;
                for iv in 0..nv {
                    for iu in 0..nu {
                        write!(out, " {}", fmt_vec3(sp.poles[iu][iv]))
                            .map_err(|e| SolidError::Serialization(e.to_string()))?;
                        if has_w {
                            let w = sp
                                .weights
                                .as_ref()
                                .and_then(|ws| ws.get(iu))
                                .and_then(|r| r.get(iv))
                                .copied()
                                .unwrap_or(1.0);
                            write!(out, " {}", fmt_f64(w))
                                .map_err(|e| SolidError::Serialization(e.to_string()))?;
                        }
                    }
                }
                writeln!(out, " {} }} I I I I #", fmt_f64(sp.fit_tol))
            }
            EntityKind::IntcurveCurve(ic) => {
                report.counts.understood += 1;
                write!(
                    out,
                    "-{id} intcurve-curve {att} {} {{ {} full {} {} {} {}",
                    ic.sense.as_sat_str(),
                    ic.subtype,
                    ic.degree,
                    if ic.rational {
                        "rational"
                    } else {
                        "nonrational"
                    },
                    closure_str(ic.closure),
                    ic.knot_mults.len()
                )
                .map_err(|e| SolidError::Serialization(e.to_string()))?;
                for &(kv, km) in &ic.knot_mults {
                    write!(out, " {} {km}", fmt_f64(kv))
                        .map_err(|e| SolidError::Serialization(e.to_string()))?;
                }
                for (pi, &p) in ic.poles.iter().enumerate() {
                    write!(out, " {}", fmt_vec3(p))
                        .map_err(|e| SolidError::Serialization(e.to_string()))?;
                    if ic.rational {
                        let w = ic
                            .weights
                            .as_ref()
                            .and_then(|ws| ws.get(pi))
                            .copied()
                            .unwrap_or(1.0);
                        write!(out, " {}", fmt_f64(w))
                            .map_err(|e| SolidError::Serialization(e.to_string()))?;
                    }
                }
                writeln!(
                    out,
                    " {} {} {} }} I I #",
                    fmt_ptr(ic.surface1),
                    fmt_ptr(ic.surface2),
                    fmt_f64(ic.fit_tol)
                )
            }
            EntityKind::Pcurve(pc) => {
                report.counts.understood += 1;
                if pc.poles_uv.is_empty() {
                    writeln!(
                        out,
                        "-{id} pcurve {att} {} {} {} {} #",
                        pc.sense.as_sat_str(),
                        fmt_ptr(pc.surface),
                        fmt_f64(pc.offset_uv[0]),
                        fmt_f64(pc.offset_uv[1])
                    )
                } else {
                    write!(
                        out,
                        "-{id} pcurve {att} {} {{ {} full {} {} {} {}",
                        pc.sense.as_sat_str(),
                        pc.subtype,
                        pc.degree,
                        if pc.rational {
                            "rational"
                        } else {
                            "nonrational"
                        },
                        closure_str(pc.closure),
                        pc.knot_mults.len()
                    )
                    .map_err(|e| SolidError::Serialization(e.to_string()))?;
                    for &(kv, km) in &pc.knot_mults {
                        write!(out, " {} {km}", fmt_f64(kv))
                            .map_err(|e| SolidError::Serialization(e.to_string()))?;
                    }
                    for (pi, &uv) in pc.poles_uv.iter().enumerate() {
                        write!(out, " {} {}", fmt_f64(uv[0]), fmt_f64(uv[1]))
                            .map_err(|e| SolidError::Serialization(e.to_string()))?;
                        if pc.rational {
                            let w = pc
                                .weights
                                .as_ref()
                                .and_then(|ws| ws.get(pi))
                                .copied()
                                .unwrap_or(1.0);
                            write!(out, " {}", fmt_f64(w))
                                .map_err(|e| SolidError::Serialization(e.to_string()))?;
                        }
                    }
                    writeln!(
                        out,
                        " }} {} {} {} #",
                        fmt_ptr(pc.surface),
                        fmt_f64(pc.offset_uv[0]),
                        fmt_f64(pc.offset_uv[1])
                    )
                }
            }
            EntityKind::Unknown(u) => {
                report.counts.kept_opaque += 1;
                report.items.push(ReportItem {
                    status: ReportStatus::KeptOpaque,
                    handle: format!("${id}"),
                    entity_type: u.type_name.clone(),
                    sheet: None,
                    message_he: format!(
                        "רשומה לא מוכרת ${id} ({}) נכתבה בחזרה ללא שינוי",
                        u.type_name
                    ),
                    message_en: format!(
                        "Opaque record ${id} ({}) written back verbatim",
                        u.type_name
                    ),
                });
                write!(out, "-{id} {} {att}", u.type_name)
                    .map_err(|e| SolidError::Serialization(e.to_string()))?;
                for tok in &u.raw_tokens {
                    write_sat_token(&mut out, tok)?;
                }
                writeln!(out, " #")
            }
        }
        .map_err(|e| SolidError::Serialization(e.to_string()))?;
    }

    writeln!(out, "End-of-ACIS-data").map_err(|e| SolidError::Serialization(e.to_string()))?;
    Ok((out, report))
}

fn write_sat_token(out: &mut String, tok: &RecordToken) -> Result<(), SolidError> {
    match tok {
        RecordToken::Ident(s) => write!(out, " {s}"),
        RecordToken::StringLit(s) => write!(out, " @{} {s}", s.chars().count()),
        RecordToken::Int(v) => write!(out, " {v}"),
        RecordToken::Float(v) => write!(out, " {}", fmt_f64(*v)),
        RecordToken::Pointer(p) => write!(out, " ${p}"),
        RecordToken::Bool(b) => write!(out, " {}", if *b { "T" } else { "F" }),
        RecordToken::BraceOpen => write!(out, " {{"),
        RecordToken::BraceClose => write!(out, " }}"),
        RecordToken::Position(v) | RecordToken::Vector(v) => write!(out, " {}", fmt_vec3(*v)),
    }
    .map_err(|e| SolidError::Serialization(e.to_string()))
}

struct SabWriter {
    buf: Vec<u8>,
    ident_map: HashMap<String, u16>,
}

impl SabWriter {
    fn new(cap: usize) -> Self {
        Self {
            buf: Vec::with_capacity(cap),
            ident_map: HashMap::new(),
        }
    }

    fn push_u8(&mut self, b: u8) {
        self.buf.push(b);
    }

    fn push_u16(&mut self, v: u16) {
        self.buf.extend_from_slice(&v.to_le_bytes());
    }

    fn push_i32(&mut self, v: i32) {
        self.buf.extend_from_slice(&v.to_le_bytes());
    }

    fn push_u32(&mut self, v: u32) {
        self.buf.extend_from_slice(&v.to_le_bytes());
    }

    fn push_f64(&mut self, v: f64) {
        self.buf.extend_from_slice(&v.to_le_bytes());
    }

    fn tag_str_u8(&mut self, s: &str) {
        let bytes = s.as_bytes();
        if bytes.len() <= 255 {
            self.push_u8(TAG_UTF8_U8);
            self.push_u8(bytes.len() as u8);
            self.buf.extend_from_slice(bytes);
        } else {
            self.push_u8(TAG_UTF8_U16);
            self.push_u16(bytes.len().min(u16::MAX as usize) as u16);
            self.buf
                .extend_from_slice(&bytes[..bytes.len().min(u16::MAX as usize)]);
        }
    }

    fn tag_ident(&mut self, name: &str) {
        if let Some(&idx) = self.ident_map.get(name) {
            self.push_u8(TAG_SHORT_IDENT);
            self.push_u16(idx);
        } else {
            let bytes = name.as_bytes();
            let len = bytes.len().min(255);
            self.push_u8(TAG_IDENT);
            self.push_u8(len as u8);
            self.buf.extend_from_slice(&bytes[..len]);
            let next_idx = self.ident_map.len() as u16;
            self.ident_map.insert(name.to_string(), next_idx);
        }
    }

    fn tag_ptr(&mut self, r: RecordRef) {
        self.push_u8(TAG_POINTER);
        match r {
            Some(idx) => self.push_i32(idx as i32),
            None => self.push_i32(-1),
        }
    }

    fn tag_long(&mut self, v: i32) {
        self.push_u8(TAG_LONG);
        self.push_i32(v);
    }

    fn tag_double(&mut self, v: f64) {
        self.push_u8(TAG_DOUBLE);
        self.push_f64(v);
    }

    fn tag_bool(&mut self, b: bool) {
        self.push_u8(if b { TAG_TRUE } else { TAG_FALSE });
    }

    fn tag_sense(&mut self, s: Sense) {
        self.tag_bool(s == Sense::Forward);
    }

    fn tag_pos(&mut self, p: [f64; 3]) {
        self.push_u8(TAG_POSITION);
        self.push_f64(p[0]);
        self.push_f64(p[1]);
        self.push_f64(p[2]);
    }

    fn tag_vec(&mut self, v: [f64; 3]) {
        self.push_u8(TAG_VECTOR_3D);
        self.push_f64(v[0]);
        self.push_f64(v[1]);
        self.push_f64(v[2]);
    }

    fn tag_end(&mut self) {
        self.push_u8(TAG_RECORD_END);
    }
}

/// Writes `doc` as clean, valid binary **SAB v21800** (`ACIS BinaryFile`), preserving `UnknownRecord`s intact.
pub fn write_sab(doc: &AcisDocument) -> Result<(Vec<u8>, FileReport), SolidError> {
    let mut w = SabWriter::new(doc.records.len() * 64 + 128);
    w.buf.extend_from_slice(SAB_MAGIC_ACIS);

    let version: u32 = 21800;
    let num_records = doc.records.len() as u32;
    let num_bodies = doc.body_ids().len().max(1) as u32;

    w.push_u32(version);
    w.push_u32(num_records);
    w.push_u32(num_bodies);
    w.push_u32(0);

    let prod = if doc.header.product_id.is_empty() {
        "nimer-cad-solids"
    } else {
        &doc.header.product_id
    };
    let ver_str = "ACIS 218.0";
    let date_str = if doc.header.date.is_empty() {
        "Sun Dec 28 00:00:00 2026"
    } else {
        &doc.header.date
    };

    w.tag_str_u8(prod);
    w.tag_str_u8(ver_str);
    w.tag_str_u8(date_str);

    w.tag_double(doc.header.mm_per_unit);
    w.tag_double(doc.header.resabs);
    w.tag_double(doc.header.resnor);

    let mut report = FileReport::new("sab", "21800", "write");

    for rec in &doc.records {
        let id = rec.id;
        w.tag_ident(rec.kind.type_name());
        w.tag_ptr(rec.attrib);
        // v21800 entity history tag (`-1` when unset), omitted only for `Unknown` records whose raw tokens carry their own tail
        if !matches!(rec.kind, EntityKind::Unknown(_)) {
            w.tag_long(rec.entity_tag.unwrap_or(-1) as i32);
        }

        match &rec.kind {
            EntityKind::Body(b) => {
                report.counts.understood += 1;
                w.tag_ptr(b.lump);
                w.tag_ptr(b.wire);
                w.tag_ptr(b.transform);
            }
            EntityKind::Lump(l) => {
                report.counts.understood += 1;
                w.tag_ptr(l.next_lump);
                w.tag_ptr(l.shell);
                w.tag_ptr(l.body);
            }
            EntityKind::Shell(s) => {
                report.counts.understood += 1;
                w.tag_ptr(s.next_shell);
                w.tag_ptr(s.subshell);
                w.tag_ptr(s.face);
                w.tag_ptr(s.wire);
                w.tag_ptr(s.lump);
            }
            EntityKind::Subshell(ss) => {
                report.counts.understood += 1;
                w.tag_ptr(ss.parent);
                w.tag_ptr(ss.next_subshell);
                w.tag_ptr(ss.child_subshell);
                w.tag_ptr(ss.face);
            }
            EntityKind::Face(f) => {
                report.counts.understood += 1;
                w.tag_ptr(f.next_face);
                w.tag_ptr(f.loop_ref);
                w.tag_ptr(f.shell);
                w.tag_ptr(f.subshell);
                w.tag_ptr(f.surface);
                w.tag_sense(f.sense);
                w.tag_bool(f.sidedness == Sidedness::Double);
            }
            EntityKind::Wire(wr) => {
                report.counts.understood += 1;
                w.tag_ptr(wr.next_wire);
                w.tag_ptr(wr.coedge);
                w.tag_ptr(wr.owner);
            }
            EntityKind::Loop(lp) => {
                report.counts.understood += 1;
                w.tag_ptr(lp.next_loop);
                w.tag_ptr(lp.coedge);
                w.tag_ptr(lp.face);
            }
            EntityKind::Coedge(ce) => {
                report.counts.understood += 1;
                w.tag_ptr(ce.next_coedge);
                w.tag_ptr(ce.prev_coedge);
                w.tag_ptr(ce.partner_coedge);
                w.tag_ptr(ce.edge);
                w.tag_sense(ce.sense);
                w.tag_ptr(ce.owner_loop_or_wire);
                w.tag_ptr(ce.pcurve);
            }
            EntityKind::Edge(ed) => {
                report.counts.understood += 1;
                w.tag_ptr(ed.start_vertex);
                w.tag_double(ed.start_param.unwrap_or(0.0));
                w.tag_ptr(ed.end_vertex);
                w.tag_double(ed.end_param.unwrap_or(1.0));
                w.tag_ptr(ed.coedge);
                w.tag_ptr(ed.curve);
                w.tag_sense(ed.sense);
            }
            EntityKind::Vertex(v) => {
                report.counts.understood += 1;
                w.tag_ptr(v.coedge_or_edge);
                w.tag_ptr(v.point);
            }
            EntityKind::Transform(t) => {
                report.counts.understood += 1;
                let a = &t.affine;
                w.tag_vec(a.matrix[0]);
                w.tag_vec(a.matrix[1]);
                w.tag_vec(a.matrix[2]);
                w.tag_vec(a.translation);
                w.tag_double(a.scale);
                w.tag_bool(a.rotate);
                w.tag_bool(a.reflect);
                w.tag_bool(a.shear);
            }
            EntityKind::Point(p) => {
                report.counts.understood += 1;
                w.tag_pos(p.coords);
            }
            EntityKind::StraightCurve(c) => {
                report.counts.understood += 1;
                w.tag_pos(c.root);
                w.tag_vec(c.dir);
                w.tag_str_u8("I");
                w.tag_str_u8("I");
            }
            EntityKind::EllipseCurve(e) => {
                report.counts.understood += 1;
                w.tag_pos(e.center);
                w.tag_vec(e.normal);
                w.tag_vec(e.major_axis);
                w.tag_double(e.radius_ratio);
                w.tag_str_u8("I");
                w.tag_str_u8("I");
            }
            EntityKind::PlaneSurface(p) => {
                report.counts.understood += 1;
                w.tag_pos(p.root);
                w.tag_vec(p.normal);
                w.tag_vec(p.u_dir);
                w.tag_bool(p.reverse_v);
            }
            EntityKind::ConeSurface(c) => {
                report.counts.understood += 1;
                w.tag_pos(c.root);
                w.tag_vec(c.axis);
                w.tag_vec(c.major_axis);
                w.tag_double(c.radius_ratio);
                w.tag_str_u8("I");
                w.tag_str_u8("I");
                w.tag_double(c.cos_angle);
                w.tag_double(c.sin_angle);
                w.tag_double(c.u_scale);
                w.tag_bool(c.reverse_v);
            }
            EntityKind::SphereSurface(s) => {
                report.counts.understood += 1;
                w.tag_pos(s.center);
                w.tag_double(s.radius);
                w.tag_str_u8("I");
                w.tag_str_u8("I");
                w.tag_vec(s.uv_oridir);
                w.tag_vec(s.pole_dir);
                w.tag_bool(s.reverse_v);
            }
            EntityKind::TorusSurface(t) => {
                report.counts.understood += 1;
                w.tag_pos(t.center);
                w.tag_vec(t.normal);
                w.tag_double(t.major_radius);
                w.tag_double(t.minor_radius);
                w.tag_str_u8("I");
                w.tag_str_u8("I");
                w.tag_vec(t.uv_oridir);
                w.tag_bool(t.reverse_v);
            }
            EntityKind::SplineSurface(sp) => {
                report.counts.understood += 1;
                w.tag_sense(sp.sense);
                w.push_u8(TAG_SUBTYPE_OPEN);
                w.tag_ident(&sp.subtype);
                w.tag_str_u8("full");
                w.tag_long(sp.degree_u as i32);
                w.tag_long(sp.degree_v as i32);
                w.tag_bool(sp.rational_u);
                w.tag_bool(sp.rational_v);
                w.tag_str_u8(closure_str(sp.closure_u));
                w.tag_str_u8(closure_str(sp.closure_v));
                w.tag_str_u8(singularity_str(sp.singularity_u));
                w.tag_str_u8(singularity_str(sp.singularity_v));
                w.tag_long(sp.knot_mults_u.len() as i32);
                for &(kv, km) in &sp.knot_mults_u {
                    w.tag_double(kv);
                    w.tag_long(km as i32);
                }
                w.tag_long(sp.knot_mults_v.len() as i32);
                for &(kv, km) in &sp.knot_mults_v {
                    w.tag_double(kv);
                    w.tag_long(km as i32);
                }
                let nu = sp.poles.len();
                let nv = sp.poles.first().map(|r| r.len()).unwrap_or(0);
                let has_w = sp.rational_u || sp.rational_v;
                for iv in 0..nv {
                    for iu in 0..nu {
                        w.tag_pos(sp.poles[iu][iv]);
                        if has_w {
                            let weight = sp
                                .weights
                                .as_ref()
                                .and_then(|ws| ws.get(iu))
                                .and_then(|r| r.get(iv))
                                .copied()
                                .unwrap_or(1.0);
                            w.tag_double(weight);
                        }
                    }
                }
                w.tag_double(sp.fit_tol);
                w.push_u8(TAG_SUBTYPE_CLOSE);
            }
            EntityKind::IntcurveCurve(ic) => {
                report.counts.understood += 1;
                w.tag_sense(ic.sense);
                w.push_u8(TAG_SUBTYPE_OPEN);
                w.tag_ident(&ic.subtype);
                w.tag_str_u8("full");
                w.tag_long(ic.degree as i32);
                w.tag_bool(ic.rational);
                w.tag_str_u8(closure_str(ic.closure));
                w.tag_long(ic.knot_mults.len() as i32);
                for &(kv, km) in &ic.knot_mults {
                    w.tag_double(kv);
                    w.tag_long(km as i32);
                }
                for (pi, &p) in ic.poles.iter().enumerate() {
                    w.tag_pos(p);
                    if ic.rational {
                        let weight = ic
                            .weights
                            .as_ref()
                            .and_then(|ws| ws.get(pi))
                            .copied()
                            .unwrap_or(1.0);
                        w.tag_double(weight);
                    }
                }
                w.tag_ptr(ic.surface1);
                w.tag_ptr(ic.surface2);
                w.tag_double(ic.fit_tol);
                w.push_u8(TAG_SUBTYPE_CLOSE);
            }
            EntityKind::Pcurve(pc) => {
                report.counts.understood += 1;
                w.tag_sense(pc.sense);
                if !pc.poles_uv.is_empty() {
                    w.push_u8(TAG_SUBTYPE_OPEN);
                    w.tag_ident(&pc.subtype);
                    w.tag_str_u8("full");
                    w.tag_long(pc.degree as i32);
                    w.tag_bool(pc.rational);
                    w.tag_str_u8(closure_str(pc.closure));
                    w.tag_long(pc.knot_mults.len() as i32);
                    for &(kv, km) in &pc.knot_mults {
                        w.tag_double(kv);
                        w.tag_long(km as i32);
                    }
                    for (pi, &uv) in pc.poles_uv.iter().enumerate() {
                        w.tag_double(uv[0]);
                        w.tag_double(uv[1]);
                        if pc.rational {
                            let weight = pc
                                .weights
                                .as_ref()
                                .and_then(|ws| ws.get(pi))
                                .copied()
                                .unwrap_or(1.0);
                            w.tag_double(weight);
                        }
                    }
                    w.push_u8(TAG_SUBTYPE_CLOSE);
                }
                w.tag_ptr(pc.surface);
                w.tag_double(pc.offset_uv[0]);
                w.tag_double(pc.offset_uv[1]);
            }
            EntityKind::Unknown(u) => {
                report.counts.kept_opaque += 1;
                report.items.push(ReportItem {
                    status: ReportStatus::KeptOpaque,
                    handle: format!("${id}"),
                    entity_type: u.type_name.clone(),
                    sheet: None,
                    message_he: format!(
                        "רשומה לא מוכרת ${id} ({}) נכתבה ל־SAB ללא שינוי",
                        u.type_name
                    ),
                    message_en: format!(
                        "Opaque record ${id} ({}) written to SAB verbatim",
                        u.type_name
                    ),
                });
                for tok in &u.raw_tokens {
                    write_sab_token(&mut w, tok);
                }
            }
        }
        w.tag_end();
    }

    // End-of-ACIS-data sentinel
    w.tag_str_u8("End-of-ACIS-data");
    Ok((w.buf, report))
}

fn write_sab_token(w: &mut SabWriter, tok: &RecordToken) {
    match tok {
        RecordToken::Ident(s) => w.tag_str_u8(s),
        RecordToken::StringLit(s) => {
            let b = s.as_bytes();
            w.push_u8(TAG_UTF8_U16);
            w.push_u16(b.len().min(u16::MAX as usize) as u16);
            w.buf
                .extend_from_slice(&b[..b.len().min(u16::MAX as usize)]);
        }
        RecordToken::Int(v) => w.tag_long(*v as i32),
        RecordToken::Float(v) => w.tag_double(*v),
        RecordToken::Pointer(p) => {
            w.push_u8(TAG_POINTER);
            w.push_i32(*p as i32);
        }
        RecordToken::Bool(b) => w.tag_bool(*b),
        RecordToken::BraceOpen => w.push_u8(TAG_SUBTYPE_OPEN),
        RecordToken::BraceClose => w.push_u8(TAG_SUBTYPE_CLOSE),
        RecordToken::Position(v) => w.tag_pos(*v),
        RecordToken::Vector(v) => w.tag_vec(*v),
    }
}
