use nimer_cad_solids::eval::eval_surface;
use nimer_cad_solids::math::{dist3, dot3, len3};
use nimer_cad_solids::*;
use std::f64::consts::{PI, TAU};

#[test]
fn test_box_sat_and_sab_round_trip_watertight() {
    let doc = build_box([1.0, 2.0, 0.5], [5.0, 5.0, 2.5]).expect("build_box");
    // Expected dimensions: 4 x 3 x 2 -> volume = 24, area = 2*(12 + 6 + 8) = 52
    let opts = TessellationOptions::default();
    let meshes = tessellate_document(&doc, &opts).expect("tessellate box");
    assert_eq!(meshes.len(), 1);
    let m = &meshes[0];
    assert_eq!(m.report.faces_expected, 6);
    assert_eq!(m.report.faces_drawn, 6);
    assert_eq!(m.report.faces_failed, 0);
    assert!(!m.report.partial);
    assert!(m.report.is_closed);
    assert!(is_triangle_mesh_watertight(&m.triangles));
    assert!((m.report.volume.unwrap() - 24.0).abs() < 1e-9);
    assert!((m.report.surface_area - 52.0).abs() < 1e-9);
    assert_eq!(
        m.vertices.len(),
        8,
        "8 shared box corners with zero duplicates"
    );
    assert_eq!(m.triangles.len(), 12);

    // SAT v700 round-trip
    let (sat_text, write_rep) = write_sat(&doc).expect("write_sat");
    assert_eq!(write_rep.format, "sat");
    assert_eq!(write_rep.format_version, "700");
    let (doc_sat, read_rep) = read_sat_str(&sat_text).expect("read_sat_str");
    assert_eq!(read_rep.counts.lost, 0);
    assert_eq!(read_rep.counts.kept_opaque, 0);
    let m_sat = &tessellate_document(&doc_sat, &opts).unwrap()[0];
    assert!(m_sat.report.is_closed);
    assert!((m_sat.report.volume.unwrap() - 24.0).abs() < 1e-9);

    // R13-R15 0x5F XOR-masked SAT round-trip
    let xor_bytes = encode_xor_sat(&sat_text);
    assert_ne!(&xor_bytes[..10], sat_text.as_bytes()[..10].as_ref());
    let (doc_xor, xor_rep) = read_solid_bytes(&xor_bytes).expect("read 0x5F XOR SAT");
    assert_eq!(xor_rep.format, "sat_xor");
    let m_xor = &tessellate_document(&doc_xor, &opts).unwrap()[0];
    assert!(m_xor.report.is_closed);
    assert!((m_xor.report.volume.unwrap() - 24.0).abs() < 1e-9);

    // Legacy R13-R15 DXF `159 - b` masked SAT auto-detection check
    let dxf_masked: Vec<u8> = sat_text
        .bytes()
        .map(|b| if (33..=126).contains(&b) { 159 - b } else { b })
        .collect();
    let (doc_dxf_mask, dxf_rep) = read_solid_bytes(&dxf_masked).expect("read 159-b masked SAT");
    assert_eq!(dxf_rep.format, "sat_xor");
    assert_eq!(doc_dxf_mask.records.len(), doc_sat.records.len());

    // SAB v21800 binary round-trip
    let (sab_bytes, sab_write_rep) = write_sab(&doc).expect("write_sab");
    assert!(is_sab_bytes(&sab_bytes));
    assert_eq!(sab_write_rep.format, "sab");
    assert_eq!(sab_write_rep.format_version, "21800");
    let (doc_sab, sab_read_rep) = read_solid_bytes(&sab_bytes).expect("read_sab");
    assert_eq!(sab_read_rep.format, "sab");
    assert_eq!(sab_read_rep.format_version, "21800");
    let m_sab = &tessellate_document(&doc_sab, &opts).unwrap()[0];
    assert!(m_sab.report.is_closed);
    assert!((m_sab.report.volume.unwrap() - 24.0).abs() < 1e-9);
    assert!((m_sab.report.surface_area - 52.0).abs() < 1e-9);
}

#[test]
fn test_asm_binary_header_support() {
    let doc = build_box([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]).unwrap();
    let (sab, _) = write_sab(&doc).unwrap();
    // Replace `ACIS BinaryFile` (15 bytes) with `ASM BinaryFile` (14 bytes) + version 22300
    let mut asm_bytes = Vec::new();
    asm_bytes.extend_from_slice(b"ASM BinaryFile");
    asm_bytes.extend_from_slice(&22300u32.to_le_bytes());
    asm_bytes.extend_from_slice(&sab[19..]);
    let (asm_doc, rep) = read_solid_bytes(&asm_bytes).expect("read ASM binary");
    assert_eq!(rep.format, "asm");
    assert_eq!(rep.format_version, "22300");
    let m = &tessellate_document(&asm_doc, &TessellationOptions::default()).unwrap()[0];
    assert!(m.report.is_closed);
    assert!((m.report.volume.unwrap() - 8.0).abs() < 1e-9);
}

#[test]
fn test_unknown_record_preservation_in_sat_and_sab() {
    let sat_with_unknown = "\
700 0 1 0
@16 nimer-cad-solids @8 ACIS 7.0 @24 Sun Dec 28 00:00:00 2026
1000.0 1e-06 1e-10
-0 body $1 $-1 $-1 $-1 #
-1 rgb_color-st-attrib $-1 $0 0.25 0.5 0.75 @6 facade #
-2 custom_vendor_tag $-1 42 T #
End-of-ACIS-data
";
    let (doc, rep) = read_sat_str(sat_with_unknown).expect("parse SAT with unknown attributes");
    assert_eq!(rep.counts.understood, 1);
    assert_eq!(rep.counts.kept_opaque, 2);
    assert_eq!(doc.unknown_record_count(), 2);
    assert!(rep.items[0].message_he.contains("נשמרה"));

    // Re-serialize to SAT and verify unknown records survive intact
    let (sat_out, w_rep) = write_sat(&doc).unwrap();
    assert_eq!(w_rep.counts.kept_opaque, 2);
    assert!(sat_out.contains("rgb_color-st-attrib"));
    assert!(sat_out.contains("custom_vendor_tag"));
    assert!(sat_out.contains("@6 facade"));

    // Re-serialize to SAB and read back
    let (sab_out, sab_w_rep) = write_sab(&doc).unwrap();
    assert_eq!(sab_w_rep.counts.kept_opaque, 2);
    let (doc_sab, sab_r_rep) = read_sab(&sab_out).unwrap();
    assert_eq!(sab_r_rep.counts.kept_opaque, 2);
    assert_eq!(doc_sab.unknown_record_count(), 2);
}

#[test]
fn test_cylinder_watertight_volume_and_area() {
    let r = 1.5;
    let h = 4.0;
    let doc = build_cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], r, h).expect("build_cylinder");
    let opts = TessellationOptions {
        chord_tol: 0.001,
        angle_tol_rad: 0.08,
        max_subdivisions: 96,
    };

    // Round-trip through SAB v21800 and tessellate
    let (sab, _) = write_sab(&doc).unwrap();
    let (doc_rt, _) = read_sab(&sab).unwrap();
    let m = &tessellate_document(&doc_rt, &opts).expect("tessellate cylinder")[0];

    assert_eq!(m.report.faces_expected, 3);
    assert_eq!(m.report.faces_drawn, 3);
    assert!(!m.report.partial);
    assert!(
        m.report.is_closed,
        "cylinder mesh must be watertight 2-manifold across periodic seam"
    );
    assert!(is_triangle_mesh_watertight(&m.triangles));

    let expected_vol = PI * r * r * h;
    let expected_area = TAU * r * h + 2.0 * PI * r * r;
    let vol = m.report.volume.unwrap();
    assert!(
        (vol - expected_vol).abs() / expected_vol < 0.005,
        "cylinder volume {vol} vs expected {expected_vol}"
    );
    assert!(
        (m.report.surface_area - expected_area).abs() / expected_area < 0.005,
        "cylinder area {} vs expected {expected_area}",
        m.report.surface_area
    );
}

#[test]
fn test_pointed_cone_apex_singularity_watertight() {
    // Construct a pointed right circular cone of base radius R = 2.0, height H = 3.0!
    // Slant length L = sqrt(R^2 + H^2) = sqrt(13).
    // At base `z = 0` (`u = 0`), radius = R; at apex `z = H`, radius = 0!
    // Since `r(u) = R * (1 + u * sin_angle / R)` and `z(u) = u * cos_angle`:
    // With `sin_angle = -R / L`, `cos_angle = H / L`, at `u = L`: `z(L) = H` and `r(L) = 0` (exact apex!).
    let r: f64 = 2.0;
    let h: f64 = 3.0;
    let slant = (r * r + h * h).sqrt();
    let cos_a = h / slant;
    let sin_a = -r / slant;

    let cone_sat = format!(
        "\
700 0 1 0
@16 nimer-cad-solids @8 ACIS 7.0 @24 Sun Dec 28 00:00:00 2026
1000.0 1e-06 1e-10
-0 body $-1 $1 $-1 $-1 #
-1 lump $-1 $-1 $2 $0 #
-2 shell $-1 $-1 $-1 $3 $-1 $1 #
-3 face $-1 $4 $5 $2 $-1 $6 forward single #
-4 face $-1 $-1 $8 $2 $-1 $9 forward single #
-5 loop $-1 $-1 $7 $3 #
-6 cone-surface $-1 0.0 0.0 0.0 0.0 0.0 1.0 {r} 0.0 0.0 1.0 I I {sin_a} {cos_a} 1.0 forward_v I I I I #
-7 coedge $-1 $7 $7 $10 $11 forward $5 $-1 #
-8 loop $-1 $-1 $10 $4 #
-9 plane-surface $-1 0.0 0.0 0.0 0.0 0.0 -1.0 0.0 1.0 0.0 forward_v I I I I #
-10 coedge $-1 $10 $10 $7 $11 reversed $8 $-1 #
-11 edge $-1 $12 0.0 $12 {TAU} $7 $13 forward #
-12 vertex $-1 $11 $14 #
-13 ellipse-curve $-1 0.0 0.0 0.0 0.0 0.0 1.0 {r} 0.0 0.0 1.0 I I #
-14 point $-1 {r} 0.0 0.0 #
End-of-ACIS-data
"
    );

    let (doc, _) = read_sat_str(&cone_sat).expect("parse pointed cone SAT");
    let opts = TessellationOptions {
        chord_tol: 0.001,
        angle_tol_rad: 0.08,
        max_subdivisions: 96,
    };
    let m = &tessellate_document(&doc, &opts).expect("tessellate cone")[0];
    assert_eq!(m.report.faces_expected, 2);
    assert_eq!(m.report.faces_drawn, 2);
    assert!(!m.report.partial);
    assert!(
        m.report.is_closed,
        "cone with apex singularity must be watertight"
    );

    let expected_vol = (1.0 / 3.0) * PI * r * r * h;
    let expected_area = PI * r * slant + PI * r * r;
    assert!(
        (m.report.volume.unwrap() - expected_vol).abs() / expected_vol < 0.01,
        "cone volume {} vs {expected_vol}",
        m.report.volume.unwrap()
    );
    assert!(
        (m.report.surface_area - expected_area).abs() / expected_area < 0.01,
        "cone area {} vs {expected_area}",
        m.report.surface_area
    );
}

#[test]
fn test_sphere_and_torus_watertight() {
    let r_sph: f64 = 2.5;
    let sphere_sat = format!(
        "\
700 0 1 0
@16 nimer-cad-solids @8 ACIS 7.0 @24 Sun Dec 28 00:00:00 2026
1000.0 1e-06 1e-10
-0 body $-1 $1 $-1 $-1 #
-1 lump $-1 $-1 $2 $0 #
-2 shell $-1 $-1 $-1 $3 $-1 $1 #
-3 face $-1 $-1 $-1 $2 $-1 $4 forward single #
-4 sphere-surface $-1 1.0 -2.0 3.0 {r_sph} I I 1.0 0.0 0.0 0.0 0.0 1.0 forward_v I I I I #
End-of-ACIS-data
"
    );
    let (sph_doc, _) = read_sat_str(&sphere_sat).expect("parse sphere SAT");
    let opts = TessellationOptions {
        chord_tol: 0.002,
        angle_tol_rad: 0.1,
        max_subdivisions: 64,
    };
    let m_sph = &tessellate_document(&sph_doc, &opts).expect("tessellate sphere")[0];
    assert!(m_sph.report.is_closed);
    let exp_sph_vol = (4.0 / 3.0) * PI * r_sph.powi(3);
    let exp_sph_area = 4.0 * PI * r_sph.powi(2);
    assert!((m_sph.report.volume.unwrap() - exp_sph_vol).abs() / exp_sph_vol < 0.015);
    assert!((m_sph.report.surface_area - exp_sph_area).abs() / exp_sph_area < 0.015);

    // Torus: major R = 3.0, minor r = 0.8
    let r_maj = 3.0;
    let r_min = 0.8;
    let torus_sat = format!(
        "\
700 0 1 0
@16 nimer-cad-solids @8 ACIS 7.0 @24 Sun Dec 28 00:00:00 2026
1000.0 1e-06 1e-10
-0 body $-1 $1 $-1 $-1 #
-1 lump $-1 $-1 $2 $0 #
-2 shell $-1 $-1 $-1 $3 $-1 $1 #
-3 face $-1 $-1 $-1 $2 $-1 $4 forward single #
-4 torus-surface $-1 0.0 0.0 0.0 0.0 0.0 1.0 {r_maj} {r_min} I I 1.0 0.0 0.0 forward_v I I I I #
End-of-ACIS-data
"
    );
    let (tor_doc, _) = read_sat_str(&torus_sat).expect("parse torus SAT");
    let m_tor = &tessellate_document(&tor_doc, &opts).expect("tessellate torus")[0];
    assert!(m_tor.report.is_closed);
    let exp_tor_vol = 2.0 * PI * PI * r_maj * r_min * r_min;
    let exp_tor_area = 4.0 * PI * PI * r_maj * r_min;
    assert!((m_tor.report.volume.unwrap() - exp_tor_vol).abs() / exp_tor_vol < 0.015);
    assert!((m_tor.report.surface_area - exp_tor_area).abs() / exp_tor_area < 0.015);
}

#[test]
fn test_nurbs_bicubic_rational_patch_eval_and_tessellation() {
    // Rational bicubic Bezier dome patch (degree 3 x 3, 4x4 control net, central poles elevated to z = 2.0 with weight 2.0)
    let mut poles = vec![vec![[0.0; 3]; 4]; 4];
    let mut weights = vec![vec![1.0; 4]; 4];
    for iu in 0..4 {
        for iv in 0..4 {
            let x = iu as f64;
            let y = iv as f64;
            let is_interior = (1..=2).contains(&iu) && (1..=2).contains(&iv);
            let z = if is_interior { 2.0 } else { 0.0 };
            poles[iu][iv] = [x, y, z];
            if is_interior {
                weights[iu][iv] = 2.0;
            }
        }
    }

    let mut doc = AcisDocument::new(AcisHeader::default());
    let body_id = doc.push_record(EntityKind::Body(BodyData {
        lump: Some(1),
        wire: None,
        transform: None,
    }));
    assert_eq!(body_id, 0);
    doc.push_record(EntityKind::Lump(LumpData {
        next_lump: None,
        shell: Some(2),
        body: Some(0),
    }));
    doc.push_record(EntityKind::Shell(ShellData {
        next_shell: None,
        subshell: None,
        face: Some(3),
        wire: None,
        lump: Some(1),
    }));
    doc.push_record(EntityKind::Face(FaceData {
        next_face: None,
        loop_ref: None,
        shell: Some(2),
        subshell: None,
        surface: Some(4),
        sense: Sense::Forward,
        sidedness: Sidedness::Double,
        stored_wireframe: Vec::new(),
    }));
    let surf_id = doc.push_record(EntityKind::SplineSurface(SplineSurfaceData {
        subtype: "exact_spl".to_string(),
        sense: Sense::Forward,
        degree_u: 3,
        degree_v: 3,
        rational_u: true,
        rational_v: true,
        closure_u: ParamClosure::Open,
        closure_v: ParamClosure::Open,
        singularity_u: PoleSingularity::None,
        singularity_v: PoleSingularity::None,
        knots_u: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        knot_mults_u: vec![(0.0, 4), (1.0, 4)],
        knot_mults_v: vec![(0.0, 4), (1.0, 4)],
        poles,
        weights: Some(weights),
        fit_tol: 0.0,
    }));

    // Verify exact quotient-rule partial derivatives `du` and `dv` against central finite differences!
    let surf_kind = &doc.records[surf_id].kind;
    let u_test = 0.37;
    let v_test = 0.61;
    let eps = 1e-6;
    let s0 = eval_surface(surf_kind, u_test, v_test).expect("eval NURBS");
    let su_p = eval_surface(surf_kind, u_test + eps, v_test).unwrap();
    let su_m = eval_surface(surf_kind, u_test - eps, v_test).unwrap();
    let sv_p = eval_surface(surf_kind, u_test, v_test + eps).unwrap();
    let sv_m = eval_surface(surf_kind, u_test, v_test - eps).unwrap();

    let fd_du = [
        (su_p.pos[0] - su_m.pos[0]) / (2.0 * eps),
        (su_p.pos[1] - su_m.pos[1]) / (2.0 * eps),
        (su_p.pos[2] - su_m.pos[2]) / (2.0 * eps),
    ];
    let fd_dv = [
        (sv_p.pos[0] - sv_m.pos[0]) / (2.0 * eps),
        (sv_p.pos[1] - sv_m.pos[1]) / (2.0 * eps),
        (sv_p.pos[2] - sv_m.pos[2]) / (2.0 * eps),
    ];
    assert!(
        dist3(s0.du, fd_du) < 1e-5,
        "analytic dS/du {:?} vs FD {:?}",
        s0.du,
        fd_du
    );
    assert!(
        dist3(s0.dv, fd_dv) < 1e-5,
        "analytic dS/dv {:?} vs FD {:?}",
        s0.dv,
        fd_dv
    );
    assert!((len3(s0.normal) - 1.0).abs() < 1e-12);
    assert!(dot3(s0.normal, s0.du).abs() < 1e-10);
    assert!(dot3(s0.normal, s0.dv).abs() < 1e-10);

    // Round-trip NURBS patch through SAT and SAB and tessellate!
    let (sat, _) = write_sat(&doc).unwrap();
    let (doc_sat, _) = read_sat_str(&sat).unwrap();
    let (sab, _) = write_sab(&doc_sat).unwrap();
    let (doc_sab, _) = read_sab(&sab).unwrap();

    let m = &tessellate_document(&doc_sab, &TessellationOptions::default()).unwrap()[0];
    assert_eq!(m.report.faces_expected, 1);
    assert_eq!(m.report.faces_drawn, 1);
    assert!(!m.report.partial);
    assert!(m.triangles.len() >= 128);
    // Dome peak must rise strictly above z = 1.0
    assert!(m.report.aabb.max[2] > 1.1);
}

#[test]
fn test_extrusion_with_rectangular_and_circular_holes_section_and_faceset() {
    // Architectural wall 6.0m x 3.0m extruded by thickness 0.25m, with:
    // 1. Rectangular door/window opening [1.0, 0.5]..[2.2, 2.1] (area = 1.2 * 1.6 = 1.92 m^2)
    // 2. 24-gon circular window opening centered at (4.2, 1.5), radius = 0.6m
    let outer = vec![[0.0, 0.0], [6.0, 0.0], [6.0, 3.0], [0.0, 3.0]];
    let rect_hole = vec![[1.0, 0.5], [2.2, 0.5], [2.2, 2.1], [1.0, 2.1]];
    let n_circ = 24usize;
    let r_circ = 0.6;
    let mut circ_hole = Vec::with_capacity(n_circ);
    let mut circ_poly_area = 0.0;
    for i in 0..n_circ {
        let ang = TAU * (i as f64) / (n_circ as f64);
        circ_hole.push([4.2 + r_circ * ang.cos(), 1.5 + r_circ * ang.sin()]);
    }
    for i in 0..n_circ {
        let a = circ_hole[i];
        let b = circ_hole[(i + 1) % n_circ];
        circ_poly_area += 0.5 * (a[0] * b[1] - a[1] * b[0]);
    }
    let thickness = 0.25;
    let expected_net_face_area = 18.0 - 1.92 - circ_poly_area.abs();
    let expected_vol = expected_net_face_area * thickness;

    let doc = build_extrusion(&outer, &[rect_hole, circ_hole], thickness)
        .expect("build_extrusion with 2 holes");
    let opts = TessellationOptions::default();
    let m = &tessellate_document(&doc, &opts).expect("tessellate wall with holes")[0];

    assert!(!m.report.partial);
    assert!(m.report.is_closed);
    assert!(is_triangle_mesh_watertight(&m.triangles));
    assert!(
        (m.report.volume.unwrap() - expected_vol).abs() < 1e-7,
        "extrusion volume {} vs expected {expected_vol}",
        m.report.volume.unwrap()
    );

    // Slice mid-thickness (`z = 0.125`, normal `+Z`): must recover 1 outer loop + 2 hole loops and exact net cut_area!
    let sec_z = section_by_plane(m, [0.0, 0.0, 0.125], [0.0, 0.0, 1.0]).expect("section z=0.125");
    assert_eq!(
        sec_z.loops.len(),
        3,
        "1 outer boundary + 2 inner hole loops"
    );
    let hole_count = sec_z.loops.iter().filter(|l| l.is_hole).count();
    assert_eq!(hole_count, 2);
    assert!(
        (sec_z.cut_area - expected_net_face_area).abs() < 1e-7,
        "section cut_area {} vs expected {expected_net_face_area}",
        sec_z.cut_area
    );

    // Slice vertically through y = 1.5 (`normal = +Y`): cuts across the solid segments between both openings!
    // Solid intervals along X at y = 1.5: `[0, 1.0]` (len 1.0), `[2.2, 3.6]` (len 1.4), `[4.8, 6.0]` (len 1.2) -> total X = 3.6m, Z = 0.25m -> cut_area = 0.90 m^2!
    let sec_y = section_by_plane(m, [0.0, 1.5, 0.0], [0.0, 1.0, 0.0]).expect("section y=1.5");
    assert_eq!(sec_y.loops.len(), 3, "3 solid wall pier cross-sections");
    assert!(
        (sec_y.cut_area - 3.6 * thickness).abs() < 1e-6,
        "vertical section cut_area {} vs {}",
        sec_y.cut_area,
        3.6 * thickness
    );

    // Convert to Weiler Radial-Edge FaceSet (`converted: true`)
    let fs = convert_to_faceset(&doc, 0, &opts).expect("convert_to_faceset");
    assert!(fs.converted);
    // 2 caps + 4 outer sides + 4 rect hole sides + 24 circ hole sides = 34 exact planar faces!
    assert_eq!(fs.faces.len(), 34);
    assert_eq!(fs.faces[0].hole_loops.len(), 2);
    assert!(fs.edges.iter().all(|e| e.incident_faces.len() == 2));
}

#[test]
fn test_rigid_transforms_and_export_obj_glb() {
    let mut doc = build_box([0.0, 0.0, 0.0], [2.0, 3.0, 4.0]).unwrap(); // V0 = 24
    translate_body(&mut doc, 0, [10.0, -5.0, 2.0]).unwrap();
    rotate_body(&mut doc, 0, [10.0, -5.0, 2.0], [0.0, 0.0, 1.0], 0.5 * PI).unwrap();
    scale_body(&mut doc, 0, [10.0, -5.0, 2.0], 2.0).unwrap(); // scaled by 2 -> V = 24 * 8 = 192

    let (sab, _) = write_sab(&doc).unwrap();
    let (doc_rt, _) = read_sab(&sab).unwrap();
    let meshes = tessellate_document(&doc_rt, &TessellationOptions::default()).unwrap();
    let m = &meshes[0];
    assert!(m.report.is_closed);
    assert!((m.report.volume.unwrap() - 192.0).abs() < 1e-7);

    // Export OBJ & GLB
    let obj = export_obj(&meshes);
    assert!(obj.contains("v "));
    assert!(obj.contains("vn "));
    assert!(obj.contains("f "));

    let glb = export_glb(&meshes);
    assert_eq!(&glb[0..4], b"glTF");
    let ver = u32::from_le_bytes([glb[4], glb[5], glb[6], glb[7]]);
    let len = u32::from_le_bytes([glb[8], glb[9], glb[10], glb[11]]) as usize;
    assert_eq!(ver, 2);
    assert_eq!(len, glb.len());
    assert_eq!(glb.len() % 4, 0);
}

#[test]
fn test_partial_face_wireframe_fallback_honest_solid_report() {
    // Build a 6-face box, then replace 1 face's surface with an unsupported procedural surface
    // so 5 faces triangulate and 1 face falls back to its wireframe edges!
    let mut doc = build_box([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]).unwrap();
    let unknown_surf_id = doc.push_record(EntityKind::Unknown(UnknownRecord {
        type_name: "procedural-blend-surface".to_string(),
        raw_tokens: vec![RecordToken::Float(0.25)],
    }));

    // Point the first Face record to `unknown_surf_id`
    let first_face_id = doc
        .records
        .iter()
        .find_map(|r| matches!(r.kind, EntityKind::Face(_)).then_some(r.id))
        .unwrap();
    if let EntityKind::Face(ref mut f) = doc.records[first_face_id].kind {
        f.surface = Some(unknown_surf_id);
    }

    let m = &tessellate_document(&doc, &TessellationOptions::default()).unwrap()[0];
    assert_eq!(m.report.faces_expected, 6);
    assert_eq!(m.report.faces_drawn, 5);
    assert_eq!(m.report.faces_failed, 1);
    assert!(
        m.report.partial,
        "partial solid must NEVER pretend to be complete"
    );
    assert!(!m.report.is_closed);
    assert_eq!(m.report.volume, None);
    assert_eq!(m.report.wireframe_fallbacks.len(), 1);
    assert!(
        !m.wireframe_polylines.is_empty(),
        "failed face must fall back to wireframe polylines"
    );
    assert!(m.report.message_he.contains("חלקי"));
    assert!(m.report.message_en.contains("Partial"));

    // Verify OBJ exporter also writes `l` wireframe fallback lines!
    let obj = export_obj(std::slice::from_ref(m));
    assert!(
        obj.contains("\nl "),
        "OBJ must emit 'l' lines for wireframe fallbacks"
    );
}

#[test]
fn test_intcurve_bspline_edge_and_pcurve_trimming() {
    // Planar face bounded by 3 straight edges and 1 cubic B-spline `intcurve-curve` arch edge with explicit `pcurve`!
    let mut doc = AcisDocument::new(AcisHeader::default());
    doc.push_record(EntityKind::Body(BodyData {
        lump: Some(1),
        wire: None,
        transform: None,
    })); // 0
    doc.push_record(EntityKind::Lump(LumpData {
        next_lump: None,
        shell: Some(2),
        body: Some(0),
    })); // 1
    doc.push_record(EntityKind::Shell(ShellData {
        next_shell: None,
        subshell: None,
        face: Some(3),
        wire: None,
        lump: Some(1),
    })); // 2
    doc.push_record(EntityKind::Face(FaceData {
        next_face: None,
        loop_ref: Some(4),
        shell: Some(2),
        subshell: None,
        surface: Some(5),
        sense: Sense::Forward,
        sidedness: Sidedness::Double,
        stored_wireframe: Vec::new(),
    })); // 3
    doc.push_record(EntityKind::Loop(LoopData {
        next_loop: None,
        coedge: Some(14),
        face: Some(3),
    })); // 4
    doc.push_record(EntityKind::PlaneSurface(PlaneSurfaceData {
        root: [0.0, 0.0, 0.0],
        normal: [0.0, 0.0, 1.0],
        u_dir: [1.0, 0.0, 0.0],
        reverse_v: false,
    })); // 5

    // 4 corner points & vertices: (0,0), (4,0), (4,2), (0,2)
    let pts = [
        [0.0, 0.0, 0.0],
        [4.0, 0.0, 0.0],
        [4.0, 2.0, 0.0],
        [0.0, 2.0, 0.0],
    ];
    let mut v_ids = Vec::new();
    for p in pts {
        let pid = doc.push_record(EntityKind::Point(PointData { coords: p }));
        let vid = doc.push_record(EntityKind::Vertex(VertexData {
            coedge_or_edge: None,
            point: Some(pid),
        }));
        v_ids.push(vid);
    }
    // Indices so far: 0..=5 (6), + 8 point/vertex records (6..=13) -> next id is 14!
    // Reserve 4 coedges at 14, 15, 16, 17
    for i in 0..4 {
        doc.push_record(EntityKind::Coedge(CoedgeData {
            next_coedge: Some(14 + (i + 1) % 4),
            prev_coedge: Some(14 + (i + 3) % 4),
            partner_coedge: None,
            edge: Some(18 + i),
            sense: Sense::Forward,
            owner_loop_or_wire: Some(4),
            pcurve: if i == 2 { Some(26) } else { None },
        }));
    }

    // 4 edges at 18, 19, 20, 21 + 4 curves at 22, 23, 24, 25 + 1 pcurve at 26
    // Edge 0: (0,0)->(4,0), Edge 1: (4,0)->(4,2), Edge 2 (arch NURBS!): (4,2)->(0,2) bulging to y=3.0, Edge 3: (0,2)->(0,0)
    let e0 = doc.push_record(EntityKind::Edge(EdgeData {
        start_vertex: Some(v_ids[0]),
        start_param: Some(0.0),
        end_vertex: Some(v_ids[1]),
        end_param: Some(4.0),
        coedge: Some(14),
        curve: Some(22),
        sense: Sense::Forward,
    }));
    assert_eq!(e0, 18);
    doc.push_record(EntityKind::Edge(EdgeData {
        start_vertex: Some(v_ids[1]),
        start_param: Some(0.0),
        end_vertex: Some(v_ids[2]),
        end_param: Some(2.0),
        coedge: Some(15),
        curve: Some(23),
        sense: Sense::Forward,
    }));
    doc.push_record(EntityKind::Edge(EdgeData {
        start_vertex: Some(v_ids[2]),
        start_param: Some(0.0),
        end_vertex: Some(v_ids[3]),
        end_param: Some(1.0),
        coedge: Some(16),
        curve: Some(24),
        sense: Sense::Forward,
    }));
    doc.push_record(EntityKind::Edge(EdgeData {
        start_vertex: Some(v_ids[3]),
        start_param: Some(0.0),
        end_vertex: Some(v_ids[0]),
        end_param: Some(2.0),
        coedge: Some(17),
        curve: Some(25),
        sense: Sense::Forward,
    }));

    doc.push_record(EntityKind::StraightCurve(StraightCurveData {
        root: [0.0, 0.0, 0.0],
        dir: [1.0, 0.0, 0.0],
        param_range: None,
    })); // 22
    doc.push_record(EntityKind::StraightCurve(StraightCurveData {
        root: [4.0, 0.0, 0.0],
        dir: [0.0, 1.0, 0.0],
        param_range: None,
    })); // 23
    doc.push_record(EntityKind::IntcurveCurve(IntcurveCurveData {
        subtype: "exact_int_cur".to_string(),
        sense: Sense::Forward,
        degree: 3,
        rational: false,
        closure: ParamClosure::Open,
        knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        knot_mults: vec![(0.0, 4), (1.0, 4)],
        poles: vec![
            [4.0, 2.0, 0.0],
            [3.0, 3.0, 0.0],
            [1.0, 3.0, 0.0],
            [0.0, 2.0, 0.0],
        ],
        weights: None,
        surface1: Some(5),
        surface2: None,
        fit_tol: 0.0,
    })); // 24
    doc.push_record(EntityKind::StraightCurve(StraightCurveData {
        root: [0.0, 2.0, 0.0],
        dir: [0.0, -1.0, 0.0],
        param_range: None,
    })); // 25
    let pc_id = doc.push_record(EntityKind::Pcurve(PcurveData {
        subtype: "exppc".to_string(),
        sense: Sense::Forward,
        degree: 3,
        rational: false,
        closure: ParamClosure::Open,
        knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        knot_mults: vec![(0.0, 4), (1.0, 4)],
        poles_uv: vec![[4.0, 2.0], [3.0, 3.0], [1.0, 3.0], [0.0, 2.0]],
        weights: None,
        surface: Some(5),
        offset_uv: [0.0, 0.0],
    })); // 26
    assert_eq!(pc_id, 26);

    // Round-trip through SAT and SAB and check arch area > 4*2 = 8.0!
    let (sat, _) = write_sat(&doc).unwrap();
    let (doc2, _) = read_sat_str(&sat).unwrap();
    let (sab, _) = write_sab(&doc2).unwrap();
    let (doc3, _) = read_sab(&sab).unwrap();

    let m = &tessellate_document(&doc3, &TessellationOptions::default()).unwrap()[0];
    assert_eq!(m.report.faces_drawn, 1);
    assert!(!m.report.partial);
    // Exact integral of cubic Bezier arch above y=2 with control heights (0, 1, 1, 0) over width 4 is 4 * (3/4)? Wait:
    // For x(t) = 4 - t*(3 + ...), y(t) = 2 + 3*t*(1-t): integral_0^1 (y(t)-2)*(-x'(t)) dt > 2.0, so total area > 10.0!
    assert!(
        m.report.surface_area > 10.0 && m.report.surface_area < 11.5,
        "arch planar face area={}",
        m.report.surface_area
    );
}

#[test]
fn test_asm_binaryfile4_binaryfile8_and_v2_opcodes() {
    use nimer_cad_solids::sab::{
        TAG_DOUBLE, TAG_ENUM_LONG, TAG_FALSE, TAG_IDENT, TAG_INT64, TAG_LONG, TAG_POINTER,
        TAG_POSITION, TAG_RECORD_END, TAG_SUBTYPE_IDENT, TAG_TRUE, TAG_UTF8_U8, TAG_VECTOR_3D,
    };

    let doc = build_box([0.0, 0.0, 0.0], [2.0, 3.0, 4.0]).unwrap();
    let (sab, _) = write_sab(&doc).unwrap();

    // Test both `ASM BinaryFile4` and `ASM BinaryFile8` 15-byte headers
    for (magic, ver) in [
        (b"ASM BinaryFile4", 22300u32),
        (b"ASM BinaryFile8", 23200u32),
    ] {
        let mut asm_bytes = Vec::with_capacity(sab.len());
        asm_bytes.extend_from_slice(magic);
        asm_bytes.extend_from_slice(&ver.to_le_bytes());
        asm_bytes.extend_from_slice(&sab[19..]);
        let (asm_doc, rep) = read_solid_bytes(&asm_bytes).expect("read ASM4/8 binary");
        assert_eq!(rep.format, "asm");
        assert_eq!(rep.format_version, ver.to_string());
        let m = &tessellate_document(&asm_doc, &TessellationOptions::default()).unwrap()[0];
        assert!(m.report.is_closed);
        assert!((m.report.volume.unwrap() - 24.0).abs() < 1e-9);
    }

    // Synthesize a minimal `ASM BinaryFile4` stream exercising chained `0x0E`/`0x0D` subtype names,
    // `0x15` enum_long, `0x17` int64, `0x13` position, `0x14` vector, and v700+ entity_tag + owner_ptr.
    let push_s8 = |buf: &mut Vec<u8>, tag: u8, s: &str| {
        buf.push(tag);
        buf.push(s.len() as u8);
        buf.extend_from_slice(s.as_bytes());
    };
    let push_ptr = |buf: &mut Vec<u8>, p: i32| {
        buf.push(TAG_POINTER);
        buf.extend_from_slice(&p.to_le_bytes());
    };
    let push_i32 = |buf: &mut Vec<u8>, v: i32| {
        buf.push(TAG_LONG);
        buf.extend_from_slice(&v.to_le_bytes());
    };
    let push_f64 = |buf: &mut Vec<u8>, v: f64| {
        buf.push(TAG_DOUBLE);
        buf.extend_from_slice(&v.to_le_bytes());
    };

    let mut raw = Vec::new();
    raw.extend_from_slice(b"ASM BinaryFile4");
    raw.extend_from_slice(&22300u32.to_le_bytes());
    raw.extend_from_slice(&6u32.to_le_bytes());
    raw.extend_from_slice(&1u32.to_le_bytes());
    raw.extend_from_slice(&0u32.to_le_bytes());
    push_s8(&mut raw, TAG_UTF8_U8, "synth-prod");
    push_s8(&mut raw, TAG_UTF8_U8, "ASM 223.0");
    push_s8(&mut raw, TAG_UTF8_U8, "Wed Dec 30 00:00:00 2026");
    push_f64(&mut raw, 1.0);
    push_f64(&mut raw, 1e-6);
    push_f64(&mut raw, 1e-10);

    // $0: body -> lump=$2, wire=$-1, transform=$-1, attrib=$1
    push_s8(&mut raw, TAG_IDENT, "body");
    push_ptr(&mut raw, 1);
    push_i32(&mut raw, -1);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, 2);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, -1);
    raw.push(TAG_RECORD_END);

    // $1: chained attribute `int64_attrib-name_attrib-gen-attrib` with `0x15` enum and `0x17` i64
    push_s8(&mut raw, TAG_SUBTYPE_IDENT, "int64_attrib");
    push_s8(&mut raw, TAG_SUBTYPE_IDENT, "name_attrib");
    push_s8(&mut raw, TAG_SUBTYPE_IDENT, "gen");
    push_s8(&mut raw, TAG_IDENT, "attrib");
    push_ptr(&mut raw, -1);
    push_i32(&mut raw, -1);
    raw.push(TAG_ENUM_LONG);
    raw.extend_from_slice(&2i32.to_le_bytes());
    raw.push(TAG_INT64);
    raw.extend_from_slice(&9876543210i64.to_le_bytes());
    raw.push(TAG_RECORD_END);

    // $2: lump -> shell=$-1, body=$0
    push_s8(&mut raw, TAG_IDENT, "lump");
    push_ptr(&mut raw, -1);
    push_i32(&mut raw, -1);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, 0);
    raw.push(TAG_RECORD_END);

    // $3: chained `plane-surface` using `0x13` position and `0x14` vectors
    push_s8(&mut raw, TAG_SUBTYPE_IDENT, "plane");
    push_s8(&mut raw, TAG_IDENT, "surface");
    push_ptr(&mut raw, -1);
    push_i32(&mut raw, -1);
    push_ptr(&mut raw, -1);
    raw.push(TAG_POSITION);
    for c in [1.0f64, 2.0, 3.0] {
        raw.extend_from_slice(&c.to_le_bytes());
    }
    raw.push(TAG_VECTOR_3D);
    for c in [0.0f64, 0.0, 1.0] {
        raw.extend_from_slice(&c.to_le_bytes());
    }
    raw.push(TAG_VECTOR_3D);
    for c in [1.0f64, 0.0, 0.0] {
        raw.extend_from_slice(&c.to_le_bytes());
    }
    raw.push(TAG_FALSE);
    raw.push(TAG_RECORD_END);

    // $4: `tvertex-vertex` with count `i32(2)` and trailing tolerance
    push_s8(&mut raw, TAG_SUBTYPE_IDENT, "tvertex");
    push_s8(&mut raw, TAG_IDENT, "vertex");
    push_ptr(&mut raw, -1);
    push_i32(&mut raw, -1);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, -1);
    push_i32(&mut raw, 2);
    push_ptr(&mut raw, 5);
    push_f64(&mut raw, 0.001);
    raw.push(TAG_RECORD_END);

    // $5: `point`
    push_s8(&mut raw, TAG_IDENT, "point");
    push_ptr(&mut raw, -1);
    push_i32(&mut raw, -1);
    push_ptr(&mut raw, -1);
    raw.push(TAG_POSITION);
    for c in [4.0f64, 5.0, 6.0] {
        raw.extend_from_slice(&c.to_le_bytes());
    }
    raw.push(TAG_RECORD_END);

    // $6: `face` verifying SAB boolean sense (`TAG_TRUE` = Reversed, `TAG_FALSE` = Single)
    push_s8(&mut raw, TAG_IDENT, "face");
    push_ptr(&mut raw, -1);
    push_i32(&mut raw, -1);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, 3);
    raw.push(TAG_TRUE);
    raw.push(TAG_FALSE);
    raw.push(TAG_RECORD_END);

    push_s8(&mut raw, TAG_IDENT, "End-of-ASM-data");

    let (parsed, rep) = read_solid_bytes(&raw).expect("parse synthetic ASM4 stream");
    assert_eq!(rep.format, "asm");
    assert_eq!(rep.counts.kept_opaque, 1);
    assert_eq!(
        parsed.records[1].kind.type_name(),
        "int64_attrib-name_attrib-gen-attrib"
    );
    assert!(matches!(
        parsed.records[3].kind,
        EntityKind::PlaneSurface(_)
    ));
    assert!(matches!(parsed.records[4].kind, EntityKind::Vertex(_)));
    match &parsed.records[6].kind {
        EntityKind::Face(f) => {
            assert_eq!(f.sense, Sense::Reversed);
            assert_eq!(f.sidedness, Sidedness::Single);
        }
        other => panic!("expected Face, got {other:?}"),
    }
}

#[test]
fn test_sat_v106_headerless_and_v700_bare_counted_header() {
    // 1. Legacy v106 SAT without lines 2-3 and with integer 0/1 sense
    let v106_sat = "\
106 16 1 0
body $-1 $1 $-1 $-1 #
lump $-1 $-1 $2 $0 #
shell $-1 $-1 $-1 $3 $1 #
face $-1 $-1 $4 $2 $-1 $5 0 1 #
loop $-1 $-1 $6 $3 #
plane-surface $-1 0 0 0 0 0 1 1 0 0 0 I I I I #
coedge $-1 $7 $8 $-1 $9 0 $4 $-1 #
coedge $-1 $8 $6 $-1 $10 0 $4 $-1 #
coedge $-1 $6 $7 $-1 $11 0 $4 $-1 #
edge $-1 $12 $13 $6 $14 0 #
edge $-1 $13 $15 $7 $14 0 #
edge $-1 $15 $12 $8 $14 0 #
vertex $-1 $9 $16 #
vertex $-1 $10 $17 #
straight-curve $-1 0 0 0 1 0 0 I I #
vertex $-1 $11 $18 #
point $-1 0 0 0 #
point $-1 4 0 0 #
point $-1 0 3 0 #
End-of-ACIS-data
";
    let (doc106, rep106) = read_sat_str(v106_sat).expect("read v106 SAT");
    assert_eq!(rep106.format_version, "106");
    let m106 = &tessellate_document(&doc106, &TessellationOptions::default()).unwrap()[0];
    assert_eq!(m106.report.faces_drawn, 1);
    assert_eq!(m106.report.faces_failed, 0);
    assert!((m106.report.surface_area - 6.0).abs() < 1e-9);

    // 2. v700 SAT with bare counted header strings (no `@`), v700 entity tag `-1`, extra `$-1` owner ptr,
    // trailing `out` on face, and trailing `@7 unknown` on edge.
    let v700_sat = "\
700 19 1 0
9 Reference 12 ASM 232.0 NT 24 Wed Dec 30 00:00:00 2026
1 1e-6 1e-10
body $-1 -1 $-1 $1 $-1 $-1 #
lump $-1 -1 $-1 $-1 $2 $0 #
shell $-1 -1 $-1 $-1 $-1 $3 $-1 $1 #
face $-1 -1 $-1 $-1 $4 $2 $-1 $5 forward double out #
loop $-1 -1 $-1 $-1 $6 $3 #
plane-surface $-1 -1 $-1 0 0 0 0 0 1 1 0 0 forward_v I I I I #
coedge $-1 -1 $-1 $7 $8 $-1 $9 forward $4 $-1 #
coedge $-1 -1 $-1 $8 $6 $-1 $10 forward $4 $-1 #
coedge $-1 -1 $-1 $6 $7 $-1 $11 forward $4 $-1 #
edge $-1 -1 $-1 $12 0 $13 10 $6 $14 forward @7 unknown #
edge $-1 -1 $-1 $13 0 $15 10 $7 $14 forward @7 unknown #
edge $-1 -1 $-1 $15 0 $12 10 $8 $14 forward @7 unknown #
vertex $-1 -1 $-1 $9 $16 #
vertex $-1 -1 $-1 $10 $17 #
straight-curve $-1 -1 $-1 0 0 0 1 0 0 I I #
vertex $-1 -1 $-1 $11 $18 #
point $-1 -1 $-1 0 0 0 #
point $-1 -1 $-1 10 0 0 #
point $-1 -1 $-1 0 5 0 #
End-of-ACIS-data
";
    let (doc700, rep700) = read_sat_str(v700_sat).expect("read v700 SAT");
    assert_eq!(rep700.counts.kept_opaque, 0);
    let m700 = &tessellate_document(&doc700, &TessellationOptions::default()).unwrap()[0];
    assert_eq!(m700.report.faces_drawn, 1);
    assert!((m700.report.surface_area - 25.0).abs() < 1e-9);
}

#[test]
fn test_trimmed_half_cylinder_semicircle_arc() {
    // 180-degree trimmed half-cylinder sheet: radius R = 2.0, height H = 5.0
    // Expected surface area = pi * R * H = 10 * pi.
    let r = 2.0;
    let h = 5.0;

    let mut doc = AcisDocument::new(AcisHeader::default());
    doc.push_record(EntityKind::Body(BodyData {
        lump: Some(1),
        wire: None,
        transform: None,
    })); // 0
    doc.push_record(EntityKind::Lump(LumpData {
        next_lump: None,
        shell: Some(2),
        body: Some(0),
    })); // 1
    doc.push_record(EntityKind::Shell(ShellData {
        next_shell: None,
        subshell: None,
        face: Some(3),
        wire: None,
        lump: Some(1),
    })); // 2
    doc.push_record(EntityKind::Face(FaceData {
        next_face: None,
        loop_ref: Some(4),
        shell: Some(2),
        subshell: None,
        surface: Some(5),
        sense: Sense::Forward,
        sidedness: Sidedness::Double,
        stored_wireframe: Vec::new(),
    })); // 3
    doc.push_record(EntityKind::Loop(LoopData {
        next_loop: None,
        coedge: Some(6),
        face: Some(3),
    })); // 4
    doc.push_record(EntityKind::ConeSurface(ConeSurfaceData {
        root: [0.0, 0.0, 0.0],
        axis: [0.0, 0.0, 1.0],
        major_axis: [r, 0.0, 0.0],
        radius_ratio: 1.0,
        cos_angle: 1.0,
        sin_angle: 0.0,
        u_scale: r,
        reverse_v: false,
    })); // 5
         // 4 coedges: 6 (bot arc 0..PI), 7 (up at -X), 8 (top arc PI..0), 9 (down at +X)
    doc.push_record(EntityKind::Coedge(CoedgeData {
        next_coedge: Some(7),
        prev_coedge: Some(9),
        partner_coedge: None,
        edge: Some(10),
        sense: Sense::Forward,
        owner_loop_or_wire: Some(4),
        pcurve: None,
    })); // 6
    doc.push_record(EntityKind::Coedge(CoedgeData {
        next_coedge: Some(8),
        prev_coedge: Some(6),
        partner_coedge: None,
        edge: Some(11),
        sense: Sense::Forward,
        owner_loop_or_wire: Some(4),
        pcurve: None,
    })); // 7
    doc.push_record(EntityKind::Coedge(CoedgeData {
        next_coedge: Some(9),
        prev_coedge: Some(7),
        partner_coedge: None,
        edge: Some(12),
        sense: Sense::Reversed,
        owner_loop_or_wire: Some(4),
        pcurve: None,
    })); // 8
    doc.push_record(EntityKind::Coedge(CoedgeData {
        next_coedge: Some(6),
        prev_coedge: Some(8),
        partner_coedge: None,
        edge: Some(13),
        sense: Sense::Reversed,
        owner_loop_or_wire: Some(4),
        pcurve: None,
    })); // 9

    // 4 edges: 10, 11, 12, 13
    doc.push_record(EntityKind::Edge(EdgeData {
        start_vertex: Some(14),
        start_param: Some(0.0),
        end_vertex: Some(15),
        end_param: Some(PI),
        coedge: Some(6),
        curve: Some(18),
        sense: Sense::Forward,
    })); // 10
    doc.push_record(EntityKind::Edge(EdgeData {
        start_vertex: Some(15),
        start_param: Some(0.0),
        end_vertex: Some(16),
        end_param: Some(h),
        coedge: Some(7),
        curve: Some(19),
        sense: Sense::Forward,
    })); // 11
    doc.push_record(EntityKind::Edge(EdgeData {
        start_vertex: Some(17),
        start_param: Some(0.0),
        end_vertex: Some(16),
        end_param: Some(PI),
        coedge: Some(8),
        curve: Some(20),
        sense: Sense::Forward,
    })); // 12
    doc.push_record(EntityKind::Edge(EdgeData {
        start_vertex: Some(14),
        start_param: Some(0.0),
        end_vertex: Some(17),
        end_param: Some(h),
        coedge: Some(9),
        curve: Some(21),
        sense: Sense::Forward,
    })); // 13

    // 4 vertices: 14=(r,0,0), 15=(-r,0,0), 16=(-r,0,h), 17=(r,0,h)
    doc.push_record(EntityKind::Vertex(VertexData {
        coedge_or_edge: Some(10),
        point: Some(22),
    })); // 14
    doc.push_record(EntityKind::Vertex(VertexData {
        coedge_or_edge: Some(10),
        point: Some(23),
    })); // 15
    doc.push_record(EntityKind::Vertex(VertexData {
        coedge_or_edge: Some(11),
        point: Some(24),
    })); // 16
    doc.push_record(EntityKind::Vertex(VertexData {
        coedge_or_edge: Some(12),
        point: Some(25),
    })); // 17

    // 4 curves: 18, 19, 20, 21
    doc.push_record(EntityKind::EllipseCurve(EllipseCurveData {
        center: [0.0, 0.0, 0.0],
        normal: [0.0, 0.0, 1.0],
        major_axis: [r, 0.0, 0.0],
        radius_ratio: 1.0,
        param_range: None,
    })); // 18
    doc.push_record(EntityKind::StraightCurve(StraightCurveData {
        root: [-r, 0.0, 0.0],
        dir: [0.0, 0.0, 1.0],
        param_range: None,
    })); // 19
    doc.push_record(EntityKind::EllipseCurve(EllipseCurveData {
        center: [0.0, 0.0, h],
        normal: [0.0, 0.0, 1.0],
        major_axis: [r, 0.0, 0.0],
        radius_ratio: 1.0,
        param_range: None,
    })); // 20
    doc.push_record(EntityKind::StraightCurve(StraightCurveData {
        root: [r, 0.0, 0.0],
        dir: [0.0, 0.0, 1.0],
        param_range: None,
    })); // 21

    // 4 points: 22..=25
    doc.push_record(EntityKind::Point(PointData {
        coords: [r, 0.0, 0.0],
    }));
    doc.push_record(EntityKind::Point(PointData {
        coords: [-r, 0.0, 0.0],
    }));
    doc.push_record(EntityKind::Point(PointData {
        coords: [-r, 0.0, h],
    }));
    doc.push_record(EntityKind::Point(PointData {
        coords: [r, 0.0, h],
    }));

    let (sab, _) = write_sab(&doc).unwrap();
    let (doc_rt, _) = read_sab(&sab).unwrap();
    let opts = TessellationOptions {
        chord_tol: 0.002,
        angle_tol_rad: 0.08,
        max_subdivisions: 64,
    };
    let m = &tessellate_document(&doc_rt, &opts).unwrap()[0];
    assert_eq!(m.report.faces_drawn, 1);
    assert_eq!(m.report.faces_failed, 0);
    let expected_area = PI * r * h;
    assert!(
        (m.report.surface_area - expected_area).abs() / expected_area < 0.01,
        "half-cylinder area {} vs {expected_area}",
        m.report.surface_area
    );
}

#[test]
fn test_cone_frustum_watertight_volume_and_area() {
    // Tapered cone frustum: bottom R1 = 2.0 at z = 0, top R2 = 1.0 at z = 3.0
    let r1: f64 = 2.0;
    let r2: f64 = 1.0;
    let h: f64 = 3.0;
    let slant = ((r1 - r2) * (r1 - r2) + h * h).sqrt();
    let sin_a = (r2 - r1) / slant;
    let cos_a = h / slant;

    let sat = format!(
        "\
700 0 1 0
@16 nimer-cad-solids @8 ACIS 7.0 @24 Wed Dec 30 00:00:00 2026
1000.0 1e-06 1e-10
-0 body $-1 $1 $-1 $-1 #
-1 lump $-1 $-1 $2 $0 #
-2 shell $-1 $-1 $-1 $3 $-1 $1 #
-3 face $-1 $4 $6 $2 $-1 $9 forward single #
-4 face $-1 $5 $7 $2 $-1 $10 forward single #
-5 face $-1 $-1 $8 $2 $-1 $11 forward single #
-6 loop $-1 $12 $13 $3 #
-7 loop $-1 $-1 $15 $4 #
-8 loop $-1 $-1 $16 $5 #
-9 cone-surface $-1 0 0 0 0 0 1 {r1} 0 0 1 I I {sin_a} {cos_a} 1.0 forward_v I I I I #
-10 plane-surface $-1 0 0 0 0 0 -1 0 1 0 forward_v I I I I #
-11 plane-surface $-1 0 0 {h} 0 0 1 1 0 0 forward_v I I I I #
-12 loop $-1 $-1 $14 $3 #
-13 coedge $-1 $13 $13 $15 $17 forward $6 $-1 #
-14 coedge $-1 $14 $14 $16 $18 reversed $12 $-1 #
-15 coedge $-1 $15 $15 $13 $17 reversed $7 $-1 #
-16 coedge $-1 $16 $16 $14 $18 forward $8 $-1 #
-17 edge $-1 $19 0.0 $19 {TAU} $13 $21 forward #
-18 edge $-1 $20 0.0 $20 {TAU} $16 $22 forward #
-19 vertex $-1 $17 $23 #
-20 vertex $-1 $18 $24 #
-21 ellipse-curve $-1 0 0 0 0 0 1 {r1} 0 0 1 I I #
-22 ellipse-curve $-1 0 0 {h} 0 0 1 {r2} 0 0 1 I I #
-23 point $-1 {r1} 0 0 #
-24 point $-1 {r2} 0 {h} #
End-of-ACIS-data
"
    );
    let (doc, _) = read_sat_str(&sat).expect("read frustum SAT");
    let opts = TessellationOptions {
        chord_tol: 0.002,
        angle_tol_rad: 0.08,
        max_subdivisions: 96,
    };
    let (sab, _) = write_sab(&doc).unwrap();
    let (doc_rt, _) = read_sab(&sab).unwrap();
    let m = &tessellate_document(&doc_rt, &opts).unwrap()[0];
    assert_eq!(m.report.faces_drawn, 3);
    assert_eq!(m.report.faces_failed, 0);
    assert!(m.report.is_closed);

    let expected_vol = (PI * h / 3.0) * (r1 * r1 + r1 * r2 + r2 * r2);
    let expected_area = PI * (r1 + r2) * slant + PI * (r1 * r1 + r2 * r2);
    assert!(
        (m.report.volume.unwrap() - expected_vol).abs() / expected_vol < 0.01,
        "frustum vol {} vs {expected_vol}",
        m.report.volume.unwrap()
    );
    assert!(
        (m.report.surface_area - expected_area).abs() / expected_area < 0.01,
        "frustum area {} vs {expected_area}",
        m.report.surface_area
    );
}

#[test]
fn test_sphere_pole_cap_loop_and_hemisphere() {
    // Upper hemisphere of radius R = 2.0: pole loop closes cleanly at +PI/2!
    let r = 2.0;
    let sat = format!(
        "\
700 0 1 0
@16 nimer-cad-solids @8 ACIS 7.0 @24 Wed Dec 30 00:00:00 2026
1000.0 1e-06 1e-10
-0 body $-1 $1 $-1 $-1 #
-1 lump $-1 $-1 $2 $0 #
-2 shell $-1 $-1 $-1 $3 $-1 $1 #
-3 face $-1 $4 $5 $2 $-1 $6 forward single #
-4 face $-1 $-1 $7 $2 $-1 $8 forward single #
-5 loop $-1 $-1 $9 $3 #
-6 sphere-surface $-1 0 0 0 {r} I I 1 0 0 0 0 1 forward_v I I I I #
-7 loop $-1 $-1 $10 $4 #
-8 plane-surface $-1 0 0 0 0 0 -1 0 1 0 forward_v I I I I #
-9 coedge $-1 $9 $9 $10 $11 forward $5 $-1 #
-10 coedge $-1 $10 $10 $9 $11 reversed $7 $-1 #
-11 edge $-1 $12 0.0 $12 {TAU} $9 $13 forward #
-12 vertex $-1 $11 $14 #
-13 ellipse-curve $-1 0 0 0 0 0 1 {r} 0 0 1 I I #
-14 point $-1 {r} 0 0 #
End-of-ACIS-data
"
    );
    let (doc, _) = read_sat_str(&sat).expect("read hemisphere SAT");
    let opts = TessellationOptions {
        chord_tol: 0.002,
        angle_tol_rad: 0.1,
        max_subdivisions: 64,
    };
    let m = &tessellate_document(&doc, &opts).unwrap()[0];
    assert_eq!(m.report.faces_drawn, 2);
    assert_eq!(m.report.faces_failed, 0);
    assert!(m.report.is_closed);
    let expected_vol = (2.0 / 3.0) * PI * r * r * r;
    let expected_area = 3.0 * PI * r * r;
    assert!(
        (m.report.volume.unwrap() - expected_vol).abs() / expected_vol < 0.015,
        "hemisphere vol {} vs {expected_vol}",
        m.report.volume.unwrap()
    );
    assert!(
        (m.report.surface_area - expected_area).abs() / expected_area < 0.015,
        "hemisphere area {} vs {expected_area}",
        m.report.surface_area
    );
}

#[test]
fn test_torus_vortex_negative_minor_and_partial_u_periodic_elbow() {
    let opts = TessellationOptions {
        chord_tol: 0.003,
        angle_tol_rad: 0.12,
        max_subdivisions: 48,
    };

    // 1. Vortex/spindle torus (|minor_radius| > major_radius) with negative minor radius
    let mut vortex_doc = AcisDocument::new(AcisHeader::default());
    vortex_doc.push_record(EntityKind::Body(BodyData {
        lump: Some(1),
        wire: None,
        transform: None,
    }));
    vortex_doc.push_record(EntityKind::Lump(LumpData {
        next_lump: None,
        shell: Some(2),
        body: Some(0),
    }));
    vortex_doc.push_record(EntityKind::Shell(ShellData {
        next_shell: None,
        subshell: None,
        face: Some(3),
        wire: None,
        lump: Some(1),
    }));
    vortex_doc.push_record(EntityKind::Face(FaceData {
        next_face: None,
        loop_ref: None,
        shell: Some(2),
        subshell: None,
        surface: Some(4),
        sense: Sense::Forward,
        sidedness: Sidedness::Double,
        stored_wireframe: Vec::new(),
    }));
    vortex_doc.push_record(EntityKind::TorusSurface(TorusSurfaceData {
        center: [0.0, 0.0, 0.0],
        normal: [0.0, 0.0, 1.0],
        major_radius: 0.2,
        minor_radius: -0.385,
        uv_oridir: [1.0, 0.0, 0.0],
        reverse_v: false,
    }));
    let (v_sab, _) = write_sab(&vortex_doc).unwrap();
    let (v_rt, _) = read_sab(&v_sab).unwrap();
    let m_v = &tessellate_document(&v_rt, &opts).unwrap()[0];
    assert_eq!(m_v.report.faces_drawn, 1);
    assert_eq!(m_v.report.faces_failed, 0);
    assert!(m_v.report.surface_area > 0.5 && m_v.report.surface_area.is_finite());

    // 2. Partial 90-degree torus elbow defined by two `u`-periodic minor-circle loops
    let r_maj = 3.0;
    let r_min = 0.5;
    let mut elbow = AcisDocument::new(AcisHeader::default());
    elbow.push_record(EntityKind::Body(BodyData {
        lump: Some(1),
        wire: None,
        transform: None,
    })); // 0
    elbow.push_record(EntityKind::Lump(LumpData {
        next_lump: None,
        shell: Some(2),
        body: Some(0),
    })); // 1
    elbow.push_record(EntityKind::Shell(ShellData {
        next_shell: None,
        subshell: None,
        face: Some(3),
        wire: None,
        lump: Some(1),
    })); // 2
    elbow.push_record(EntityKind::Face(FaceData {
        next_face: None,
        loop_ref: Some(4),
        shell: Some(2),
        subshell: None,
        surface: Some(6),
        sense: Sense::Forward,
        sidedness: Sidedness::Double,
        stored_wireframe: Vec::new(),
    })); // 3
    elbow.push_record(EntityKind::Loop(LoopData {
        next_loop: Some(5),
        coedge: Some(7),
        face: Some(3),
    })); // 4 (v=0 end ring)
    elbow.push_record(EntityKind::Loop(LoopData {
        next_loop: None,
        coedge: Some(8),
        face: Some(3),
    })); // 5 (v=PI/2 end ring)
    elbow.push_record(EntityKind::TorusSurface(TorusSurfaceData {
        center: [0.0, 0.0, 0.0],
        normal: [0.0, 0.0, 1.0],
        major_radius: r_maj,
        minor_radius: r_min,
        uv_oridir: [1.0, 0.0, 0.0],
        reverse_v: false,
    })); // 6
    elbow.push_record(EntityKind::Coedge(CoedgeData {
        next_coedge: Some(7),
        prev_coedge: Some(7),
        partner_coedge: None,
        edge: Some(9),
        sense: Sense::Forward,
        owner_loop_or_wire: Some(4),
        pcurve: None,
    })); // 7
    elbow.push_record(EntityKind::Coedge(CoedgeData {
        next_coedge: Some(8),
        prev_coedge: Some(8),
        partner_coedge: None,
        edge: Some(10),
        sense: Sense::Reversed,
        owner_loop_or_wire: Some(5),
        pcurve: None,
    })); // 8
    elbow.push_record(EntityKind::Edge(EdgeData {
        start_vertex: Some(11),
        start_param: Some(0.0),
        end_vertex: Some(11),
        end_param: Some(TAU),
        coedge: Some(7),
        curve: Some(13),
        sense: Sense::Forward,
    })); // 9
    elbow.push_record(EntityKind::Edge(EdgeData {
        start_vertex: Some(12),
        start_param: Some(0.0),
        end_vertex: Some(12),
        end_param: Some(TAU),
        coedge: Some(8),
        curve: Some(14),
        sense: Sense::Forward,
    })); // 10
    elbow.push_record(EntityKind::Vertex(VertexData {
        coedge_or_edge: Some(9),
        point: Some(15),
    })); // 11
    elbow.push_record(EntityKind::Vertex(VertexData {
        coedge_or_edge: Some(10),
        point: Some(16),
    })); // 12
    elbow.push_record(EntityKind::EllipseCurve(EllipseCurveData {
        center: [r_maj, 0.0, 0.0],
        normal: [0.0, 1.0, 0.0],
        major_axis: [r_min, 0.0, 0.0],
        radius_ratio: 1.0,
        param_range: None,
    })); // 13
    elbow.push_record(EntityKind::EllipseCurve(EllipseCurveData {
        center: [0.0, r_maj, 0.0],
        normal: [-1.0, 0.0, 0.0],
        major_axis: [0.0, r_min, 0.0],
        radius_ratio: 1.0,
        param_range: None,
    })); // 14
    elbow.push_record(EntityKind::Point(PointData {
        coords: [r_maj + r_min, 0.0, 0.0],
    })); // 15
    elbow.push_record(EntityKind::Point(PointData {
        coords: [0.0, r_maj + r_min, 0.0],
    })); // 16

    let m_e = &tessellate_document(&elbow, &opts).unwrap()[0];
    assert_eq!(m_e.report.faces_drawn, 1);
    assert_eq!(m_e.report.faces_failed, 0);
    // 1/4 of full torus area `4 * PI^2 * R * r` = `PI^2 * R * r`
    let expected_elbow_area = PI * PI * r_maj * r_min;
    assert!(
        (m_e.report.surface_area - expected_elbow_area).abs() / expected_elbow_area < 0.02,
        "elbow area {} vs {expected_elbow_area}",
        m_e.report.surface_area
    );
}

#[test]
fn test_nurbs_exact_spl_sur_nonsquare_and_ref_backreference() {
    use nimer_cad_solids::sab::{
        TAG_DOUBLE, TAG_ENUM_LONG, TAG_FALSE, TAG_IDENT, TAG_LONG, TAG_POINTER, TAG_RECORD_END,
        TAG_SUBTYPE_CLOSE, TAG_SUBTYPE_IDENT, TAG_SUBTYPE_OPEN, TAG_TRUE, TAG_UTF8_U8,
    };

    // Synthesize a non-square 5x4 rational `exact_spl_sur` (nu=5, nv=4, deg 3x3) using ASM SAB v2 encoding:
    // - `nurbs` + `both` rationality marker
    // - double-count-first knot header (`num_knots_u=3, num_knots_v=2`)
    // - `v`-outer, `u`-inner control net order
    // - followed by a second `spline-surface` referencing `{ ref 0 }`!
    let push_s8 = |buf: &mut Vec<u8>, tag: u8, s: &str| {
        buf.push(tag);
        buf.push(s.len() as u8);
        buf.extend_from_slice(s.as_bytes());
    };
    let push_ptr = |buf: &mut Vec<u8>, p: i32| {
        buf.push(TAG_POINTER);
        buf.extend_from_slice(&p.to_le_bytes());
    };
    let push_i32 = |buf: &mut Vec<u8>, v: i32| {
        buf.push(TAG_LONG);
        buf.extend_from_slice(&v.to_le_bytes());
    };
    let push_enum = |buf: &mut Vec<u8>, v: i32| {
        buf.push(TAG_ENUM_LONG);
        buf.extend_from_slice(&v.to_le_bytes());
    };
    let push_f64 = |buf: &mut Vec<u8>, v: f64| {
        buf.push(TAG_DOUBLE);
        buf.extend_from_slice(&v.to_le_bytes());
    };

    let mut raw = Vec::new();
    raw.extend_from_slice(b"ASM BinaryFile4");
    raw.extend_from_slice(&22300u32.to_le_bytes());
    raw.extend_from_slice(&7u32.to_le_bytes());
    raw.extend_from_slice(&1u32.to_le_bytes());
    raw.extend_from_slice(&0u32.to_le_bytes());
    push_s8(&mut raw, TAG_UTF8_U8, "synth-nurbs");
    push_s8(&mut raw, TAG_UTF8_U8, "ASM 223.0");
    push_s8(&mut raw, TAG_UTF8_U8, "Wed Dec 30 00:00:00 2026");
    push_f64(&mut raw, 1.0);
    push_f64(&mut raw, 1e-6);
    push_f64(&mut raw, 1e-10);

    // $0 body -> lump=$1
    push_s8(&mut raw, TAG_IDENT, "body");
    push_ptr(&mut raw, -1);
    push_i32(&mut raw, -1);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, 1);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, -1);
    raw.push(TAG_RECORD_END);
    // $1 lump -> shell=$2, body=$0
    push_s8(&mut raw, TAG_IDENT, "lump");
    push_ptr(&mut raw, -1);
    push_i32(&mut raw, -1);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, 2);
    push_ptr(&mut raw, 0);
    raw.push(TAG_RECORD_END);
    // $2 shell -> face=$3, lump=$1
    push_s8(&mut raw, TAG_IDENT, "shell");
    push_ptr(&mut raw, -1);
    push_i32(&mut raw, -1);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, 3);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, 1);
    raw.push(TAG_RECORD_END);
    // $3 face -> next=$4, surf=$5
    push_s8(&mut raw, TAG_IDENT, "face");
    push_ptr(&mut raw, -1);
    push_i32(&mut raw, -1);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, 4);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, 2);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, 5);
    raw.push(TAG_FALSE);
    raw.push(TAG_TRUE);
    raw.push(TAG_RECORD_END);
    // $4 face -> next=$-1, surf=$6 (`{ ref 0 }`!)
    push_s8(&mut raw, TAG_IDENT, "face");
    push_ptr(&mut raw, -1);
    push_i32(&mut raw, -1);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, 2);
    push_ptr(&mut raw, -1);
    push_ptr(&mut raw, 6);
    raw.push(TAG_FALSE);
    raw.push(TAG_TRUE);
    raw.push(TAG_RECORD_END);

    // $5 spline-surface: `exact_spl_sur`, 5x4 rational (`nurbs` + `both`), double-count knots (3, 2)
    push_s8(&mut raw, TAG_SUBTYPE_IDENT, "spline");
    push_s8(&mut raw, TAG_IDENT, "surface");
    push_ptr(&mut raw, -1);
    push_i32(&mut raw, -1);
    push_ptr(&mut raw, -1);
    raw.push(TAG_FALSE);
    raw.push(TAG_SUBTYPE_OPEN);
    push_s8(&mut raw, TAG_IDENT, "exact_spl_sur");
    push_i32(&mut raw, 20900);
    push_enum(&mut raw, 0);
    push_s8(&mut raw, TAG_IDENT, "nurbs");
    push_i32(&mut raw, 3);
    push_i32(&mut raw, 3);
    push_s8(&mut raw, TAG_IDENT, "both");
    push_enum(&mut raw, 0);
    push_enum(&mut raw, 0);
    push_enum(&mut raw, 0);
    push_enum(&mut raw, 0);
    push_i32(&mut raw, 3); // num_knots_u: (0,3),(0.5,1),(1,3) -> sum=7 -> nu = 7+1-3 = 5
    push_i32(&mut raw, 2); // num_knots_v: (0,3),(1,3) -> sum=6 -> nv = 6+1-3 = 4
    push_f64(&mut raw, 0.0);
    push_i32(&mut raw, 3);
    push_f64(&mut raw, 0.5);
    push_i32(&mut raw, 1);
    push_f64(&mut raw, 1.0);
    push_i32(&mut raw, 3);
    push_f64(&mut raw, 0.0);
    push_i32(&mut raw, 3);
    push_f64(&mut raw, 1.0);
    push_i32(&mut raw, 3);
    for iv in 0..4usize {
        for iu in 0..5usize {
            let x = iu as f64;
            let y = iv as f64;
            let z = if (1..=3).contains(&iu) && (1..=2).contains(&iv) {
                1.5
            } else {
                0.0
            };
            push_f64(&mut raw, x);
            push_f64(&mut raw, y);
            push_f64(&mut raw, z);
            push_f64(&mut raw, if z > 0.0 { 1.5 } else { 1.0 });
        }
    }
    push_f64(&mut raw, 0.0);
    raw.push(TAG_SUBTYPE_CLOSE);
    raw.push(TAG_FALSE);
    raw.push(TAG_FALSE);
    raw.push(TAG_FALSE);
    raw.push(TAG_FALSE);
    raw.push(TAG_RECORD_END);

    // $6 spline-surface: `{ ref 0 }` resolving to $5's `exact_spl_sur`!
    push_s8(&mut raw, TAG_SUBTYPE_IDENT, "spline");
    push_s8(&mut raw, TAG_IDENT, "surface");
    push_ptr(&mut raw, -1);
    push_i32(&mut raw, -1);
    push_ptr(&mut raw, -1);
    raw.push(TAG_FALSE);
    raw.push(TAG_SUBTYPE_OPEN);
    push_s8(&mut raw, TAG_IDENT, "ref");
    push_i32(&mut raw, 0);
    raw.push(TAG_SUBTYPE_CLOSE);
    raw.push(TAG_FALSE);
    raw.push(TAG_FALSE);
    raw.push(TAG_FALSE);
    raw.push(TAG_FALSE);
    raw.push(TAG_RECORD_END);

    push_s8(&mut raw, TAG_IDENT, "End-of-ASM-data");

    let (doc, rep) = read_solid_bytes(&raw).expect("read non-square NURBS + ref");
    assert_eq!(rep.counts.kept_opaque, 0);
    match &doc.records[5].kind {
        EntityKind::SplineSurface(sp) => {
            assert_eq!(sp.poles.len(), 5);
            assert_eq!(sp.poles[0].len(), 4);
            assert!((sp.poles[4][3][0] - 4.0).abs() < 1e-12);
            assert!((sp.poles[4][3][1] - 3.0).abs() < 1e-12);
        }
        other => panic!("expected SplineSurface on $5, got {other:?}"),
    }
    assert!(matches!(doc.records[6].kind, EntityKind::SplineSurface(_)));
    let m = &tessellate_document(&doc, &TessellationOptions::default()).unwrap()[0];
    assert_eq!(m.report.faces_drawn, 2);
    assert_eq!(m.report.faces_failed, 0);
    assert!(m.report.aabb.max[0] > 3.9 && m.report.aabb.max[1] > 2.9 && m.report.aabb.max[2] > 0.5);
}
