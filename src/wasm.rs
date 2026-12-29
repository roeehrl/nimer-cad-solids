use crate::export::export_glb;
use crate::faceset::{convert_to_faceset, rotate_body, scale_body, translate_body};
use crate::read_solid_bytes;
use crate::section::section_by_plane;
use crate::tessellate::{tessellate_document, TessellationOptions};
use crate::writer::{build_box, build_cylinder, build_extrusion, write_sab, write_sat};
use serde::{Deserialize, Serialize};
use wasm_bindgen::prelude::*;

fn to_js_err(e: impl std::fmt::Display) -> JsValue {
    JsValue::from_str(&e.to_string())
}

fn parse_opts(options_json: Option<String>) -> Result<TessellationOptions, JsValue> {
    match options_json {
        Some(s) if !s.trim().is_empty() => serde_json::from_str(&s).map_err(to_js_err),
        _ => Ok(TessellationOptions::default()),
    }
}

#[derive(Serialize)]
struct InspectEnvelope {
    header: crate::model::AcisHeader,
    record_count: usize,
    body_ids: Vec<usize>,
    unknown_record_count: usize,
    file_report: crate::report::FileReport,
}

#[derive(Serialize)]
struct TessellateEnvelope {
    file_report: crate::report::FileReport,
    bodies: Vec<crate::tessellate::TessellatedMesh>,
}

#[derive(Deserialize)]
struct ExtrusionSpec {
    outer: Vec<[f64; 2]>,
    #[serde(default)]
    holes: Vec<Vec<[f64; 2]>>,
    height: f64,
    #[serde(default)]
    translate: Option<[f64; 3]>,
    #[serde(default)]
    rotate_axis_angle: Option<([f64; 3], [f64; 3], f64)>,
    #[serde(default)]
    scale: Option<([f64; 3], f64)>,
}

/// Inspects a SAT (plain or 0x5F XOR-masked) or SAB/ASM byte buffer and returns JSON metadata + `FileReport`.
#[wasm_bindgen]
pub fn wasm_inspect_solid(bytes: &[u8]) -> Result<String, JsValue> {
    let (doc, file_report) = read_solid_bytes(bytes).map_err(to_js_err)?;
    let env = InspectEnvelope {
        header: doc.header.clone(),
        record_count: doc.records.len(),
        body_ids: doc.body_ids(),
        unknown_record_count: doc.unknown_record_count(),
        file_report,
    };
    serde_json::to_string(&env).map_err(to_js_err)
}

/// Tessellates a SAT/SAB/ASM byte buffer and returns a JSON payload containing watertight meshes + `SolidReport` + `FileReport`.
#[wasm_bindgen]
pub fn wasm_tessellate_solid_json(
    bytes: &[u8],
    options_json: Option<String>,
) -> Result<String, JsValue> {
    let opts = parse_opts(options_json)?;
    let (doc, file_report) = read_solid_bytes(bytes).map_err(to_js_err)?;
    let bodies = tessellate_document(&doc, &opts).map_err(to_js_err)?;
    let env = TessellateEnvelope {
        file_report,
        bodies,
    };
    serde_json::to_string(&env).map_err(to_js_err)
}

/// Tessellates a SAT/SAB/ASM byte buffer directly into a binary glTF 2.0 (`.glb`) buffer for zero-overhead GPU upload.
#[wasm_bindgen]
pub fn wasm_tessellate_solid_glb(
    bytes: &[u8],
    options_json: Option<String>,
) -> Result<Vec<u8>, JsValue> {
    let opts = parse_opts(options_json)?;
    let (doc, _) = read_solid_bytes(bytes).map_err(to_js_err)?;
    let bodies = tessellate_document(&doc, &opts).map_err(to_js_err)?;
    Ok(export_glb(&bodies))
}

/// Slices the first body (or all bodies) in a SAT/SAB/ASM byte buffer by a 3D plane and returns JSON `Vec<SectionResult>`.
#[wasm_bindgen]
pub fn wasm_section_solid_json(
    bytes: &[u8],
    plane_origin: &[f64],
    plane_normal: &[f64],
    options_json: Option<String>,
) -> Result<String, JsValue> {
    if plane_origin.len() < 3 || plane_normal.len() < 3 {
        return Err(JsValue::from_str(
            "plane_origin and plane_normal must each have 3 f64 components",
        ));
    }
    let origin = [plane_origin[0], plane_origin[1], plane_origin[2]];
    let normal = [plane_normal[0], plane_normal[1], plane_normal[2]];
    let opts = parse_opts(options_json)?;
    let (doc, _) = read_solid_bytes(bytes).map_err(to_js_err)?;
    let meshes = tessellate_document(&doc, &opts).map_err(to_js_err)?;
    let mut sections = Vec::with_capacity(meshes.len());
    for m in &meshes {
        sections.push(section_by_plane(m, origin, normal).map_err(to_js_err)?);
    }
    serde_json::to_string(&sections).map_err(to_js_err)
}

/// Converts every solid body in a SAT/SAB/ASM buffer into a Weiler `RadialFaceSet` (`converted: true`) as JSON.
#[wasm_bindgen]
pub fn wasm_convert_to_faceset_json(
    bytes: &[u8],
    options_json: Option<String>,
) -> Result<String, JsValue> {
    let opts = parse_opts(options_json)?;
    let (doc, _) = read_solid_bytes(bytes).map_err(to_js_err)?;
    let mut out = Vec::new();
    for bid in doc.body_ids() {
        out.push(convert_to_faceset(&doc, bid, &opts).map_err(to_js_err)?);
    }
    serde_json::to_string(&out).map_err(to_js_err)
}

/// Builds a 3D box `[min, max]` and returns SAT v700 text.
#[wasm_bindgen]
pub fn wasm_write_box_sat(min_xyz: &[f64], max_xyz: &[f64]) -> Result<String, JsValue> {
    if min_xyz.len() < 3 || max_xyz.len() < 3 {
        return Err(JsValue::from_str(
            "min_xyz and max_xyz require 3 f64 values",
        ));
    }
    let doc = build_box(
        [min_xyz[0], min_xyz[1], min_xyz[2]],
        [max_xyz[0], max_xyz[1], max_xyz[2]],
    )
    .map_err(to_js_err)?;
    let (sat, _) = write_sat(&doc).map_err(to_js_err)?;
    Ok(sat)
}

/// Builds a 3D box `[min, max]` and returns binary SAB v21800 bytes.
#[wasm_bindgen]
pub fn wasm_write_box_sab(min_xyz: &[f64], max_xyz: &[f64]) -> Result<Vec<u8>, JsValue> {
    if min_xyz.len() < 3 || max_xyz.len() < 3 {
        return Err(JsValue::from_str(
            "min_xyz and max_xyz require 3 f64 values",
        ));
    }
    let doc = build_box(
        [min_xyz[0], min_xyz[1], min_xyz[2]],
        [max_xyz[0], max_xyz[1], max_xyz[2]],
    )
    .map_err(to_js_err)?;
    let (sab, _) = write_sab(&doc).map_err(to_js_err)?;
    Ok(sab)
}

/// Builds a 3D cylinder and returns binary SAB v21800 bytes.
#[wasm_bindgen]
pub fn wasm_write_cylinder_sab(
    center_xyz: &[f64],
    axis_xyz: &[f64],
    radius: f64,
    height: f64,
) -> Result<Vec<u8>, JsValue> {
    if center_xyz.len() < 3 || axis_xyz.len() < 3 {
        return Err(JsValue::from_str(
            "center_xyz and axis_xyz require 3 f64 values",
        ));
    }
    let doc = build_cylinder(
        [center_xyz[0], center_xyz[1], center_xyz[2]],
        [axis_xyz[0], axis_xyz[1], axis_xyz[2]],
        radius,
        height,
    )
    .map_err(to_js_err)?;
    let (sab, _) = write_sab(&doc).map_err(to_js_err)?;
    Ok(sab)
}

/// Builds a planar polygon extrusion (with optional holes and transforms) from JSON and returns SAT v700 or SAB v21800.
#[wasm_bindgen]
pub fn wasm_write_extrusion(spec_json: &str, binary_sab: bool) -> Result<Vec<u8>, JsValue> {
    let spec: ExtrusionSpec = serde_json::from_str(spec_json).map_err(to_js_err)?;
    let mut doc = build_extrusion(&spec.outer, &spec.holes, spec.height).map_err(to_js_err)?;
    if let Some((orig, axis, ang)) = spec.rotate_axis_angle {
        rotate_body(&mut doc, 0, orig, axis, ang).map_err(to_js_err)?;
    }
    if let Some((center, factor)) = spec.scale {
        scale_body(&mut doc, 0, center, factor).map_err(to_js_err)?;
    }
    if let Some(delta) = spec.translate {
        translate_body(&mut doc, 0, delta).map_err(to_js_err)?;
    }
    if binary_sab {
        let (sab, _) = write_sab(&doc).map_err(to_js_err)?;
        Ok(sab)
    } else {
        let (sat, _) = write_sat(&doc).map_err(to_js_err)?;
        Ok(sat.into_bytes())
    }
}
