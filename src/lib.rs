//! # `nimer-cad-solids`
//!
//! Clean-room ACIS SAT/SAB (including R13–R15 `0x5F` XOR-masked SAT and v400–v22300+ binary SAB/ASM)
//! 3D solid reader, exact-predicate shared-edge watertight NURBS & analytic tessellator, 3D plane
//! sectioner, Weiler radial-edge `FaceSet` converter, and simple solid writer in Rust and WebAssembly.
//!
//! Licensed under Apache-2.0.

pub mod cdt;
pub mod decode;
pub mod error;
pub mod eval;
pub mod export;
pub mod faceset;
pub mod math;
pub mod model;
pub mod report;
pub mod sab;
pub mod sat;
pub mod section;
pub mod tessellate;
pub mod writer;

#[cfg(feature = "wasm")]
pub mod wasm;

pub use error::SolidError;
pub use export::{export_glb, export_obj};
pub use faceset::{
    compose_body_transform, convert_to_faceset, rotate_body, scale_body, translate_body,
    RadialEdge, RadialEdgeUse, RadialFace, RadialFaceSet, SmartRecipe,
};
pub use math::{Aabb3, AffineTransform3};
pub use model::{
    AcisDocument, AcisHeader, BodyData, CoedgeData, ConeSurfaceData, EdgeData, EllipseCurveData,
    EntityKind, EntityRecord, FaceData, IntcurveCurveData, LoopData, LumpData, ParamClosure,
    PcurveData, PlaneSurfaceData, PointData, PoleSingularity, RecordRef, RecordToken, Sense,
    ShellData, Sidedness, SphereSurfaceData, SplineSurfaceData, StraightCurveData, StreamFormat,
    SubshellData, TorusSurfaceData, TransformData, UnknownRecord, VertexData, WireData,
};
pub use report::{
    FaceFallbackReport, FileReport, ReportCounts, ReportItem, ReportStatus, SolidReport,
    CODEC_NAME, CODEC_VERSION,
};
pub use sab::{is_sab_bytes, read_sab};
pub use sat::{decode_maybe_masked_sat, encode_xor_sat, read_sat_bytes, read_sat_str};
pub use section::{section_by_plane, SectionLoop, SectionResult};
pub use tessellate::{
    is_triangle_mesh_watertight, tessellate_body, tessellate_document, RenderBatch3D,
    TessellatedMesh, TessellationOptions,
};
pub use writer::{build_box, build_cylinder, build_extrusion, write_sab, write_sat};

/// Auto-detects binary SAB/ASM (`ACIS BinaryFile` / `ASM BinaryFile`), plain-text SAT,
/// or R13–R15 `0x5F` XOR-masked SAT from `bytes` and parses the full record graph + `FileReport`.
pub fn read_solid_bytes(bytes: &[u8]) -> Result<(AcisDocument, FileReport), SolidError> {
    if is_sab_bytes(bytes) {
        read_sab(bytes)
    } else {
        read_sat_bytes(bytes)
    }
}
