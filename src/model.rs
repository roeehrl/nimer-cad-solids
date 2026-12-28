use crate::math::AffineTransform3;
use serde::{Deserialize, Serialize};

/// 0-based index into `AcisDocument::records`, or `None` for ACIS null pointer `$-1`.
pub type RecordRef = Option<usize>;

/// Orientation sense (`forward` vs `reversed`) on ACIS `face`, `coedge`, `edge`, `spline-surface`, `intcurve-curve`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Sense {
    Forward,
    Reversed,
}

impl Sense {
    pub fn flip(self) -> Self {
        match self {
            Sense::Forward => Sense::Reversed,
            Sense::Reversed => Sense::Forward,
        }
    }

    pub fn as_sat_str(self) -> &'static str {
        match self {
            Sense::Forward => "forward",
            Sense::Reversed => "reversed",
        }
    }
}

/// Face sidedness (`single` solid boundary vs `double` sheet/region face).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Sidedness {
    Single,
    Double,
}

impl Sidedness {
    pub fn as_sat_str(self) -> &'static str {
        match self {
            Sidedness::Single => "single",
            Sidedness::Double => "double",
        }
    }
}

/// Parameter closure classification on NURBS curves/surfaces.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ParamClosure {
    Open,
    Closed,
    Periodic,
}

/// Pole singularity flag along a NURBS surface boundary (`none`, `low`, `high`, `both`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PoleSingularity {
    None,
    Low,
    High,
    Both,
}

/// Source format detected or requested for an `AcisDocument`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum StreamFormat {
    /// Standard plain-text ACIS SAT.
    Sat,
    /// R13–R15 `0x5F` XOR-masked SAT text.
    SatXor,
    /// Binary ACIS SAB (`ACIS BinaryFile`).
    Sab,
    /// Binary or text ShapeManager ASM (`ASM BinaryFile` / ASM header).
    Asm,
}

impl StreamFormat {
    pub fn as_str(self) -> &'static str {
        match self {
            StreamFormat::Sat => "sat",
            StreamFormat::SatXor => "sat_xor",
            StreamFormat::Sab => "sab",
            StreamFormat::Asm => "asm",
        }
    }
}

/// Header metadata of a SAT, SAB, or ASM solid stream.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AcisHeader {
    /// Format version integer (e.g., `400`, `700`, `20800`, `21200`, `21500`, `21800`, `22300`).
    pub version: u32,
    /// Declared record count (0 if uncounted in stream).
    pub num_records: usize,
    /// Declared top-level body/entity count.
    pub num_entities: usize,
    /// Flags / history indicator (`0` in standard bodies).
    pub flags: u32,
    /// Producer identifier string.
    pub product_id: String,
    /// Format version string (e.g. `"ACIS 7.0"` or `"ASM 223.0"`).
    pub acis_version: String,
    /// Creation timestamp string.
    pub date: String,
    /// Millimetres per model unit (`1.0` for mm, `1000.0` for m, `25.4` for inch).
    pub mm_per_unit: f64,
    /// Absolute positional resolution (`resabs`, typically `1e-6`).
    pub resabs: f64,
    /// Normal / angular resolution (`resnor`, typically `1e-10`).
    pub resnor: f64,
    /// Stream container variant.
    pub format: StreamFormat,
}

impl Default for AcisHeader {
    fn default() -> Self {
        Self {
            version: 700,
            num_records: 0,
            num_entities: 1,
            flags: 0,
            product_id: "nimer-cad-solids".to_string(),
            acis_version: "ACIS 7.0".to_string(),
            date: "Sun Dec 28 00:00:00 2026".to_string(),
            mm_per_unit: 1000.0,
            resabs: 1.0e-6,
            resnor: 1.0e-10,
            format: StreamFormat::Sat,
        }
    }
}

/// Low-level lossless token preserved inside `UnknownRecord` (and produced by SAT/SAB lexers).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum RecordToken {
    Ident(String),
    StringLit(String),
    Int(i64),
    Float(f64),
    Pointer(i64),
    Bool(bool),
    /// `{` subtype block open.
    BraceOpen,
    /// `}` subtype block close.
    BraceClose,
    /// Compact 3D position tag from SAB (`0x14`).
    Position([f64; 3]),
    /// Compact 3D vector tag from SAB (`0x15` / `0x16`).
    Vector([f64; 3]),
}

/// Complete record graph of an ACIS SAT/SAB or ASM solid stream.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AcisDocument {
    pub header: AcisHeader,
    pub records: Vec<EntityRecord>,
}

impl AcisDocument {
    pub fn new(header: AcisHeader) -> Self {
        Self {
            header,
            records: Vec::new(),
        }
    }

    pub fn push_record(&mut self, kind: EntityKind) -> usize {
        let id = self.records.len();
        self.records.push(EntityRecord {
            id,
            attrib: None,
            entity_tag: None,
            kind,
        });
        id
    }

    pub fn get(&self, r: RecordRef) -> Option<&EntityRecord> {
        r.and_then(|idx| self.records.get(idx))
    }

    pub fn get_mut(&mut self, r: RecordRef) -> Option<&mut EntityRecord> {
        r.and_then(|idx| self.records.get_mut(idx))
    }

    /// Returns indices of all `Body` records in the document.
    pub fn body_ids(&self) -> Vec<usize> {
        self.records
            .iter()
            .filter_map(|r| matches!(r.kind, EntityKind::Body(_)).then_some(r.id))
            .collect()
    }

    /// Count of unrecognized/opaque attribute or custom records retained losslessly.
    pub fn unknown_record_count(&self) -> usize {
        self.records
            .iter()
            .filter(|r| matches!(r.kind, EntityKind::Unknown(_)))
            .count()
    }
}

/// A single indexed record in `AcisDocument::records`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EntityRecord {
    pub id: usize,
    /// Attribute list head pointer (`$attrib`).
    pub attrib: RecordRef,
    /// Optional v1200+ / ASM entity history ID integer.
    pub entity_tag: Option<i64>,
    pub kind: EntityKind,
}

/// Typed topological & geometric ACIS/ASM entities plus lossless `Unknown` fallback.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum EntityKind {
    Body(BodyData),
    Lump(LumpData),
    Shell(ShellData),
    Subshell(SubshellData),
    Face(FaceData),
    Wire(WireData),
    Loop(LoopData),
    Coedge(CoedgeData),
    Edge(EdgeData),
    Vertex(VertexData),
    Transform(TransformData),
    Point(PointData),
    StraightCurve(StraightCurveData),
    EllipseCurve(EllipseCurveData),
    IntcurveCurve(IntcurveCurveData),
    Pcurve(PcurveData),
    PlaneSurface(PlaneSurfaceData),
    ConeSurface(ConeSurfaceData),
    SphereSurface(SphereSurfaceData),
    TorusSurface(TorusSurfaceData),
    SplineSurface(SplineSurfaceData),
    Unknown(UnknownRecord),
}

impl EntityKind {
    pub fn type_name(&self) -> &str {
        match self {
            EntityKind::Body(_) => "body",
            EntityKind::Lump(_) => "lump",
            EntityKind::Shell(_) => "shell",
            EntityKind::Subshell(_) => "subshell",
            EntityKind::Face(_) => "face",
            EntityKind::Wire(_) => "wire",
            EntityKind::Loop(_) => "loop",
            EntityKind::Coedge(_) => "coedge",
            EntityKind::Edge(_) => "edge",
            EntityKind::Vertex(_) => "vertex",
            EntityKind::Transform(_) => "transform",
            EntityKind::Point(_) => "point",
            EntityKind::StraightCurve(_) => "straight-curve",
            EntityKind::EllipseCurve(_) => "ellipse-curve",
            EntityKind::IntcurveCurve(_) => "intcurve-curve",
            EntityKind::Pcurve(_) => "pcurve",
            EntityKind::PlaneSurface(_) => "plane-surface",
            EntityKind::ConeSurface(_) => "cone-surface",
            EntityKind::SphereSurface(_) => "sphere-surface",
            EntityKind::TorusSurface(_) => "torus-surface",
            EntityKind::SplineSurface(_) => "spline-surface",
            EntityKind::Unknown(u) => &u.type_name,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BodyData {
    pub lump: RecordRef,
    pub wire: RecordRef,
    pub transform: RecordRef,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LumpData {
    pub next_lump: RecordRef,
    pub shell: RecordRef,
    pub body: RecordRef,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ShellData {
    pub next_shell: RecordRef,
    pub subshell: RecordRef,
    pub face: RecordRef,
    pub wire: RecordRef,
    pub lump: RecordRef,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SubshellData {
    pub parent: RecordRef,
    pub next_subshell: RecordRef,
    pub child_subshell: RecordRef,
    pub face: RecordRef,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FaceData {
    pub next_face: RecordRef,
    pub loop_ref: RecordRef,
    pub shell: RecordRef,
    pub subshell: RecordRef,
    pub surface: RecordRef,
    pub sense: Sense,
    pub sidedness: Sidedness,
    /// Optional stored wireframe polylines attached from DWG 3DSOLID entity wireframe data,
    /// used when surface trimming/evaluation fails (`DESIGN.md` §§5, 6).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub stored_wireframe: Vec<Vec<[f64; 3]>>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct WireData {
    pub next_wire: RecordRef,
    pub coedge: RecordRef,
    pub owner: RecordRef,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LoopData {
    pub next_loop: RecordRef,
    pub coedge: RecordRef,
    pub face: RecordRef,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CoedgeData {
    pub next_coedge: RecordRef,
    pub prev_coedge: RecordRef,
    pub partner_coedge: RecordRef,
    pub edge: RecordRef,
    pub sense: Sense,
    pub owner_loop_or_wire: RecordRef,
    pub pcurve: RecordRef,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EdgeData {
    pub start_vertex: RecordRef,
    pub start_param: Option<f64>,
    pub end_vertex: RecordRef,
    pub end_param: Option<f64>,
    pub coedge: RecordRef,
    pub curve: RecordRef,
    pub sense: Sense,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VertexData {
    pub coedge_or_edge: RecordRef,
    pub point: RecordRef,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TransformData {
    pub affine: AffineTransform3,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PointData {
    pub coords: [f64; 3],
}

/// Infinite line `C(t) = root + t * dir`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StraightCurveData {
    pub root: [f64; 3],
    pub dir: [f64; 3],
    pub param_range: Option<[f64; 2]>,
}

/// Circle or ellipse `C(t) = center + cos(t) * major_axis + sin(t) * ratio * (unit_normal × major_axis)`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EllipseCurveData {
    pub center: [f64; 3],
    pub normal: [f64; 3],
    pub major_axis: [f64; 3],
    pub radius_ratio: f64,
    pub param_range: Option<[f64; 2]>,
}

/// 3D interpolated / rational B-spline curve (`intcurve-curve`), optionally carrying surface pcurves.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct IntcurveCurveData {
    pub subtype: String,
    pub sense: Sense,
    pub degree: usize,
    pub rational: bool,
    pub closure: ParamClosure,
    /// Flat non-decreasing knot vector of length `poles.len() + degree + 1`.
    pub knots: Vec<f64>,
    /// Original `(knot, multiplicity)` pairs for lossless re-serialization.
    pub knot_mults: Vec<(f64, usize)>,
    pub poles: Vec<[f64; 3]>,
    pub weights: Option<Vec<f64>>,
    pub surface1: RecordRef,
    pub surface2: RecordRef,
    pub fit_tol: f64,
}

/// 2D parameter-space curve (`pcurve`) on a host surface.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PcurveData {
    pub subtype: String,
    pub sense: Sense,
    pub degree: usize,
    pub rational: bool,
    pub closure: ParamClosure,
    pub knots: Vec<f64>,
    pub knot_mults: Vec<(f64, usize)>,
    pub poles_uv: Vec<[f64; 2]>,
    pub weights: Option<Vec<f64>>,
    pub surface: RecordRef,
    pub offset_uv: [f64; 2],
}

/// Planar surface `S(u, v) = root + u * u_dir + v * v_dir`
/// where `v_dir = ±(normal × u_dir)` (`reverse_v` flips `v_dir`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PlaneSurfaceData {
    pub root: [f64; 3],
    pub normal: [f64; 3],
    pub u_dir: [f64; 3],
    pub reverse_v: bool,
}

/// Cone or cylinder (`sin_angle == 0.0` is a cylinder!).
/// Cross-section at `u = 0` is centered at `root` with semi-major `major_axis` and ratio `radius_ratio`.
/// Along axial parameter `u`, radius scales as `r_factor(u) = 1.0 + (sin_angle / (|major_axis| * cos_angle)) * (u * u_scale)`
/// (or linear slant `root + (u * cos_angle) * unit_axis + (1 + u * sin_angle / R0) * radial(v)`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ConeSurfaceData {
    pub root: [f64; 3],
    pub axis: [f64; 3],
    pub major_axis: [f64; 3],
    pub radius_ratio: f64,
    pub cos_angle: f64,
    pub sin_angle: f64,
    pub u_scale: f64,
    pub reverse_v: bool,
}

/// Spherical surface `S(u, v)` with latitude `u ∈ [-π/2, π/2]` toward `pole_dir`
/// and longitude `v ∈ [-π, π]` starting at `uv_oridir`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SphereSurfaceData {
    pub center: [f64; 3],
    pub radius: f64,
    pub uv_oridir: [f64; 3],
    pub pole_dir: [f64; 3],
    pub reverse_v: bool,
}

/// Toroidal surface `S(u, v)` around `center` and `normal` with `major_radius` and `minor_radius`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TorusSurfaceData {
    pub center: [f64; 3],
    pub normal: [f64; 3],
    pub major_radius: f64,
    pub minor_radius: f64,
    pub uv_oridir: [f64; 3],
    pub reverse_v: bool,
}

/// Rational or polynomial tensor-product NURBS surface (`spline-surface`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SplineSurfaceData {
    pub subtype: String,
    pub sense: Sense,
    pub degree_u: usize,
    pub degree_v: usize,
    pub rational_u: bool,
    pub rational_v: bool,
    pub closure_u: ParamClosure,
    pub closure_v: ParamClosure,
    pub singularity_u: PoleSingularity,
    pub singularity_v: PoleSingularity,
    pub knots_u: Vec<f64>,
    pub knots_v: Vec<f64>,
    pub knot_mults_u: Vec<(f64, usize)>,
    pub knot_mults_v: Vec<(f64, usize)>,
    /// Control net indexed `[u_idx][v_idx]`.
    pub poles: Vec<Vec<[f64; 3]>>,
    pub weights: Option<Vec<Vec<f64>>>,
    pub fit_tol: f64,
}

/// Unrecognized attribute, custom entity, or future ACIS/ASM record preserved verbatim.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct UnknownRecord {
    pub type_name: String,
    /// Remaining tokens after `$attrib` (and optional `entity_tag`) up to `#`.
    pub raw_tokens: Vec<RecordToken>,
}
