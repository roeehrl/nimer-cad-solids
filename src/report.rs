use crate::math::Aabb3;
use serde::{Deserialize, Serialize};

/// Codec identifier used in `FileReport`.
pub const CODEC_NAME: &str = "nimer-cad-solids";
/// Crate version reported in `FileReport`.
pub const CODEC_VERSION: &str = env!("CARGO_PKG_VERSION");

/// Status classification of an entity or operation in `FileReport`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ReportStatus {
    Understood,
    KeptOpaque,
    Approximated,
    Lost,
}

/// Summary counts in `FileReport` (`ENGINE_SPEC.md` §3.1).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct ReportCounts {
    pub understood: usize,
    pub kept_opaque: usize,
    pub approximated: usize,
    pub lost: usize,
}

/// Single diagnostic item in `FileReport` (Hebrew first per repository rules).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ReportItem {
    pub status: ReportStatus,
    pub handle: String,
    pub entity_type: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sheet: Option<String>,
    pub message_he: String,
    pub message_en: String,
}

/// Shared `FileReport` produced on every read and write (`ENGINE_SPEC.md` §3.1).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct FileReport {
    pub codec: String,
    pub codec_version: String,
    pub format: String,
    pub format_version: String,
    pub operation: String,
    pub counts: ReportCounts,
    pub items: Vec<ReportItem>,
    pub font_substitutions: Vec<String>,
    pub warnings: Vec<String>,
}

impl FileReport {
    pub fn new(
        format: impl Into<String>,
        format_version: impl Into<String>,
        operation: impl Into<String>,
    ) -> Self {
        Self {
            codec: CODEC_NAME.to_string(),
            codec_version: CODEC_VERSION.to_string(),
            format: format.into(),
            format_version: format_version.into(),
            operation: operation.into(),
            counts: ReportCounts::default(),
            items: Vec::new(),
            font_substitutions: Vec::new(),
            warnings: Vec::new(),
        }
    }
}

/// Per-face fallback entry when a face fails trimming or surface evaluation and falls back to wireframe.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct FaceFallbackReport {
    pub face_record_id: usize,
    pub reason: String,
    pub polyline_count: usize,
    pub message_he: String,
    pub message_en: String,
}

/// Honest per-body evaluation & tessellation report (`DESIGN.md` §§5, 6).
/// Never pretends a partial solid is complete: compares `faces_expected` vs `faces_drawn`,
/// records wireframe fallbacks, and checks topological manifold closure.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SolidReport {
    pub body_record_id: usize,
    pub faces_expected: usize,
    pub faces_drawn: usize,
    pub faces_failed: usize,
    pub partial: bool,
    pub is_closed: bool,
    pub volume: Option<f64>,
    pub surface_area: f64,
    pub aabb: Aabb3,
    pub unknown_records: usize,
    pub wireframe_fallbacks: Vec<FaceFallbackReport>,
    pub message_he: String,
    pub message_en: String,
}
