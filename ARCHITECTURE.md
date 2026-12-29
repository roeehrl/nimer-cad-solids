# `nimer-cad-solids` — Architecture & Algorithms

`nimer-cad-solids` is a clean-room, pure-Rust 3D boundary-representation (B-rep) engine for reading, evaluating, tessellating, sectioning, converting, and writing ACIS SAT/SAB and ASM 3D solids. It compiles to both native server binaries and a compact WebAssembly module (`< 300 KB` gzipped).

---

## 1. Layered Module Pipeline

```
  SAT Text / 0x5F XOR-SAT         Binary SAB (v400–v22300+) / ASM
           |                                    |
     [ src/sat.rs ]                       [ src/sab.rs ]
           \                                    /
            +------> [ src/decode.rs ] <-------+
                            |
               AcisDocument + FileReport
         (Typed Entities + UnknownRecord slots)
                            |
      +---------------------+---------------------+--------------------+
      |                     |                     |                    |
[ src/eval.rs ]    [ src/tessellate.rs ]   [ src/faceset.rs ]   [ src/writer.rs ]
 Analytic +         Shared-Edge Discretizer  Rigid Transforms    SAT v700 &
 Rational NURBS     UV Seam/Pole Unwrapper   + Weiler Radial     SAB v21800
 Curves & Surfaces  + [ src/cdt.rs ]         FaceSet Converter   Builders/Writers
                            |
              TessellatedMesh + SolidReport
         (Watertight Mesh + Wireframe Fallback)
                            |
            +---------------+---------------+
            |                               |
    [ src/section.rs ]              [ src/export.rs ]
   Exact-Predicate SoS             Wavefront .obj &
   3D Plane Sectioner              glTF 2.0 .glb (Y-up)
```

---

## 2. Record Graph & Lossless Unknown Preservation (`model.rs`, `decode.rs`)

Every SAT or SAB stream is parsed into an indexed `AcisDocument` containing an `AcisHeader` and a flat `Vec<EntityRecord>` addressed by 0-based `RecordRef` (`Option<usize>`, where `None` corresponds to `$-1`).

### Topological Entities
- `Body` -> `Lump` chain (+ optional `Wire` chain and `Transform`)
- `Lump` -> `Shell` chain
- `Shell` -> `Face` chain, hierarchical `Subshell` tree, and `Wire` chain
- `Face` -> `Loop` chain, host surface pointer, `Sense` (`Forward` / `Reversed`), `Sidedness` (`Single` / `Double`), and optional `stored_wireframe` polylines
- `Loop` & `Wire` -> circular doubly-linked `Coedge` rings
- `Coedge` -> `next`, `prev`, radial `partner_coedge`, `Edge` pointer, `Sense`, and optional `Pcurve`
- `Edge` -> `start_vertex`, `end_vertex`, parameter bounds, `Curve` pointer, `Sense`
- `Vertex` -> `Point` (`[f64; 3]`)
- `Transform` -> `AffineTransform3` (`3x3` orthogonal rotation/reflection matrix, translation vector, uniform scale, flags)

### Geometric Entities
- **Curves**: `StraightCurve`, `EllipseCurve` (circles and ellipses), `IntcurveCurve` (3D polynomial and rational B-spline curves), `Pcurve` (2D `(u, v)` parameter-space B-spline curves).
- **Surfaces**: `PlaneSurface`, `ConeSurface` (cones and cylinders where `sin_angle == 0`), `SphereSurface`, `TorusSurface`, and `SplineSurface` (tensor-product polynomial and rational NURBS surfaces).

### Opaque Preservation (`UnknownRecord`)
Unrecognized record types (such as vendor attributes `rgb_color-st-attrib`, custom metadata records, or proprietary procedural subtypes without a standard B-spline fit) are never dropped. `decode_entity_record` captures their raw token stream in `EntityKind::Unknown(UnknownRecord)`, increments `FileReport.counts.kept_opaque`, records bilingual diagnostic items (`message_he`, `message_en`), and writes them back verbatim during `write_sat` and `write_sab`.

---

## 3. SAT, XOR-Masked SAT & Binary SAB/ASM Parsers (`sat.rs`, `sab.rs`)

- **SAT & R13–R15 Masked SAT (`sat.rs`)**:
  - Auto-detects plain UTF-8 SAT, full byte-wise `0x5F` XOR-masked SAT (`b ^ 0x5F`), whitespace-preserving `0x5F` XOR SAT, and legacy R13–R15 DXF ASCII-complement (`159 - b`) streams while rejecting false positives via control-character validation.
  - Supports both sequential unnumbered records (classic v400–v600) and explicitly numbered `-0`, `-1`, ... records (v700+ and ASM), `@<length> <chars>` counted strings, and `{ ... }` subtype blocks.
- **Binary SAB & ASM (`sab.rs`)**:
  - Recognizes both `ACIS BinaryFile` and `ASM BinaryFile` magic headers across versions `400` through `22300+`.
  - Maintains the incremental class/subtype identifier dictionary (`TAG_IDENT` `0x0D`, `TAG_SUBTYPE_IDENT` `0x0E`, `TAG_SHORT_IDENT` `0x0F`), compact 3D tags (`TAG_POSITION` `0x14`, `TAG_VECTOR_3D` `0x15`, `TAG_UNIT_VECTOR_3D` `0x17`), entity pointers (`TAG_POINTER` `0x0C`), and optional v1200+ entity history IDs.

---

## 4. Analytic & Rational NURBS Evaluation (`math.rs`, `eval.rs`)

- **Rational Cox-de Boor Evaluation**:
  - `bspline_basis_and_deriv` implements Piegl & Tiller Algorithm A2.3 to compute non-vanishing basis functions and first derivatives simultaneously without division-by-zero on repeated knots.
  - `eval_nurbs_curve_3d`, `eval_nurbs_curve_2d`, and `eval_nurbs_surface` apply the homogeneous quotient rule to evaluate `S(u, v)` and exact first partial derivatives `∂S/∂u`, `∂S/∂v`.
  - At polar or degenerate corners where `|∂S/∂u × ∂S/∂v| -> 0`, `eval_surface` perturbs slightly toward the patch interior to recover the limiting surface normal.
- **Inverse 3D-to-UV Projection**:
  - Analytic closed-form `(u, v)` inversion for planes, cylinders, cones (preserving longitudinal continuity across the cone apex), spheres (preserving longitude at north/south poles), and tori.
  - Multi-start `16 × 16` coarse grid search followed by damped `2 × 2` Gauss-Newton iteration with backtracking line search for rational `SplineSurface` patches when a `Coedge` omits an explicit `Pcurve`.

---

## 5. Crack-Free Shared-Edge Watertight Tessellation (`tessellate.rs`, `cdt.rs`)

Independent per-face curve sampling causes T-junctions and sub-pixel cracks along shared edges. `nimer-cad-solids` guarantees watertight 2-manifold meshes by construction:

1. **Canonical Vertex & Shared Edge Pool**:
   - Every topological `Vertex` receives a single index in `vertices: Vec<[f64; 3]>`.
   - Every topological `Edge` is adaptively subdivided **once** to `chord_tol` and `angle_tol_rad`.
   - Both incident `Coedge`s reuse the **exact same 3D vertex indices** (in forward order for `Sense::Forward` and reversed order for `Sense::Reversed`).
2. **Periodic Seam Unwrapping & Pole Singularities**:
   - Phase-unwraps periodic angles (`2π` on cones/cylinders/spheres; doubly-periodic `2π × 2π` on tori) continuously along coedge chains.
   - Detects circumferential loops (`|Δv| ≈ 2π`) on seam-free cylinders, frusta, pointed cones (closing at the apex singularity), and spherical caps (closing at a pole), bridging them across a virtual UV seam whose left (`v_0`) and right (`v_0 + 2π`) boundaries reference the **identical 3D vertex indices**.
3. **Exact-Predicate Constrained Delaunay Triangulation (`cdt.rs`)**:
   - Uses `robust::orient2d` and `robust::incircle` (Shewchuk's adaptive exact arithmetic with coordinate range checks).
   - Bridges `0..K` inner CW hole loops into the CCW outer UV polygon via David Eberly's rightmost-vertex horizontal visibility ray algorithm, verified against reflex vertices with exact `orient2d`.
   - Ear-clips the bridged simple polygon, locks all true boundary and hole constraint edges, inserts interior curvature Steiner points on curved surfaces without ever splitting boundary edges, and runs Lawson Constrained Delaunay edge flips (`incircle_exact > 0`).
   - Uniform face-wide Jacobian orientation ensures every triangle's right-hand winding matches `face.sense` and the outward analytic surface normal while preserving internal half-edge manifoldness.
4. **Honest `SolidReport` & Stored Wireframe Fallback**:
   - Compares `faces_expected` against `faces_drawn` and verifies 2-manifold half-edge balance (`is_triangle_mesh_watertight`) before reporting `is_closed: true` or computing divergence-theorem `volume`.
   - When any face fails evaluation or trimming, `tessellate_body` extracts its `stored_wireframe` or discretized loop edges into `wireframe_polylines`, sets `report.partial = true` and `report.volume = None`, and records bilingual diagnostics (`FaceFallbackReport`).

---

## 6. Exact-Predicate SoS 3D Plane Sectioner (`section.rs`)

`section_by_plane(mesh, plane_origin, plane_normal)` slices a tessellated solid for architectural section views and area checks:
- Classifies every vertex against the cut plane using `robust::orient3d` combined with **Simulation of Simplicity (SoS)** (`exact_height >= 0` -> positive side), preventing double-counted or missed segments when vertices or horizontal edges lie directly on the cut plane.
- Caches intersection points by undirected mesh edge `(min(v_a, v_b), max(v_a, v_b))` so adjacent triangles share identical section node IDs.
- Orients every cut segment via `plane_normal × triangle_outward_normal` and chains directed segments into closed 2D/3D `SectionLoop`s (CCW outer boundaries with `signed_area_2d > 0` and CW inner holes with `signed_area_2d < 0, is_hole: true`), yielding exact net `cut_area`.

---

## 7. Weiler Radial-Edge `FaceSet` Converter & Simple Solid Writer (`faceset.rs`, `writer.rs`)

- **Rigid Transforms**: `translate_body`, `rotate_body`, and `scale_body` compose directly into the body's ACIS `transform` record without touching underlying B-rep geometry.
- **Radial-Edge Conversion (`convert_to_faceset`)**:
  - Converts imported solids into a Weiler `RadialFaceSet` marked `converted: true` (`RadialEdge` records all `1..N` incident `RadialEdgeUse` faces).
  - Preserves exact n-gon outer boundaries and hole loops on planar straight-edged faces (boxes, slabs, extruded walls with openings) without triangulation clutter, and attaches recognized `SmartRecipe` metadata (`Box`, `Cylinder`, `Extrude`).
- **Simple Solid Writer (`write_sat` & `write_sab`)**:
  - `build_box`, `build_cylinder`, and `build_extrusion` (supporting arbitrary planar polygons with multiple inner holes) construct closed, radial-partner-linked ACIS B-rep graphs and serialize to **SAT v700** and **SAB v21800**.
