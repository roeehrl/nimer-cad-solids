# `nimer-cad-solids`

Clean-room **ACIS SAT/SAB & ASM 3D solid reader, exact-predicate watertight NURBS/analytic tessellator, 3D plane sectioner, Weiler radial-edge `FaceSet` converter, and simple solid writer** in pure Rust and WebAssembly.

Licensed under **[Apache-2.0](LICENSE)**.

---

## Features

- **SAT (Plain & R13–R15 `0x5F` XOR-Masked) and Binary SAB (`v400`–`v22300+` & ASM) Parser**:
  - Full topological record graph (`body`, `lump`, `shell`, `subshell`, `face`, `wire`, `loop`, `coedge`, `edge`, `vertex`, `transform`) and geometric entities (`point`, `straight-curve`, `ellipse-curve`, `intcurve-curve` rational B-spline 3D, `pcurve` 2D parameter-space B-spline, `plane-surface`, `cone-surface` including cylinder, `sphere-surface`, `torus-surface`, `spline-surface` rational tensor-product NURBS).
  - **Zero silent loss**: Unrecognized attributes, vendor records, or opaque procedural subtypes are preserved verbatim in `UnknownRecord` slots, surfaced in `FileReport` (`kept_opaque`), and written back intact.
- **Crack-Free Shared-Edge Watertight Tessellator**:
  - Each topological `edge` is adaptively discretized **once** to `TessellationOptions { chord_tol, angle_tol_rad, max_subdivisions }`, and both incident `coedge`s reuse the exact shared 3D vertex indices.
  - Handles periodic seam unwrapping on cylinders, cones, spheres, and tori, as well as cone apex and sphere pole singularities.
  - Uses Shewchuk's exact adaptive geometric predicates (`robust::orient2d`, `robust::incircle`) for Eberly hole-bridging, ear-clipping, interior curvature Steiner refinement, and Lawson Constrained Delaunay edge flipping.
  - **Stored Wireframe Fallback & Honest `SolidReport`**: Compares `faces_expected` vs `faces_drawn`, checks 2-manifold closure (`is_closed`), computes signed divergence volume, surface area, and AABB. Any face that fails evaluation or trimming falls back to its stored wireframe / loop edge polylines and marks `partial: true` with bilingual Hebrew/English diagnostics.
- **Exact-Predicate 3D Plane Sectioner**:
  - `section_by_plane(mesh, plane_origin, plane_normal)` slices solid triangles using `robust::orient3d` + Simulation-of-Simplicity (SoS) side classification and chains closed 2D/3D section loops (outer boundaries + inner holes) with exact net `cut_area`.
- **Rigid Transforms, Radial-Edge `FaceSet` Converter & Simple Solid Writer**:
  - `translate_body`, `rotate_body`, and `scale_body` update the body's `transform` record without touching underlying B-rep geometry.
  - `convert_to_faceset` produces a Weiler `RadialFaceSet` (`converted: true`) preserving exact n-gons and hole loops on planar straight-edged faces for free-form push/pull modelling.
  - `build_box`, `build_cylinder`, `build_extrusion` (with inner holes for walls with door/window openings and floor slabs), `write_sat` (SAT v700), and `write_sab` (SAB v21800).
- **Exporters & WebAssembly Ready**:
  - Direct Wavefront `.obj` and binary glTF 2.0 `.glb` (turning Z-up CAD coordinates `(x, y, z)` to Y-up glTF `(x, z, -y)` in one place).
  - Compiles cleanly to `wasm32-unknown-unknown` (`--features wasm`) well under the **300 KB** compressed budget (**~165 KB** `gzip -9`).

---

## Architecture

```
SAT / 0x5F XOR-SAT / SAB (v400–v22300+) / ASM
                     |
           read_solid_bytes(&[u8])
                     |
         AcisDocument + FileReport
                     |
   +-----------------+-----------------+-----------------+
   |                 |                 |                 |
tessellate_body  convert_to_faceset  write_sat       write_sab
   |             (Weiler RadialEdge, (SAT v700)     (SAB v21800)
   v              converted: true)
TessellatedMesh + SolidReport
   |
   +---> section_by_plane() -> closed 2D/3D SectionLoops + cut_area
   +---> export_glb() / export_obj() / to_render_batch()
```

See [ARCHITECTURE.md](ARCHITECTURE.md) for deep technical details on the NURBS evaluator, seam/pole unwrapping, Constrained Delaunay triangulation, and Simulation-of-Simplicity plane sectioning.

---

## Rust Library Usage

```rust
use nimer_cad_solids::{
    build_extrusion, convert_to_faceset, export_glb, read_solid_bytes,
    section_by_plane, tessellate_document, write_sab, TessellationOptions,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // 1. Author a 6m x 3m x 0.25m architectural wall with a window opening
    let outer = vec![[0.0, 0.0], [6.0, 0.0], [6.0, 3.0], [0.0, 3.0]];
    let window = vec![[2.0, 1.0], [4.0, 1.0], [4.0, 2.2], [2.0, 2.2]];
    let doc = build_extrusion(&outer, &[window], 0.25)?;

    // 2. Write to binary SAB v21800 and read back
    let (sab_bytes, _write_report) = write_sab(&doc)?;
    let (parsed_doc, file_report) = read_solid_bytes(&sab_bytes)?;
    assert_eq!(file_report.counts.lost, 0);

    // 3. Watertight shared-edge tessellation
    let opts = TessellationOptions::default();
    let meshes = tessellate_document(&parsed_doc, &opts)?;
    assert!(meshes[0].report.is_closed);
    assert!(!meshes[0].report.partial);

    // 4. Slice a horizontal section cut at z = 0.125m
    let section = section_by_plane(&meshes[0], [0.0, 0.0, 0.125], [0.0, 0.0, 1.0])?;
    println!("Loops: {}, net cut area: {:.3} m^2", section.loops.len(), section.cut_area);

    // 5. Convert to Weiler radial-edge FaceSet (marked converted: true) or export GLB
    let faceset = convert_to_faceset(&parsed_doc, 0, &opts)?;
    assert!(faceset.converted);
    let _glb_bytes = export_glb(&meshes);
    Ok(())
}
```

---

## CLI Usage

Build the release CLI:

```bash
cargo build --release --bin nimer-cad-solids
```

```bash
# Write a box or polygon extrusion to SAT v700 or SAB v21800
nimer-cad-solids write-box --min 0,0,0 --max 4,3,2.8 -o room.sab --json

# Inspect header, entity histogram, unknown records, and FileReport
nimer-cad-solids inspect room.sab --json

# Tessellate to JSON, Wavefront .obj, or binary glTF 2.0 .glb
nimer-cad-solids tessellate room.sab -o room.glb --chord-tol 0.002 --angle-tol 0.1

# Compute closed architectural section loops and net cut area
nimer-cad-solids section room.sab --origin 0,0,1.2 --normal 0,0,1 --json

# Convert into a Weiler radial-edge FaceSet
nimer-cad-solids faceset room.sab --json
```

---

## WebAssembly Build & Size Budget

Compile the coarse-grained `wasm-bindgen` API (`wasm_inspect_solid`, `wasm_tessellate_solid_json`, `wasm_tessellate_solid_glb`, `wasm_section_solid_json`, `wasm_convert_to_faceset_json`, `wasm_write_box_sat`, `wasm_write_box_sab`, `wasm_write_cylinder_sab`, `wasm_write_extrusion`):

```bash
cargo build --target wasm32-unknown-unknown --release --features wasm --lib
```

| Artifact | Measured Size | Budget |
| --- | --- | --- |
| `nimer_cad_solids.wasm` (raw) | ~480 KB | — |
| `nimer_cad_solids.wasm` (`gzip -9`) | **~165 KB** | **≤ 300 KB** |

---

## Safety & Warranty Notice

This software is provided **"AS IS"** without warranty of any kind. It is not licensed architectural, structural, fire-safety, shelter, or building-code compliance software, and outputs must be independently verified by a qualified, licensed professional before use in construction, permitting, or life-safety decisions. Always retain backups of original files and verify exported outputs in your target software. See [DISCLAIMER.md](DISCLAIMER.md) and [NOTICE](NOTICE).

## Clean-Room & Licensing Notice

`nimer-cad-solids` is an independent clean-room implementation licensed under **Apache-2.0**, relying solely on permissive (`MIT` / `Apache-2.0`) Rust crates (`robust`, `serde`, `serde_json`, `wasm-bindgen`). No copyleft source code was inspected or copied, and all test fixtures are synthetically generated. See [CONTRIBUTING.md](CONTRIBUTING.md) for the Developer Certificate of Origin (DCO 1.1) and contributor guidelines.
