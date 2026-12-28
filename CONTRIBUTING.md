# Contributing to `nimer-cad-solids`

Thank you for your interest in contributing to `nimer-cad-solids`! Because this library is published under **Apache-2.0** and runs in both server environments and client WebAssembly bundles, every contribution must strictly uphold our clean-room, licensing, and test-fixture rules.

## 1. Clean-Room Contributor Agreement

By submitting a pull request, issue patch, or documentation update to `nimer-cad-solids`, you confirm and agree that:

1. **Apache-2.0 Licensing**: Your contribution is your original work and is licensed under the [Apache License, Version 2.0](LICENSE).
2. **Strict Separation from Copyleft Readers/Kernels**:
   - You have **not** copied, translated, or derived code, data tables, or test expectations from GPL, LGPL, or AGPL projects (including `LibreDWG`, `libdxfrw`, `OpenCascade`, `CGAL` GPL/LGPL modules, `SolveSpace`, `Chili3D`, or `xeokit`).
   - Do **not** copy MPL-2.0 files into this repository so that `nimer-cad-solids` remains 100% pure Apache-2.0.
   - Do **not** point AI coding assistants at GPL/AGPL repositories when authoring contributions.
3. **No Proprietary Software Reverse-Engineering Pairs**:
   - Format facts must come from published documentation, permissive open-source references, and independent structural analysis — never by generating paired probe files in proprietary CAD products in violation of vendor terms of use.
4. **Synthetic Test Fixtures Only**:
   - **Never commit customer drawings or unlicensed third-party CAD files** into `tests/` or anywhere in the repository.
   - Every test fixture committed to git must be synthetically constructed by our own test builders or clean-room hand-authored text/binary streams.
5. **Factual Naming Only**:
   - Describe technical capabilities factually (e.g., *"reads and writes SAT/SAB solid records"*). Do not use third-party trademarks or brand names in crate identifiers, module names, CLI banners, or watermarks.

## 2. Quality & Honesty Standards

- **Zero silent loss**: Any unrecognized attribute, vendor record, or procedural surface subtype must be retained in `EntityKind::Unknown(UnknownRecord)` and surfaced in `FileReport` (`kept_opaque`).
- **Honest `SolidReport`**: Never present a partially tessellated solid as complete. If a face fails surface evaluation or UV trimming, fall back to its stored wireframe or loop edge polylines, mark `partial: true`, and report exact `faces_expected` vs `faces_drawn` counts.
- **Exact geometric decisions**: Orientation (`orient2d`, `orient3d`) and Delaunay circumcircle (`incircle`) tests must use adaptive exact predicates (`robust`) rather than unguarded floating-point sign checks.
- **WASM size budget**: The `wasm32-unknown-unknown` release build (`--features wasm`, compressed with `gzip -9`) must stay well under the **300 KB** budget enforced in CI.

## 3. Running Checks Locally

Before opening a pull request, verify all checks pass with zero warnings:

```bash
cargo fmt --all -- --check
cargo clippy --all-targets -- -D warnings
cargo clippy --target wasm32-unknown-unknown --features wasm --lib -- -D warnings
cargo test --all-targets
cargo build --release --bin nimer-cad-solids
cargo build --target wasm32-unknown-unknown --release --features wasm --lib
```
