use nimer_cad_solids::*;
use serde::{Deserialize, Serialize};
use std::env;
use std::fs;
use std::io::{self, Read};
use std::process;

#[derive(Serialize)]
struct InspectOutput {
    header: AcisHeader,
    record_count: usize,
    body_ids: Vec<usize>,
    unknown_record_count: usize,
    entity_histogram: std::collections::BTreeMap<String, usize>,
    file_report: FileReport,
}

#[derive(Serialize)]
struct TessellateJsonOutput {
    file_report: FileReport,
    bodies: Vec<TessellatedMesh>,
}

#[derive(Serialize)]
struct WriteJsonOutput {
    output_path: String,
    bytes_written: usize,
    file_report: FileReport,
}

#[derive(Deserialize)]
struct CliExtrusionSpec {
    outer: Vec<[f64; 2]>,
    #[serde(default)]
    holes: Vec<Vec<[f64; 2]>>,
    height: f64,
}

fn print_usage() {
    eprintln!(
        "nimer-cad-solids {} — ACIS SAT/SAB & ASM 3D Solid Reader, Tessellator, Sectioner & Writer (Apache-2.0)

USAGE:
  nimer-cad-solids inspect <input.sat|input.sab|-> [--json]
  nimer-cad-solids tessellate <input.sat|input.sab|-> [-o <out.json|out.obj|out.glb>] [--chord-tol <f>] [--angle-tol <f>] [--max-subdiv <n>] [--json]
  nimer-cad-solids section <input.sat|input.sab|-> --origin <x,y,z> --normal <nx,ny,nz> [--chord-tol <f>] [--json]
  nimer-cad-solids faceset <input.sat|input.sab|-> [--chord-tol <f>] [--json]
  nimer-cad-solids write-box --min <x,y,z> --max <x,y,z> -o <out.sat|out.sab> [--translate <dx,dy,dz>] [--rotate <ax,ay,az,deg>] [--scale <s>] [--json]
  nimer-cad-solids write-cylinder --center <x,y,z> --axis <ax,ay,az> --radius <r> --height <h> -o <out.sat|out.sab> [--json]
  nimer-cad-solids write-extrusion --spec <spec.json|-> -o <out.sat|out.sab> [--translate <dx,dy,dz>] [--rotate <ax,ay,az,deg>] [--scale <s>] [--json]",
        CODEC_VERSION
    );
}

fn read_input_bytes(path: &str) -> Result<Vec<u8>, String> {
    if path == "-" {
        let mut buf = Vec::new();
        io::stdin()
            .read_to_end(&mut buf)
            .map_err(|e| format!("failed reading stdin: {e}"))?;
        Ok(buf)
    } else {
        fs::read(path).map_err(|e| format!("failed reading '{path}': {e}"))
    }
}

fn parse_vec3(s: &str, flag: &str) -> Result<[f64; 3], String> {
    let parts: Vec<f64> = s
        .split(',')
        .map(|p| {
            p.trim()
                .parse::<f64>()
                .map_err(|_| format!("invalid float in {flag} '{s}'"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    if parts.len() != 3 {
        return Err(format!("{flag} expects 'x,y,z', got '{s}'"));
    }
    Ok([parts[0], parts[1], parts[2]])
}

fn parse_vec4(s: &str, flag: &str) -> Result<[f64; 4], String> {
    let parts: Vec<f64> = s
        .split(',')
        .map(|p| {
            p.trim()
                .parse::<f64>()
                .map_err(|_| format!("invalid float in {flag} '{s}'"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    if parts.len() != 4 {
        return Err(format!("{flag} expects 'ax,ay,az,deg', got '{s}'"));
    }
    Ok([parts[0], parts[1], parts[2], parts[3]])
}

fn apply_cli_transforms(
    doc: &mut AcisDocument,
    translate: Option<[f64; 3]>,
    rotate_deg: Option<[f64; 4]>,
    scale_f: Option<f64>,
) -> Result<(), String> {
    if let Some([ax, ay, az, deg]) = rotate_deg {
        rotate_body(doc, 0, [0.0, 0.0, 0.0], [ax, ay, az], deg.to_radians())
            .map_err(|e| e.to_string())?;
    }
    if let Some(s) = scale_f {
        scale_body(doc, 0, [0.0, 0.0, 0.0], s).map_err(|e| e.to_string())?;
    }
    if let Some(d) = translate {
        translate_body(doc, 0, d).map_err(|e| e.to_string())?;
    }
    Ok(())
}

fn save_solid_output(doc: &AcisDocument, out_path: &str, json_mode: bool) -> Result<(), String> {
    let is_sab = out_path.to_ascii_lowercase().ends_with(".sab");
    let (bytes, file_report) = if is_sab {
        write_sab(doc).map_err(|e| e.to_string())?
    } else {
        let (sat, rep) = write_sat(doc).map_err(|e| e.to_string())?;
        (sat.into_bytes(), rep)
    };
    fs::write(out_path, &bytes).map_err(|e| format!("failed writing '{out_path}': {e}"))?;

    if json_mode {
        let payload = WriteJsonOutput {
            output_path: out_path.to_string(),
            bytes_written: bytes.len(),
            file_report,
        };
        println!(
            "{}",
            serde_json::to_string_pretty(&payload).map_err(|e| e.to_string())?
        );
    } else {
        println!(
            "Wrote {} ({} bytes, format={} v{})",
            out_path,
            bytes.len(),
            file_report.format,
            file_report.format_version
        );
    }
    Ok(())
}

fn run() -> Result<(), String> {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() || matches!(args[0].as_str(), "-h" | "--help" | "help") {
        print_usage();
        return Ok(());
    }
    if matches!(args[0].as_str(), "-V" | "--version" | "version") {
        println!("nimer-cad-solids {CODEC_VERSION}");
        return Ok(());
    }

    let cmd = args[0].as_str();
    match cmd {
        "inspect" => {
            let mut input: Option<String> = None;
            let mut json_mode = false;
            for a in &args[1..] {
                if a == "--json" {
                    json_mode = true;
                } else if input.is_none() {
                    input = Some(a.clone());
                }
            }
            let input_path = input.ok_or("inspect requires <input> path or '-'")?;
            let bytes = read_input_bytes(&input_path)?;
            let (doc, file_report) = read_solid_bytes(&bytes).map_err(|e| e.to_string())?;

            let mut histogram = std::collections::BTreeMap::new();
            for r in &doc.records {
                *histogram
                    .entry(r.kind.type_name().to_string())
                    .or_insert(0usize) += 1;
            }
            let out = InspectOutput {
                header: doc.header.clone(),
                record_count: doc.records.len(),
                body_ids: doc.body_ids(),
                unknown_record_count: doc.unknown_record_count(),
                entity_histogram: histogram,
                file_report,
            };

            if json_mode {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&out).map_err(|e| e.to_string())?
                );
            } else {
                println!(
                    "Format: {:?} v{} ({})",
                    out.header.format, out.header.version, out.header.acis_version
                );
                println!(
                    "Records: {} (understood={}, kept_opaque={})",
                    out.record_count,
                    out.file_report.counts.understood,
                    out.file_report.counts.kept_opaque
                );
                println!("Bodies: {:?}", out.body_ids);
                for (k, c) in &out.entity_histogram {
                    println!("  {k}: {c}");
                }
            }
            Ok(())
        }
        "tessellate" => {
            let mut input: Option<String> = None;
            let mut out_path: Option<String> = None;
            let mut opts = TessellationOptions::default();
            let mut json_mode = false;
            let mut i = 1usize;
            while i < args.len() {
                match args[i].as_str() {
                    "--json" => json_mode = true,
                    "-o" | "--output" => {
                        i += 1;
                        out_path = Some(args.get(i).ok_or("-o requires output path")?.clone());
                    }
                    "--chord-tol" => {
                        i += 1;
                        opts.chord_tol = args
                            .get(i)
                            .ok_or("--chord-tol requires float")?
                            .parse()
                            .map_err(|_| "invalid --chord-tol")?;
                    }
                    "--angle-tol" => {
                        i += 1;
                        opts.angle_tol_rad = args
                            .get(i)
                            .ok_or("--angle-tol requires float")?
                            .parse()
                            .map_err(|_| "invalid --angle-tol")?;
                    }
                    "--max-subdiv" => {
                        i += 1;
                        opts.max_subdivisions = args
                            .get(i)
                            .ok_or("--max-subdiv requires integer")?
                            .parse()
                            .map_err(|_| "invalid --max-subdiv")?;
                    }
                    other if input.is_none() => input = Some(other.to_string()),
                    other => return Err(format!("unexpected argument '{other}'")),
                }
                i += 1;
            }
            let input_path = input.ok_or("tessellate requires <input> path or '-'")?;
            let bytes = read_input_bytes(&input_path)?;
            let (doc, file_report) = read_solid_bytes(&bytes).map_err(|e| e.to_string())?;
            let bodies = tessellate_document(&doc, &opts).map_err(|e| e.to_string())?;

            if let Some(ref path) = out_path {
                let lower = path.to_ascii_lowercase();
                if lower.ends_with(".obj") {
                    let obj = export_obj(&bodies);
                    fs::write(path, obj.as_bytes())
                        .map_err(|e| format!("failed writing '{path}': {e}"))?;
                } else if lower.ends_with(".glb") {
                    let glb = export_glb(&bodies);
                    fs::write(path, &glb).map_err(|e| format!("failed writing '{path}': {e}"))?;
                } else {
                    let payload = TessellateJsonOutput {
                        file_report: file_report.clone(),
                        bodies: bodies.clone(),
                    };
                    let j = serde_json::to_string_pretty(&payload).map_err(|e| e.to_string())?;
                    fs::write(path, j.as_bytes())
                        .map_err(|e| format!("failed writing '{path}': {e}"))?;
                }
            }

            if json_mode || out_path.is_none() {
                let payload = TessellateJsonOutput {
                    file_report,
                    bodies,
                };
                println!(
                    "{}",
                    serde_json::to_string_pretty(&payload).map_err(|e| e.to_string())?
                );
            } else {
                for b in &bodies {
                    println!(
                        "Body #{}: {} vertices, {} triangles, closed={}, partial={}, area={:.6}, vol={:?}",
                        b.report.body_record_id,
                        b.vertices.len(),
                        b.triangles.len(),
                        b.report.is_closed,
                        b.report.partial,
                        b.report.surface_area,
                        b.report.volume
                    );
                }
            }
            Ok(())
        }
        "section" => {
            let mut input: Option<String> = None;
            let mut origin = [0.0, 0.0, 0.0];
            let mut normal = [0.0, 0.0, 1.0];
            let mut opts = TessellationOptions::default();
            let mut json_mode = false;
            let mut i = 1usize;
            while i < args.len() {
                match args[i].as_str() {
                    "--json" => json_mode = true,
                    "--origin" => {
                        i += 1;
                        origin =
                            parse_vec3(args.get(i).ok_or("--origin requires x,y,z")?, "--origin")?;
                    }
                    "--normal" => {
                        i += 1;
                        normal = parse_vec3(
                            args.get(i).ok_or("--normal requires nx,ny,nz")?,
                            "--normal",
                        )?;
                    }
                    "--chord-tol" => {
                        i += 1;
                        opts.chord_tol = args
                            .get(i)
                            .ok_or("--chord-tol requires float")?
                            .parse()
                            .map_err(|_| "invalid --chord-tol")?;
                    }
                    other if input.is_none() => input = Some(other.to_string()),
                    other => return Err(format!("unexpected argument '{other}'")),
                }
                i += 1;
            }
            let input_path = input.ok_or("section requires <input> path or '-'")?;
            let bytes = read_input_bytes(&input_path)?;
            let (doc, _) = read_solid_bytes(&bytes).map_err(|e| e.to_string())?;
            let meshes = tessellate_document(&doc, &opts).map_err(|e| e.to_string())?;
            let mut sections = Vec::with_capacity(meshes.len());
            for m in &meshes {
                sections.push(section_by_plane(m, origin, normal).map_err(|e| e.to_string())?);
            }
            if json_mode {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&sections).map_err(|e| e.to_string())?
                );
            } else {
                for (bi, s) in sections.iter().enumerate() {
                    println!(
                        "Body #{bi}: {} loops, cut_area={:.6}",
                        s.loops.len(),
                        s.cut_area
                    );
                }
            }
            Ok(())
        }
        "faceset" => {
            let mut input: Option<String> = None;
            let mut opts = TessellationOptions::default();
            let mut json_mode = false;
            let mut i = 1usize;
            while i < args.len() {
                match args[i].as_str() {
                    "--json" => json_mode = true,
                    "--chord-tol" => {
                        i += 1;
                        opts.chord_tol = args
                            .get(i)
                            .ok_or("--chord-tol requires float")?
                            .parse()
                            .map_err(|_| "invalid --chord-tol")?;
                    }
                    other if input.is_none() => input = Some(other.to_string()),
                    other => return Err(format!("unexpected argument '{other}'")),
                }
                i += 1;
            }
            let input_path = input.ok_or("faceset requires <input> path or '-'")?;
            let bytes = read_input_bytes(&input_path)?;
            let (doc, _) = read_solid_bytes(&bytes).map_err(|e| e.to_string())?;
            let mut sets = Vec::new();
            for bid in doc.body_ids() {
                sets.push(convert_to_faceset(&doc, bid, &opts).map_err(|e| e.to_string())?);
            }
            if json_mode {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&sets).map_err(|e| e.to_string())?
                );
            } else {
                for (bi, fs_item) in sets.iter().enumerate() {
                    println!(
                        "Body #{bi}: converted={}, {} vertices, {} radial edges, {} faces",
                        fs_item.converted,
                        fs_item.vertices.len(),
                        fs_item.edges.len(),
                        fs_item.faces.len()
                    );
                }
            }
            Ok(())
        }
        "write-box" => {
            let mut min_pt = [0.0, 0.0, 0.0];
            let mut max_pt = [1.0, 1.0, 1.0];
            let mut out_path: Option<String> = None;
            let mut translate = None;
            let mut rotate_deg = None;
            let mut scale_f = None;
            let mut json_mode = false;
            let mut i = 1usize;
            while i < args.len() {
                match args[i].as_str() {
                    "--json" => json_mode = true,
                    "--min" => {
                        i += 1;
                        min_pt = parse_vec3(args.get(i).ok_or("--min requires x,y,z")?, "--min")?;
                    }
                    "--max" => {
                        i += 1;
                        max_pt = parse_vec3(args.get(i).ok_or("--max requires x,y,z")?, "--max")?;
                    }
                    "--translate" => {
                        i += 1;
                        translate = Some(parse_vec3(
                            args.get(i).ok_or("--translate requires dx,dy,dz")?,
                            "--translate",
                        )?);
                    }
                    "--rotate" => {
                        i += 1;
                        rotate_deg = Some(parse_vec4(
                            args.get(i).ok_or("--rotate requires ax,ay,az,deg")?,
                            "--rotate",
                        )?);
                    }
                    "--scale" => {
                        i += 1;
                        scale_f = Some(
                            args.get(i)
                                .ok_or("--scale requires factor")?
                                .parse()
                                .map_err(|_| "invalid --scale")?,
                        );
                    }
                    "-o" | "--output" => {
                        i += 1;
                        out_path = Some(args.get(i).ok_or("-o requires output path")?.clone());
                    }
                    other => return Err(format!("unexpected argument '{other}'")),
                }
                i += 1;
            }
            let out = out_path.ok_or("write-box requires -o <out.sat|out.sab>")?;
            let mut doc = build_box(min_pt, max_pt).map_err(|e| e.to_string())?;
            apply_cli_transforms(&mut doc, translate, rotate_deg, scale_f)?;
            save_solid_output(&doc, &out, json_mode)
        }
        "write-cylinder" => {
            let mut center = [0.0, 0.0, 0.0];
            let mut axis = [0.0, 0.0, 1.0];
            let mut radius = 1.0;
            let mut height = 1.0;
            let mut out_path: Option<String> = None;
            let mut json_mode = false;
            let mut i = 1usize;
            while i < args.len() {
                match args[i].as_str() {
                    "--json" => json_mode = true,
                    "--center" => {
                        i += 1;
                        center =
                            parse_vec3(args.get(i).ok_or("--center requires x,y,z")?, "--center")?;
                    }
                    "--axis" => {
                        i += 1;
                        axis =
                            parse_vec3(args.get(i).ok_or("--axis requires ax,ay,az")?, "--axis")?;
                    }
                    "--radius" => {
                        i += 1;
                        radius = args
                            .get(i)
                            .ok_or("--radius requires float")?
                            .parse()
                            .map_err(|_| "invalid --radius")?;
                    }
                    "--height" => {
                        i += 1;
                        height = args
                            .get(i)
                            .ok_or("--height requires float")?
                            .parse()
                            .map_err(|_| "invalid --height")?;
                    }
                    "-o" | "--output" => {
                        i += 1;
                        out_path = Some(args.get(i).ok_or("-o requires output path")?.clone());
                    }
                    other => return Err(format!("unexpected argument '{other}'")),
                }
                i += 1;
            }
            let out = out_path.ok_or("write-cylinder requires -o <out.sat|out.sab>")?;
            let doc = build_cylinder(center, axis, radius, height).map_err(|e| e.to_string())?;
            save_solid_output(&doc, &out, json_mode)
        }
        "write-extrusion" => {
            let mut spec_path: Option<String> = None;
            let mut out_path: Option<String> = None;
            let mut translate = None;
            let mut rotate_deg = None;
            let mut scale_f = None;
            let mut json_mode = false;
            let mut i = 1usize;
            while i < args.len() {
                match args[i].as_str() {
                    "--json" => json_mode = true,
                    "--spec" => {
                        i += 1;
                        spec_path = Some(args.get(i).ok_or("--spec requires path or '-'")?.clone());
                    }
                    "--translate" => {
                        i += 1;
                        translate = Some(parse_vec3(
                            args.get(i).ok_or("--translate requires dx,dy,dz")?,
                            "--translate",
                        )?);
                    }
                    "--rotate" => {
                        i += 1;
                        rotate_deg = Some(parse_vec4(
                            args.get(i).ok_or("--rotate requires ax,ay,az,deg")?,
                            "--rotate",
                        )?);
                    }
                    "--scale" => {
                        i += 1;
                        scale_f = Some(
                            args.get(i)
                                .ok_or("--scale requires factor")?
                                .parse()
                                .map_err(|_| "invalid --scale")?,
                        );
                    }
                    "-o" | "--output" => {
                        i += 1;
                        out_path = Some(args.get(i).ok_or("-o requires output path")?.clone());
                    }
                    other => return Err(format!("unexpected argument '{other}'")),
                }
                i += 1;
            }
            let sp = spec_path.ok_or("write-extrusion requires --spec <spec.json|->")?;
            let out = out_path.ok_or("write-extrusion requires -o <out.sat|out.sab>")?;
            let raw = read_input_bytes(&sp)?;
            let spec: CliExtrusionSpec =
                serde_json::from_slice(&raw).map_err(|e| format!("invalid spec JSON: {e}"))?;
            let mut doc = build_extrusion(&spec.outer, &spec.holes, spec.height)
                .map_err(|e| e.to_string())?;
            apply_cli_transforms(&mut doc, translate, rotate_deg, scale_f)?;
            save_solid_output(&doc, &out, json_mode)
        }
        other => Err(format!("unknown subcommand '{other}' (try --help)")),
    }
}

fn main() {
    if let Err(err) = run() {
        eprintln!("error: {err}");
        process::exit(1);
    }
}
