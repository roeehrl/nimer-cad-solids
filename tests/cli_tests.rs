use std::fs;
use std::process::Command;

#[test]
fn test_cli_end_to_end_box_extrusion_inspect_tessellate_section() {
    let bin = env!("CARGO_BIN_EXE_nimer-cad-solids");
    let tmp = std::env::temp_dir().join(format!("nimer_cad_solids_cli_{}", std::process::id()));
    fs::create_dir_all(&tmp).unwrap();

    let box_sab = tmp.join("box.sab");
    let wall_spec = tmp.join("wall_spec.json");
    let wall_sat = tmp.join("wall.sat");
    let wall_glb = tmp.join("wall.glb");
    let wall_obj = tmp.join("wall.obj");

    // 1. write-box -> SAB v21800
    let status = Command::new(bin)
        .args([
            "write-box",
            "--min",
            "0,0,0",
            "--max",
            "2,3,4",
            "--translate",
            "1,0,0",
            "-o",
            box_sab.to_str().unwrap(),
            "--json",
        ])
        .output()
        .expect("run write-box");
    assert!(status.status.success());
    let w_json: serde_json::Value = serde_json::from_slice(&status.stdout).unwrap();
    assert_eq!(w_json["file_report"]["format"], "sab");

    // 2. inspect --json
    let insp = Command::new(bin)
        .args(["inspect", box_sab.to_str().unwrap(), "--json"])
        .output()
        .expect("run inspect");
    assert!(insp.status.success());
    let insp_json: serde_json::Value = serde_json::from_slice(&insp.stdout).unwrap();
    assert_eq!(insp_json["header"]["version"], 21800);

    // 3. write-extrusion (wall with window hole) -> SAT v700
    fs::write(
        &wall_spec,
        r#"{
            "outer": [[0.0, 0.0], [5.0, 0.0], [5.0, 3.0], [0.0, 3.0]],
            "holes": [[[1.5, 1.0], [3.5, 1.0], [3.5, 2.2], [1.5, 2.2]]],
            "height": 0.2
        }"#,
    )
    .unwrap();
    let ext_out = Command::new(bin)
        .args([
            "write-extrusion",
            "--spec",
            wall_spec.to_str().unwrap(),
            "-o",
            wall_sat.to_str().unwrap(),
            "--json",
        ])
        .output()
        .expect("run write-extrusion");
    assert!(ext_out.status.success());

    // 4. tessellate -> .glb and .obj
    let tess_glb = Command::new(bin)
        .args([
            "tessellate",
            wall_sat.to_str().unwrap(),
            "-o",
            wall_glb.to_str().unwrap(),
            "--json",
        ])
        .output()
        .expect("run tessellate glb");
    assert!(tess_glb.status.success());
    let glb_bytes = fs::read(&wall_glb).unwrap();
    assert_eq!(&glb_bytes[0..4], b"glTF");

    let tess_obj = Command::new(bin)
        .args([
            "tessellate",
            wall_sat.to_str().unwrap(),
            "-o",
            wall_obj.to_str().unwrap(),
        ])
        .output()
        .expect("run tessellate obj");
    assert!(tess_obj.status.success());
    assert!(fs::read_to_string(&wall_obj).unwrap().contains("f "));

    // 5. section --json
    let sec_out = Command::new(bin)
        .args([
            "section",
            wall_sat.to_str().unwrap(),
            "--origin",
            "0,0,0.1",
            "--normal",
            "0,0,1",
            "--json",
        ])
        .output()
        .expect("run section");
    assert!(sec_out.status.success());
    let sec_json: serde_json::Value = serde_json::from_slice(&sec_out.stdout).unwrap();
    let cut_area = sec_json[0]["cut_area"].as_f64().unwrap();
    // Outer 15.0 - hole (2.0 * 1.2 = 2.4) = 12.6
    assert!((cut_area - 12.6).abs() < 1e-6, "CLI cut_area={cut_area}");

    // 6. faceset --json
    let fs_out = Command::new(bin)
        .args(["faceset", wall_sat.to_str().unwrap(), "--json"])
        .output()
        .expect("run faceset");
    assert!(fs_out.status.success());
    let fs_json: serde_json::Value = serde_json::from_slice(&fs_out.stdout).unwrap();
    assert_eq!(fs_json[0]["converted"], true);

    let _ = fs::remove_dir_all(&tmp);
}
