use std::process::Command;

fn bin() -> String {
    env!("CARGO_BIN_EXE_kira-cluster").to_string()
}

#[test]
fn update_index_appends_manifest_segment() {
    let base = std::env::temp_dir().join("kira_stage7_update");
    let db1 = base.join("db1");
    let db2 = base.join("db2");
    let idx = base.join("idx");

    let _ = std::fs::remove_dir_all(&base);

    let c1 = Command::new(bin())
        .args([
            "createdb",
            "tests/data/small.fasta",
            db1.to_str().expect("utf8"),
        ])
        .output()
        .expect("run createdb 1");
    assert!(c1.status.success());

    let c2 = Command::new(bin())
        .args([
            "createdb",
            "tests/data/cluster_small.fasta",
            db2.to_str().expect("utf8"),
        ])
        .output()
        .expect("run createdb 2");
    assert!(c2.status.success());

    let b = Command::new(bin())
        .args([
            "build-index",
            db1.to_str().expect("utf8"),
            idx.to_str().expect("utf8"),
            "--k",
            "5",
            "--m",
            "8",
        ])
        .output()
        .expect("run build-index");
    assert!(b.status.success());

    let original_manifest = std::fs::read(idx.join("manifest.json")).unwrap();
    for (option, value) in [("--k", "6"), ("--m", "9"), ("--seed", "7")] {
        let rejected = Command::new(bin())
            .arg("update-index")
            .arg(&idx)
            .arg(&db2)
            .args([option, value])
            .output()
            .unwrap();
        assert!(!rejected.status.success());
        assert!(String::from_utf8_lossy(&rejected.stderr).contains("conflict with index"));
        assert_eq!(
            std::fs::read(idx.join("manifest.json")).unwrap(),
            original_manifest
        );
        assert!(!idx.join("segment_0001").exists());
    }

    let u = Command::new(bin())
        .args([
            "update-index",
            idx.to_str().expect("utf8"),
            db2.to_str().expect("utf8"),
        ])
        .output()
        .expect("run update-index");
    assert!(
        u.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&u.stderr)
    );

    let manifest = std::fs::read_to_string(idx.join("manifest.json")).expect("read manifest");
    assert!(manifest.contains("\"segment_id\": 0"));
    assert!(manifest.contains("\"segment_id\": 1"));

    let seg0 = idx.join("segment_0000");
    let seg1 = idx.join("segment_0001");
    assert!(seg0.join("kv_pgm.bin").exists());
    assert!(seg1.join("kv_pgm.bin").exists());

    let meta0: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(seg0.join("segment_meta.json")).unwrap())
            .unwrap();
    let meta1: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(seg1.join("segment_meta.json")).unwrap())
            .unwrap();
    assert_eq!(meta0["global_seq_base"].as_u64().unwrap(), 0);
    assert_eq!(
        meta1["global_seq_base"].as_u64().unwrap(),
        meta0["n_seqs"].as_u64().unwrap()
    );

    let query = base.join("segment1_query.fasta");
    let out_tsv = base.join("segment1_hits.tsv");
    std::fs::write(&query, b">q_segment1\nMKTAYIAKQRQISFVKSHFSRQDILDLWQ\n").unwrap();

    let s = Command::new(bin())
        .args([
            "search-index",
            idx.to_str().expect("utf8"),
            query.to_str().expect("utf8"),
            out_tsv.to_str().expect("utf8"),
            "--top-k",
            "1",
        ])
        .output()
        .expect("run search-index");
    assert!(
        s.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&s.stderr)
    );

    let hits = std::fs::read_to_string(&out_tsv).expect("read hits");
    let first = hits.lines().next().expect("first hit");
    let cols: Vec<_> = first.split('\t').collect();
    assert_eq!(cols[0], "q_segment1");
    assert_eq!(cols[1], meta0["n_seqs"].as_u64().unwrap().to_string());
    assert_eq!(cols[6], "1");
    assert_eq!(cols[8], "seq1");
    assert_eq!(cols[9], "0");
    // Simulate a process exiting after the directory rename and before
    // manifest publication. Later writers must skip that directory.
    std::fs::create_dir(idx.join("segment_0002")).unwrap();
    let append = || {
        Command::new(bin())
            .arg("update-index")
            .arg(&idx)
            .arg(&db2)
            .spawn()
            .unwrap()
    };
    let mut first = append();
    let mut second = append();
    assert!(first.wait().unwrap().success());
    assert!(second.wait().unwrap().success());
    let merged: serde_json::Value =
        serde_json::from_slice(&std::fs::read(idx.join("manifest.json")).unwrap()).unwrap();
    let ids: Vec<_> = merged["segments"]
        .as_array()
        .unwrap()
        .iter()
        .map(|segment| segment["segment_id"].as_u64().unwrap())
        .collect();
    assert_eq!(ids, [0, 1, 3, 4]);

    let verify = || {
        Command::new(bin())
            .arg("index-info")
            .arg(&idx)
            .arg("--verify")
            .output()
            .unwrap()
    };
    assert!(String::from_utf8_lossy(&verify().stdout).contains("index.database_integrity=ok"));
    let db_payload = db1
        .join(meta0["db_generation"].as_str().unwrap())
        .join("seqs.bin");
    let mut changed = std::fs::read(&db_payload).unwrap();
    changed[0] = b'T';
    std::fs::write(&db_payload, changed).unwrap();
    let info = Command::new(bin())
        .arg("index-info")
        .arg(&idx)
        .output()
        .unwrap();
    assert!(info.status.success());
    let rejected = verify();
    assert!(!rejected.status.success());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("database contents changed"));
    let mut old_manifest = merged;
    old_manifest["version"] = 1.into();
    old_manifest.as_object_mut().unwrap().remove("parameters");
    std::fs::write(
        idx.join("manifest.json"),
        serde_json::to_vec(&old_manifest).unwrap(),
    )
    .unwrap();
    let rejected = Command::new(bin())
        .arg("search-index")
        .arg(&idx)
        .arg(&query)
        .arg(&out_tsv)
        .output()
        .unwrap();
    assert!(!rejected.status.success());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("rebuild the index"));
}
