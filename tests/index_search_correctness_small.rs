use std::process::Command;

fn bin() -> String {
    env!("CARGO_BIN_EXE_kira-cluster").to_string()
}

#[test]
fn index_search_returns_expected_top_hit() {
    let base = std::env::temp_dir().join("kira_stage7_correctness");
    let dbdir = base.join("db");
    let idx = base.join("idx");
    let out_tsv = base.join("out.tsv");

    let _ = std::fs::remove_dir_all(&base);

    let createdb = Command::new(bin())
        .args([
            "createdb",
            "tests/data/small.fasta",
            dbdir.to_str().expect("utf8"),
        ])
        .output()
        .expect("run createdb");
    assert!(createdb.status.success());

    let build = Command::new(bin())
        .args([
            "build-index",
            dbdir.to_str().expect("utf8"),
            idx.to_str().expect("utf8"),
            "--k",
            "5",
            "--m",
            "8",
        ])
        .output()
        .expect("run build-index");
    assert!(build.status.success());

    let search = Command::new(bin())
        .args([
            "search-index",
            idx.to_str().expect("utf8"),
            "tests/data/index_query.fasta",
            out_tsv.to_str().expect("utf8"),
            "--k",
            "5",
            "--m",
            "8",
            "--top-k",
            "1",
        ])
        .output()
        .expect("run search-index");
    assert!(search.status.success());

    let tsv = std::fs::read_to_string(out_tsv).expect("read out");
    let first = tsv.lines().next().expect("first line");
    let cols: Vec<_> = first.split('\t').collect();
    assert_eq!(cols[0], "q1");
    assert_eq!(cols[1], "0");
}

#[test]
fn sensitive_search_finds_a_shifted_subsequence() {
    let base = std::env::temp_dir().join("kira_cluster_shifted_search");
    if base.exists() {
        std::fs::remove_dir_all(&base).unwrap();
    }
    std::fs::create_dir_all(&base).unwrap();
    let input = base.join("targets.fa");
    let query = base.join("queries.fa");
    let db = base.join("db");
    let idx = base.join("idx");
    let hits = base.join("hits.tsv");
    std::fs::write(&input, b">target\nPPQVWINGLMGACSFCEAPSVWQ\n").unwrap();
    std::fs::write(&query, b">q\nVWINGLMGACSFCEAPSVWQ\n").unwrap();
    assert!(
        Command::new(bin())
            .arg("createdb")
            .arg(&input)
            .arg(&db)
            .args(["--dbtype", "protein"])
            .status()
            .unwrap()
            .success()
    );
    assert!(
        Command::new(bin())
            .arg("build-index")
            .arg(&db)
            .arg(&idx)
            .args(["--k", "7", "--m", "50"])
            .status()
            .unwrap()
            .success()
    );
    let search = |mode: &str| {
        let out = Command::new(bin())
            .arg("search-index")
            .arg(&idx)
            .arg(&query)
            .arg(&hits)
            .args([
                "--alignment-mode",
                mode,
                "--min-seq-id",
                "0.95",
                "-c",
                "0.95",
                "--cov-mode",
                "2",
            ])
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        std::fs::read_to_string(&hits).unwrap()
    };
    assert!(search("fast").is_empty());
    let hits = search("sensitive");
    let columns: Vec<_> = hits.trim_end().split('\t').collect();
    assert_eq!(columns[0], "q");
    assert_eq!(columns[3], "1.000000");
    assert_eq!(columns[8], "target");
}

#[test]
fn reduced_protein_alphabet_is_persisted_for_search_and_update() {
    let base = std::env::temp_dir().join("kira_cluster_reduced_protein_search");
    if base.exists() {
        std::fs::remove_dir_all(&base).unwrap();
    }
    std::fs::create_dir_all(&base).unwrap();
    let input = base.join("targets.fa");
    let query = base.join("queries.fa");
    let db = base.join("db");
    let hits = base.join("hits.tsv");
    std::fs::write(&input, b">target\nMKTAYIAKQRQISFVKSHFSRQDILDLWQ\n").unwrap();
    std::fs::write(&query, b">q\nLKTAYLAKQRNISFVRSHFSAQDILDLYQ\n").unwrap();
    let run = |args: &[&str], paths: &[&std::path::Path]| {
        let out = Command::new(bin())
            .arg(args[0])
            .args(paths)
            .args(&args[1..])
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
    };
    run(&["createdb", "--dbtype", "protein"], &[&input, &db]);
    for alphabet in ["exact", "dayhoff6"] {
        let idx = base.join(alphabet);
        run(
            &[
                "build-index",
                "--k",
                "7",
                "--m",
                "50",
                "--seed-alphabet",
                alphabet,
            ],
            &[&db, &idx],
        );
        run(&["update-index"], &[&idx, &db]);
        run(
            &[
                "search-index",
                "--alignment-mode",
                "sensitive",
                "--min-seq-id",
                "0.75",
                "--format-output",
                "query,target",
            ],
            &[&idx, &query, &hits],
        );
        let hit_count = std::fs::read_to_string(&hits).unwrap().lines().count();
        assert_eq!(hit_count, if alphabet == "exact" { 0 } else { 2 });
    }
}
