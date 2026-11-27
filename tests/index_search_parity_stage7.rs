use std::process::Command;

fn bin() -> String {
    env!("CARGO_BIN_EXE_kira-cluster").to_string()
}

#[test]
fn compressed_and_legacy_segments_return_same_hits() {
    let base = std::env::temp_dir().join("kira_stage8_parity");
    let db = base.join("db");
    let idx_comp = base.join("idx_comp");
    let idx_legacy = base.join("idx_legacy");
    let out_comp = base.join("comp.tsv");
    let out_legacy = base.join("legacy.tsv");
    let _ = std::fs::remove_dir_all(&base);

    assert!(
        Command::new(bin())
            .args(["createdb", "tests/data/small.fasta", db.to_str().unwrap()])
            .output()
            .unwrap()
            .status
            .success()
    );
    assert!(
        Command::new(bin())
            .args([
                "build-index",
                db.to_str().unwrap(),
                idx_comp.to_str().unwrap(),
                "--k",
                "5",
                "--m",
                "8"
            ])
            .output()
            .unwrap()
            .status
            .success()
    );
    assert!(
        Command::new(bin())
            .args([
                "build-index",
                db.to_str().unwrap(),
                idx_legacy.to_str().unwrap(),
                "--k",
                "5",
                "--m",
                "8",
                "--legacy-uncompressed"
            ])
            .output()
            .unwrap()
            .status
            .success()
    );

    assert!(
        Command::new(bin())
            .args([
                "search-index",
                idx_comp.to_str().unwrap(),
                "tests/data/index_query.fasta",
                out_comp.to_str().unwrap(),
                "--k",
                "5",
                "--m",
                "8",
                "--top-k",
                "5"
            ])
            .output()
            .unwrap()
            .status
            .success()
    );
    assert!(
        Command::new(bin())
            .args([
                "search-index",
                idx_legacy.to_str().unwrap(),
                "tests/data/index_query.fasta",
                out_legacy.to_str().unwrap(),
                "--k",
                "5",
                "--m",
                "8",
                "--top-k",
                "5"
            ])
            .output()
            .unwrap()
            .status
            .success()
    );

    assert_eq!(
        std::fs::read(out_comp).unwrap(),
        std::fs::read(out_legacy).unwrap()
    );
}

#[cfg(feature = "roaring")]
#[test]
fn roaring_hot_postings_preserve_the_packed_search_results() {
    let base = std::env::temp_dir().join("kira_stage7_roaring_parity");
    if base.exists() {
        std::fs::remove_dir_all(&base).unwrap();
    }
    std::fs::create_dir_all(&base).unwrap();
    let db = base.join("db");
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
        String::from_utf8(out.stdout).unwrap()
    };
    run(
        &["createdb"],
        &[std::path::Path::new("tests/data/cluster_small.fasta"), &db],
    );
    let mut results = Vec::new();
    for codec in ["bp128", "roaring"] {
        let idx = base.join(codec);
        let hits = base.join(format!("{codec}.tsv"));
        run(
            &[
                "build-index",
                "--k",
                "7",
                "--hot-df-threshold",
                "1",
                "--hot-mode",
                codec,
            ],
            &[&db, &idx],
        );
        assert!(run(&["index-info"], &[&idx]).contains(&format!("segment.codec_hot={codec}")));
        run(
            &["search-index"],
            &[
                &idx,
                std::path::Path::new("tests/data/cluster_small.fasta"),
                &hits,
            ],
        );
        results.push(std::fs::read(hits).unwrap());
    }
    assert!(!results[0].is_empty());
    assert_eq!(results[0], results[1]);
}
