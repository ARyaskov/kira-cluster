use std::collections::BTreeSet;
use std::process::Command;

fn bin() -> String {
    env!("CARGO_BIN_EXE_kira-cluster").to_string()
}

fn run(mode: &str, base: &std::path::Path) -> String {
    let result = base.join(format!("result_{mode}"));
    let tmp = base.join(format!("tmp_{mode}"));

    let out = Command::new(bin())
        .args([
            "easy-cluster",
            "tests/data/cluster_sensitive.fasta",
            result.to_str().expect("utf8"),
            tmp.to_str().expect("utf8"),
            "--threads",
            "2",
            "--min-seq-id",
            "0.9",
            "--cov",
            "0.8",
            "--k-mer-size",
            "5",
            "--alignment-mode",
            mode,
        ])
        .output()
        .expect("run easy-cluster");

    assert!(
        out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    std::fs::read_to_string(result.join("clusters.tsv")).expect("read clusters.tsv")
}

fn cluster_count(tsv: &str) -> usize {
    let mut set = BTreeSet::new();
    for line in tsv.lines() {
        if let Some(cid) = line.split('\t').next() {
            set.insert(cid.to_string());
        }
    }
    set.len()
}

#[test]
fn sensitive_mode_improves_recall_vs_fast() {
    let base = std::env::temp_dir().join("kira_cluster_stage3_sensitive");
    if base.exists() {
        std::fs::remove_dir_all(&base).expect("cleanup");
    }

    let fast = run("fast", &base);
    let sensitive = run("sensitive", &base);

    let fast_n = cluster_count(&fast);
    let sensitive_n = cluster_count(&sensitive);

    assert!(
        sensitive_n < fast_n,
        "fast:\n{fast}\nsensitive:\n{sensitive}"
    );
}

#[test]
fn coverage_modes_and_fast_identity_use_requested_thresholds() {
    let base = std::env::temp_dir().join("kira_cluster_threshold_contract");
    std::fs::create_dir_all(&base).unwrap();
    let input = base.join("input.fasta");
    let run = |tag: &str, mode: &str, cov_mode: &str, identity: &str| {
        let result = base.join(tag);
        let tmp = base.join(format!("tmp-{tag}"));
        let out = Command::new(bin())
            .arg("easy-cluster")
            .arg(&input)
            .arg(&result)
            .arg(&tmp)
            .args([
                "--dbtype",
                "protein",
                "--cascade-level",
                mode,
                "-c",
                "0.95",
                "--cov-mode",
                cov_mode,
                "--min-seq-id",
                identity,
                "--k-mer-size",
                "3",
                "--kmer-per-seq",
                "100",
            ])
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        cluster_count(&std::fs::read_to_string(result.join("clusters.tsv")).unwrap())
    };

    std::fs::write(
        &input,
        b">representative
VWINGLMGACSFCEAPSVWQTT
>member
VWINGLMGACSFCEAPSVWQ
",
    )
    .unwrap();
    assert_eq!(run("target", "sensitive", "1", "0.95"), 1);
    assert_eq!(run("query", "sensitive", "2", "0.95"), 2);
    assert_eq!(run("ultra", "ultra", "2", "0.95"), 2);

    std::fs::write(
        &input,
        b">representative
VWINGLMGACSFCEAPSVWQ
>member
VWINGLMGACSFCEAPSYWM
",
    )
    .unwrap();
    assert_eq!(run("strict-id", "fast", "0", "0.92"), 2);
    assert_eq!(run("equal-id", "fast", "0", "0.90"), 1);
}
