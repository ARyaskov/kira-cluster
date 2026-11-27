use std::process::Command;

fn bin() -> String {
    env!("CARGO_BIN_EXE_kira-cluster").to_string()
}

#[test]
fn adaptive_pruning_is_deterministic() {
    let base = std::env::temp_dir().join("kira_stage9_search_det");
    let db = base.join("db");
    let idx = base.join("idx");
    let out_a = base.join("out_a.tsv");
    let out_b = base.join("out_b.tsv");
    let _ = std::fs::remove_dir_all(&base);

    assert!(
        Command::new(bin())
            .args(["createdb", "tests/data/small.fasta", db.to_str().unwrap()])
            .status()
            .unwrap()
            .success()
    );

    assert!(
        Command::new(bin())
            .args([
                "build-index",
                db.to_str().unwrap(),
                idx.to_str().unwrap(),
                "--k",
                "5",
                "--m",
                "8"
            ])
            .status()
            .unwrap()
            .success()
    );

    let run_search = |out: &std::path::Path| {
        Command::new(bin())
            .args([
                "search-index",
                idx.to_str().unwrap(),
                "tests/data/index_query.fasta",
                out.to_str().unwrap(),
                "--prune-df-quantile",
                "0.85",
                "--max-seeds-per-query",
                "64",
                "--work-budget",
                "10000",
            ])
            .status()
            .unwrap()
            .success()
    };

    assert!(run_search(&out_a));
    assert!(run_search(&out_b));

    let a = std::fs::read(&out_a).unwrap();
    let b = std::fs::read(&out_b).unwrap();
    assert!(!a.is_empty());
    assert_eq!(a, b);
}

#[test]
fn search_budgets_bound_postings_and_dp_across_segments() {
    let base = std::env::temp_dir().join("kira_stage9_search_budget");
    if base.exists() {
        std::fs::remove_dir_all(&base).unwrap();
    }
    std::fs::create_dir_all(&base).unwrap();
    let input = base.join("input.fa");
    let db = base.join("db");
    let idx = base.join("idx");
    let hits = base.join("hits.tsv");
    std::fs::write(&input, b">target\nVWINGLMGACSFCEAPSVWQ\n").unwrap();
    let command = |verb, input: &std::path::Path, output: &std::path::Path| {
        let mut command = Command::new(bin());
        command.arg(verb).arg(input).arg(output);
        command
    };
    assert!(command("createdb", &input, &db).status().unwrap().success());
    assert!(
        command("build-index", &db, &idx)
            .args(["--k", "10", "--m", "50"])
            .status()
            .unwrap()
            .success()
    );
    assert!(
        command("update-index", &idx, &db)
            .status()
            .unwrap()
            .success()
    );

    for (posting_budget, dp_budget, expected_postings, expected_dp) in
        [("2", "800", 2, 800), ("100", "400", 22, 400)]
    {
        let out = command("search-index", &idx, &input)
            .arg(&hits)
            .args([
                "--work-budget",
                posting_budget,
                "--alignment-cell-budget",
                dp_budget,
            ])
            .output()
            .unwrap();
        assert!(out.status.success());
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(stderr.contains(&format!("postings_read={expected_postings} alignment_cells={expected_dp} budget_limited_queries=1")), "{stderr}");
        assert_eq!(
            std::fs::read_to_string(&hits).unwrap().lines().count(),
            if posting_budget == "2" { 2 } else { 1 }
        );
    }
}

#[test]
fn partitioning_does_not_change_ranking_or_budget_priority() {
    let base = std::env::temp_dir().join("kira_search_global_df");
    if base.exists() {
        std::fs::remove_dir_all(&base).unwrap();
    }
    std::fs::create_dir_all(&base).unwrap();
    let mut first = b">weak\nVWINQLMGACSFCEAPSVWA\n".to_vec();
    let second = b">exact\nVWINGLMGACSFCEAPSVWQ\n";
    std::fs::write(base.join("a.fa"), &first).unwrap();
    std::fs::write(base.join("b.fa"), second).unwrap();
    first.extend_from_slice(second);
    std::fs::write(base.join("all.fa"), first).unwrap();
    let run = |args: &[&str]| {
        let out = Command::new(bin())
            .current_dir(&base)
            .args(args)
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
    };
    for (input, db) in [("a.fa", "a"), ("b.fa", "b"), ("all.fa", "all")] {
        run(&["createdb", input, db, "--dbtype", "protein"]);
    }
    for (db, idx) in [("a", "split"), ("all", "mono")] {
        run(&["build-index", db, idx, "--k", "5", "--m", "50"]);
    }
    run(&["update-index", "split", "b"]);
    for budget in ["400", "100000"] {
        for (idx, output) in [("mono", "mono.tsv"), ("split", "split.tsv")] {
            run(&[
                "search-index",
                idx,
                "b.fa",
                output,
                "--alignment-mode",
                "sensitive",
                "--min-seq-id",
                "0.8",
                "--prune-df-quantile",
                "1",
                "--alignment-cell-budget",
                budget,
                "--format-output",
                "target,raw,rank_score",
            ]);
        }
        let mono = std::fs::read_to_string(base.join("mono.tsv")).unwrap();
        let split = std::fs::read_to_string(base.join("split.tsv")).unwrap();
        assert_eq!(mono, split);
        assert!(mono.starts_with("exact\t"), "{mono}");
        assert_eq!(mono.lines().count(), if budget == "400" { 1 } else { 2 });
    }
}
