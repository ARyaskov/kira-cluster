use std::path::Path;
use std::process::Command;

fn run(verb: &str, paths: &[&Path], options: &[&str]) {
    let out = Command::new(env!("CARGO_BIN_EXE_kira-cluster"))
        .arg(verb)
        .args(paths)
        .args(options)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
}

#[test]
fn reverse_strand_search_exports_original_coordinates() {
    let base = std::env::temp_dir().join("kira_cluster_nucleotide_strand");
    if base.exists() {
        std::fs::remove_dir_all(&base).unwrap();
    }
    std::fs::create_dir_all(&base).unwrap();
    let target = base.join("db.fna");
    let query = base.join("query.fna");
    let db = base.join("db");
    let index = base.join("index");
    let hits = base.join("hits.tsv");
    std::fs::write(&target, b">reference\nCGTACGAGGCAGATCCACATAGGC\n").unwrap();
    std::fs::write(&query, b">reverse\nNNGCCTATGTGGATCTGCCTCGTACG\n").unwrap();
    run("createdb", &[&target, &db], &["--dbtype", "nucleotide"]);
    run("build-index", &[&db, &index], &["--k", "9", "--m", "50"]);

    let search = |strand| {
        run(
            "search-index",
            &[&index, &query, &hits],
            &[
                "--strand",
                strand,
                "--alignment-mode",
                "sensitive",
                "--min-seq-id",
                "1",
                "--cov-mode",
                "1",
                "-c",
                "1",
                "--format-output",
                "query,target,strand,qstart,qend,tstart,tend,fident",
            ],
        );
        std::fs::read_to_string(&hits).unwrap()
    };
    assert!(search("plus").is_empty());
    assert_eq!(
        search("minus"),
        "reverse\treference\t-\t3\t26\t1\t24\t1.000000\n"
    );
    assert_eq!(
        search("both"),
        "reverse\treference\t-\t3\t26\t1\t24\t1.000000\n"
    );
}
