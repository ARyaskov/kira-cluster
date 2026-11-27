use std::path::Path;
use std::process::Command;

fn run(args: &[&str], paths: &[&Path]) {
    let output = Command::new(env!("CARGO_BIN_EXE_kira-cluster"))
        .arg(args[0])
        .args(paths)
        .args(&args[1..])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

#[test]
fn exports_named_clusters_and_alignment_coordinates() {
    let base = std::env::temp_dir().join("kira_cluster_interop_outputs");
    if base.exists() {
        std::fs::remove_dir_all(&base).unwrap();
    }
    std::fs::create_dir_all(&base).unwrap();
    let target = base.join("target.fa");
    let query = base.join("query.fa");
    let db = base.join("db");
    let idx = base.join("index");
    let hits = base.join("hits.tsv");
    let clusters = base.join("clusters");
    let tmp = base.join("tmp");

    std::fs::write(&target, b">rep\tannotation\\with slash\nPPQVWINGLMGACSFCEAPSVWQ\n>member tag\nVWINGLMGACSFCEAPSVWQ\n").unwrap();
    std::fs::write(&query, b">q\tlabel\nVWINGLMGACSFCEAPSVWQ\n").unwrap();
    run(&["createdb", "--dbtype", "protein"], &[&target, &db]);
    run(
        &[
            "easy-cluster",
            "--cluster-format",
            "mmseqs",
            "--alignment-mode",
            "sensitive",
            "--cov-mode",
            "1",
        ],
        &[&db, &clusters, &tmp],
    );
    assert_eq!(
        std::fs::read_to_string(clusters.join("clusters.tsv")).unwrap(),
        "rep\trep\nrep\tmember\n"
    );
    assert!(
        std::fs::read_to_string(clusters.join("sequence_ids.tsv"))
            .unwrap()
            .contains("0\trep\trep\\tannotation\\\\with slash\n")
    );

    run(&["build-index", "--k", "7", "--m", "50"], &[&db, &idx]);
    let handle = kira_cluster::index::IndexHandle::open(&idx).unwrap();
    let mut opts = handle.search_options();
    assert_eq!((opts.k, opts.m), (7, 50));
    let from_library = handle.search(b"VWINGLMGACSFCEAPSVWQ", &opts).unwrap();
    assert_eq!(from_library[0].target_name, "member tag");
    opts.k += 1;
    assert!(handle.search(b"VWINGLMGACSFCEAPSVWQ", &opts).is_err());

    run(
        &[
            "search-index",
            "--alignment-mode",
            "sensitive",
            "--format-header",
            "--format-output",
            "query,target,qstart,qend,tstart,tend,nident,fident,qcov,tcov",
        ],
        &[&idx, &query, &hits],
    );
    let export = std::fs::read_to_string(&hits).unwrap();
    assert!(
        export
            .starts_with("query\ttarget\tqstart\tqend\ttstart\ttend\tnident\tfident\tqcov\ttcov\n")
    );
    assert!(
        export.contains("q\trep\t1\t20\t4\t23\t20\t1.000000\t1.000000\t0.869565\n"),
        "{export}"
    );
    run(
        &["search-index", "--alignment-mode", "sensitive"],
        &[&idx, &query, &hits],
    );
    let legacy = std::fs::read_to_string(hits).unwrap();
    assert!(legacy.lines().all(|line| line.split('\t').count() == 10));
    assert!(legacy.contains("q\\tlabel\t"));
    assert!(legacy.contains("\trep\\tannotation\\\\with slash\t"));
}

#[test]
fn exports_cd_hit_and_uc_memberships_with_real_indel_coordinates() {
    use kira_cluster::interop::{ClusterEncoding, read_membership};

    let base = std::env::temp_dir().join("kira_cluster_compat_memberships");
    if base.exists() {
        std::fs::remove_dir_all(&base).unwrap();
    }
    std::fs::create_dir_all(&base).unwrap();
    let input = base.join("input.fna");
    let results = base.join("results");
    let tmp = base.join("tmp");
    std::fs::write(
        &input,
        b">rep\nCGTACGAGGCAGTTATCCACATAGGC\n>member\nCGTACGAGGCAGATCCACATAGGC\n",
    )
    .unwrap();

    for (format, filename, encoding) in [
        ("cd-hit", "clusters.clstr", ClusterEncoding::CdHit),
        ("uc", "clusters.uc", ClusterEncoding::Uc),
    ] {
        run(
            &[
                "easy-cluster",
                "--cluster-format",
                format,
                "--dbtype",
                "nucleotide",
                "--alignment-mode",
                "sensitive",
                "--k-mer-size",
                "3",
                "--kmer-per-seq",
                "50",
            ],
            &[&input, &results, &tmp],
        );
        let encoded = std::fs::read_to_string(results.join(filename)).unwrap();
        let members = read_membership(encoded.as_bytes(), encoding).unwrap();
        assert_eq!(members.len(), 2);
        assert_eq!(members["rep"], members["member"]);
        if format == "uc" {
            assert!(
                encoded.contains("H\t0\t24\t92.3\t+\t0\t0\t12M2I12M\tmember\trep"),
                "{encoded}"
            );
        } else {
            assert!(
                encoded.contains("24nt, >member... at 1:24:1:26/+/92.31%"),
                "{encoded}"
            );
        }
    }
}
