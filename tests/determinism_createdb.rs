use std::collections::BTreeMap;
use std::path::Path;
use std::process::Command;

fn bin() -> String {
    env!("CARGO_BIN_EXE_kira-cluster").to_string()
}

fn run_createdb(out_dir: &Path) {
    if out_dir.exists() {
        std::fs::remove_dir_all(out_dir).expect("cleanup");
    }

    let out = Command::new(bin())
        .args([
            "createdb",
            "tests/data/small.fasta",
            out_dir.to_str().expect("utf8 path"),
            "--gpu",
        ])
        .output()
        .expect("run createdb");

    assert!(
        out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out.stderr)
    );

    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(stderr.contains("WARN KW2001 GPU_FLAG_REQUESTED"));
}

#[test]
fn createdb_is_deterministic() {
    let base = std::env::temp_dir().join("kira_cluster_determinism");
    let a = base.join("a");
    let b = base.join("b");

    run_createdb(&a);
    run_createdb(&b);

    fn files(root: &Path) -> BTreeMap<std::path::PathBuf, Vec<u8>> {
        let mut found = BTreeMap::new();
        let mut dirs = vec![root.to_owned()];
        while let Some(dir) = dirs.pop() {
            for entry in std::fs::read_dir(dir).unwrap() {
                let path = entry.unwrap().path();
                if path.is_dir() {
                    dirs.push(path);
                } else {
                    found.insert(
                        path.strip_prefix(root).unwrap().to_owned(),
                        std::fs::read(path).unwrap(),
                    );
                }
            }
        }
        found
    }
    assert_eq!(files(&a), files(&b));
}

#[test]
fn concurrent_writers_publish_whole_generations_and_indexes_keep_their_snapshot() {
    use kira_cluster::db::SeqDb;
    let base = std::env::temp_dir().join("kira_cluster_db_generations");
    if base.exists() {
        std::fs::remove_dir_all(&base).unwrap();
    }
    std::fs::create_dir_all(&base).unwrap();
    let orig = base.join("orig.fa");
    let a = base.join("a.fa");
    let b = base.join("b.fa");
    let db = base.join("db");
    let idx = base.join("idx");
    let hits = base.join("hits");
    std::fs::write(&orig, b">original\nACGTACGTACGT\n").unwrap();
    std::fs::write(&a, b">first\nCCCCCCCCCCCC\n>second\nTTTT\n").unwrap();
    std::fs::write(&b, b">other\nAAAAAAAAAAAAAAAA\n").unwrap();
    let writer = |input: &Path| {
        Command::new(bin())
            .arg("createdb")
            .arg(input)
            .arg(&db)
            .spawn()
            .unwrap()
    };
    assert!(writer(&orig).wait().unwrap().success());
    let snapshot = SeqDb::load(&db).unwrap();
    assert!(
        Command::new(bin())
            .arg("build-index")
            .arg(&db)
            .arg(&idx)
            .args(["--k", "4"])
            .status()
            .unwrap()
            .success()
    );
    let orphan = db.join("generation-0000000000000002.staging");
    std::fs::create_dir(&orphan).unwrap();
    let mut w1 = writer(&a);
    let mut w2 = writer(&b);
    assert!(w1.wait().unwrap().success());
    assert!(w2.wait().unwrap().success());

    let published = SeqDb::load(&db).unwrap();
    let records: Vec<_> = (0..published.n_seqs() as u32)
        .map(|id| published.get(id).unwrap())
        .collect();
    assert!(
        records == [("first", &b"CCCCCCCCCCCC"[..]), ("second", &b"TTTT"[..])]
            || records == [("other", &b"AAAAAAAAAAAAAAAA"[..])]
    );
    assert_eq!(snapshot.get(0), Some(("original", &b"ACGTACGTACGT"[..])));
    assert!(
        Command::new(bin())
            .arg("search-index")
            .arg(&idx)
            .arg(&orig)
            .arg(&hits)
            .args(["--format-output", "target"])
            .status()
            .unwrap()
            .success()
    );
    assert_eq!(std::fs::read_to_string(hits).unwrap(), "original\n");
}
