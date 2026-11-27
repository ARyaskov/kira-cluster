use std::io::Write;
use std::process::{Command, Output, Stdio};

fn command() -> Command {
    Command::new(env!("CARGO_BIN_EXE_kira-cluster"))
}

fn with_stdin(mut command: Command, input: &[u8]) -> Output {
    let mut child = command
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(input).unwrap();
    let output = child.wait_with_output().unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

#[test]
fn creates_and_searches_from_plain_and_gzip_streams() {
    let base = std::env::temp_dir().join("kira_cluster_stream_input");
    if base.exists() {
        std::fs::remove_dir_all(&base).unwrap();
    }
    std::fs::create_dir_all(&base).unwrap();
    let db = base.join("db");
    let idx = base.join("index");
    let hits = base.join("hits.tsv");

    let mut compressed = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    compressed
        .write_all(b">target description\nVWINGLMGACSFCEAPSVWQ\n")
        .unwrap();
    let compressed = compressed.finish().unwrap();
    let mut createdb = command();
    createdb
        .args(["createdb", "-"])
        .arg(&db)
        .args(["--dbtype", "protein"]);
    with_stdin(createdb, &compressed);
    assert!(
        command()
            .arg("build-index")
            .arg(&db)
            .arg(&idx)
            .args(["--k", "5"])
            .status()
            .unwrap()
            .success()
    );

    let mut search = command();
    search
        .arg("search-index")
        .arg(&idx)
        .arg("-")
        .arg(&hits)
        .args(["--format-output", "query,target"]);
    with_stdin(
        search,
        b"@query description\nVWINGLMGAC\nSFCEAPSVWQ\n+\nIIIIIIIIII\nIIIIIIIIII\n",
    );
    assert_eq!(std::fs::read_to_string(hits).unwrap(), "query\ttarget\n");
}
