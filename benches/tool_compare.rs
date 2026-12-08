use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::io::{BufReader, Error, ErrorKind, Result, Write};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{Instant, SystemTime, UNIX_EPOCH};

use kira_cluster::index::IndexHandle;
use kira_cluster::index::search::SearchAlignment;
use kira_cluster::interop::{ClusterEncoding, Membership, read_membership};
use kira_cluster::seq::fasta::parse_fasta;

#[derive(Clone, Copy)]
enum Dataset {
    Protein,
    Nucleotide,
}

impl Dataset {
    fn name(self) -> &'static str {
        match self {
            Self::Protein => "protein",
            Self::Nucleotide => "nucleotide",
        }
    }

    fn cdhit(self) -> &'static str {
        match self {
            Self::Protein => "cd-hit",
            Self::Nucleotide => "cd-hit-est",
        }
    }
}

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args_os()
        .skip(1)
        .filter(|arg| arg != "--bench")
        .collect();
    let required = std::env::var_os("KIRA_REQUIRE_EXTERNAL").is_some();
    println!(
        "dataset\ttool\tversion\tstatus\twall_ms\tpeak_rss_kb\tprecision\trecall\tsingleton_fraction\trecall_at_2"
    );
    if args.is_empty() {
        for dataset in [Dataset::Protein, Dataset::Nucleotide] {
            let base = Path::new("tests/data/interop").join(dataset.name());
            run_dataset(
                dataset,
                &base.with_extension("fasta"),
                &base.with_extension("tsv"),
                Path::new("target/bench-tools"),
                required,
                Some((
                    &base.with_extension("queries.fasta"),
                    &base.with_extension("queries.tsv"),
                )),
            )?;
        }
    } else if let [kind, input, truth, output, evaluation @ ..] = args.as_slice() {
        let dataset = match kind.to_str() {
            Some("protein") => Dataset::Protein,
            Some("nucleotide") => Dataset::Nucleotide,
            _ => {
                return Err(Error::new(
                    ErrorKind::InvalidInput,
                    "expected protein or nucleotide",
                ));
            }
        };
        let queries = match evaluation {
            [] => None,
            [fasta, labels] => Some((Path::new(fasta), Path::new(labels))),
            _ => {
                return Err(Error::new(
                    ErrorKind::InvalidInput,
                    "provide both query FASTA and query labels",
                ));
            }
        };
        run_dataset(
            dataset,
            Path::new(input),
            Path::new(truth),
            Path::new(output),
            required,
            queries,
        )?;
    } else {
        return Err(Error::new(
            ErrorKind::InvalidInput,
            "usage: tool_compare [protein|nucleotide INPUT_FASTA TRUTH_TSV OUTPUT_DIR [QUERY_FASTA QUERY_TRUTH_TSV]]",
        ));
    }
    Ok(())
}

fn run_dataset(
    dataset: Dataset,
    input: &Path,
    reference: &Path,
    root: &Path,
    required: bool,
    evaluation: Option<(&Path, &Path)>,
) -> Result<()> {
    let truth = read_membership(
        BufReader::new(File::open(reference)?),
        ClusterEncoding::Mmseqs,
    )?;
    if truth.is_empty() {
        return Err(Error::new(
            ErrorKind::InvalidData,
            "truth must contain labeled sequences",
        ));
    }
    fs::create_dir_all(root)?;
    let timestamp = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_err(Error::other)?
        .as_nanos();
    let work = root.join(format!(
        "{}-{}-{timestamp}",
        dataset.name(),
        std::process::id()
    ));
    fs::create_dir(&work)?;

    let kira = std::env::var_os("KIRA_CLUSTER_BIN")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("target/release/kira-cluster"));
    let db = work.join("db");
    let result = work.join("kira");
    let db_index = work.join("index");
    let mut clustering = Command::new(&kira);
    clustering
        .arg("easy-cluster")
        .arg(input)
        .arg(&result)
        .arg(work.join("kira-tmp"))
        .args([
            "--dbtype",
            dataset.name(),
            "--cluster-format",
            "mmseqs",
            "--cascade-level",
            "sensitive",
            "--min-seq-id",
            "0.9",
            "-c",
            "0.8",
            "--cov-mode",
            "0",
            "--threads",
            "1",
        ]);
    let measured = measure(clustering)?;
    let recall_at_2 = if let Some((queries, query_labels)) = evaluation {
        check(
            Command::new(&kira)
                .arg("createdb")
                .arg(input)
                .arg(&db)
                .args(["--dbtype", dataset.name()]),
        )?;

        check(
            Command::new(&kira)
                .arg("build-index")
                .arg(&db)
                .arg(&db_index)
                .args([
                    "--k",
                    "7",
                    "--m",
                    "64",
                    "--seed-alphabet",
                    if matches!(dataset, Dataset::Protein) {
                        "dayhoff6"
                    } else {
                        "exact"
                    },
                ]),
        )?;
        Some(search_recall(
            &db_index,
            input,
            &truth,
            queries,
            query_labels,
            &work,
        )?)
    } else {
        None
    };
    let runtime = Runtime {
        dataset,
        tool: "kira-cluster",
        version: env!("CARGO_PKG_VERSION"),
        measured,
        recall_at_2,
    };
    runtime.report(
        &result.join("clusters.tsv"),
        ClusterEncoding::Mmseqs,
        &truth,
        required,
    )?;
    if let Some(recall_at_2) = recall_at_2
        && required
        && recall_at_2 < 0.95
    {
        return Err(Error::other(format!(
            "{} indexed search recall@2 was {recall_at_2:.6}",
            dataset.name()
        )));
    }

    let mmseqs_prefix = work.join("mmseqs");
    let mut mmseqs = Command::new("mmseqs");
    mmseqs
        .arg("easy-cluster")
        .arg(input)
        .arg(&mmseqs_prefix)
        .arg(work.join("mmseqs-tmp"))
        .args([
            "--min-seq-id",
            "0.9",
            "-c",
            "0.8",
            "--cov-mode",
            "0",
            "--alignment-mode",
            "3",
            "--threads",
            "1",
            "-k",
            if matches!(dataset, Dataset::Protein) {
                "5"
            } else {
                "8"
            },
        ]);
    compare_external(
        dataset,
        mmseqs,
        &["version"],
        &work.join("mmseqs_cluster.tsv"),
        ClusterEncoding::Mmseqs,
        &truth,
        required,
    )?;

    let cd_hit_output = work.join("cdhit");
    let mut cd_hit = Command::new(dataset.cdhit());
    cd_hit
        .arg("-i")
        .arg(input)
        .arg("-o")
        .arg(&cd_hit_output)
        .args([
            "-c",
            "0.9",
            "-G",
            "0",
            "-aS",
            "0.8",
            "-aL",
            "0.8",
            "-n",
            if matches!(dataset, Dataset::Protein) {
                "5"
            } else {
                "8"
            },
            "-d",
            "0",
            "-g",
            "1",
            "-T",
            "1",
        ]);
    compare_external(
        dataset,
        cd_hit,
        &["-h"],
        &cd_hit_output.with_extension("clstr"),
        ClusterEncoding::CdHit,
        &truth,
        required,
    )?;

    if matches!(dataset, Dataset::Nucleotide) {
        let uc = work.join("vsearch.uc");
        let mut vsearch = Command::new("vsearch");
        vsearch
            .arg("--cluster_fast")
            .arg(input)
            .args([
                "--id",
                "0.9",
                "--iddef",
                "2",
                "--query_cov",
                "0.8",
                "--target_cov",
                "0.8",
                "--strand",
                "plus",
                "--threads",
                "1",
            ])
            .arg("--uc")
            .arg(&uc);
        compare_external(
            dataset,
            vsearch,
            &["--version"],
            &uc,
            ClusterEncoding::Uc,
            &truth,
            required,
        )?;
    }

    Ok(())
}

fn check(command: &mut Command) -> Result<()> {
    let output = command.output()?;
    if output.status.success() {
        Ok(())
    } else {
        Err(Error::other(format!(
            "{command:?}: {}",
            String::from_utf8_lossy(&output.stderr)
        )))
    }
}

struct Measurement {
    wall_ms: f64,
    peak_rss_kb: Option<u64>,
}

fn measure(command: Command) -> Result<Measurement> {
    let mut timed = Command::new("/usr/bin/time");
    timed
        .args(["-f", "KIRA_PEAK_RSS_KB=%M"])
        .arg(command.get_program())
        .args(command.get_args());
    let effective = if Path::new("/usr/bin/time").is_file() {
        timed
    } else {
        command
    };
    let start = Instant::now();
    let output = Command::new(effective.get_program())
        .args(effective.get_args())
        .output()?;
    let stderr = String::from_utf8_lossy(&output.stderr);
    if !output.status.success() {
        let stdout = String::from_utf8_lossy(&output.stdout);
        return Err(Error::other(format!("{effective:?}: {stderr}\n{stdout}")));
    }
    Ok(Measurement {
        wall_ms: start.elapsed().as_secs_f64() * 1000.0,
        peak_rss_kb: stderr
            .lines()
            .find_map(|line| line.strip_prefix("KIRA_PEAK_RSS_KB=")?.parse().ok()),
    })
}

fn compare_external(
    dataset: Dataset,
    command: Command,
    version_args: &[&str],
    output: &Path,
    encoding: ClusterEncoding,
    truth: &Membership,
    required: bool,
) -> Result<()> {
    let tool = command.get_program().to_string_lossy().into_owned();
    let version = match Command::new(&tool).args(version_args).output() {
        Ok(probe) => [probe.stderr, probe.stdout]
            .into_iter()
            .find_map(|bytes| {
                String::from_utf8_lossy(&bytes)
                    .lines()
                    .map(str::trim)
                    .find(|line| !line.is_empty())
                    .map(str::to_owned)
            })
            .unwrap_or_else(|| "unknown".to_owned()),
        Err(error) if error.kind() == ErrorKind::NotFound && !required => {
            println!(
                "{}\t{tool}\tNA\tskipped\tNA\tNA\tNA\tNA\tNA\tNA",
                dataset.name()
            );
            return Ok(());
        }
        Err(error) => return Err(error),
    };
    let measured = measure(command)?;
    Runtime {
        dataset,
        tool: &tool,
        version: &version,
        measured,
        recall_at_2: None,
    }
    .report(output, encoding, truth, required)
}

struct Runtime<'a> {
    dataset: Dataset,
    tool: &'a str,
    version: &'a str,
    measured: Measurement,
    recall_at_2: Option<f64>,
}

impl Runtime<'_> {
    fn report(
        &self,
        output: &Path,
        encoding: ClusterEncoding,
        truth: &Membership,
        required: bool,
    ) -> Result<()> {
        let found = read_membership(BufReader::new(File::open(output)?), encoding)?;
        let metrics = compare_partitions(truth, &found)?;
        let metric = |value: Option<f64>| value.map_or("NA".to_owned(), |v| format!("{v:.6}"));
        println!(
            "{}\t{}\t{}\tok\t{:.3}\t{}\t{}\t{}\t{:.6}\t{}",
            self.dataset.name(),
            self.tool,
            self.version,
            self.measured.wall_ms,
            self.measured
                .peak_rss_kb
                .map_or("NA".to_owned(), |v| v.to_string()),
            metric(metrics.precision),
            metric(metrics.recall),
            metrics.singleton_fraction,
            metric(self.recall_at_2)
        );
        if required
            && (metrics.precision.is_none_or(|v| v < 0.95)
                || metrics.recall.is_none_or(|v| v < 0.95))
        {
            return Err(Error::other(format!(
                "{} failed the {} fixture quality gate",
                self.tool,
                self.dataset.name()
            )));
        }
        Ok(())
    }
}

struct Metrics {
    precision: Option<f64>,
    recall: Option<f64>,
    singleton_fraction: f64,
}

fn compare_partitions(truth: &Membership, found: &Membership) -> Result<Metrics> {
    if !truth.keys().eq(found.keys()) {
        return Err(Error::new(
            ErrorKind::InvalidData,
            "predicted IDs differ from truth",
        ));
    }
    let (mut expected, mut predicted, mut intersections) =
        (BTreeMap::new(), BTreeMap::new(), BTreeMap::new());
    for ((_, left), (_, right)) in truth.iter().zip(found) {
        *expected.entry(left.as_str()).or_insert(0u64) += 1;
        *predicted.entry(right.as_str()).or_insert(0u64) += 1;
        *intersections.entry((left, right)).or_insert(0u64) += 1;
    }
    let choose = |n: &u64| n.saturating_mul(n.saturating_sub(1)) / 2;
    let pairs_expected: u64 = expected.values().map(choose).sum();
    let pairs_predicted: u64 = predicted.values().map(choose).sum();
    let common: u64 = intersections.values().map(choose).sum();
    Ok(Metrics {
        precision: (pairs_predicted != 0).then(|| common as f64 / pairs_predicted as f64),
        recall: (pairs_expected != 0).then(|| common as f64 / pairs_expected as f64),
        singleton_fraction: predicted.values().filter(|&&n| n == 1).count() as f64
            / truth.len() as f64,
    })
}

fn load_queries(
    input: &Path,
    queries: &Path,
    labels: &Membership,
) -> Result<BTreeMap<String, Vec<u8>>> {
    let mut by_id = BTreeMap::new();
    parse_fasta(queries, |header, query| {
        let id = header.split_whitespace().next().unwrap_or_default();
        if by_id.insert(id.to_owned(), query).is_some() {
            return Err(Error::new(ErrorKind::InvalidData, "duplicate held-out query ID").into());
        }
        Ok(())
    })
    .map_err(Error::other)?;
    if labels.is_empty() || !labels.keys().eq(by_id.keys()) {
        return Err(Error::new(
            ErrorKind::InvalidData,
            "held-out query IDs differ from labels",
        ));
    }
    let residues: BTreeSet<_> = by_id.values().map(Vec::as_slice).collect();
    parse_fasta(input, |_, sequence| {
        if residues.contains(sequence.as_slice()) {
            return Err(Error::new(
                ErrorKind::InvalidData,
                "held-out query has an exact database match",
            )
            .into());
        }
        Ok(())
    })
    .map_err(Error::other)?;
    Ok(by_id)
}

fn search_recall(
    index: &Path,
    input: &Path,
    truth: &Membership,
    queries: &Path,
    query_labels: &Path,
    output: &Path,
) -> Result<f64> {
    let labels = read_membership(
        BufReader::new(File::open(query_labels)?),
        ClusterEncoding::Mmseqs,
    )?;
    if labels.keys().any(|id| truth.contains_key(id)) {
        return Err(Error::new(
            ErrorKind::InvalidData,
            "held-out query ID is present in the index truth",
        ));
    }
    let queries = load_queries(input, queries, &labels)?;
    let handle = IndexHandle::open(index).map_err(Error::other)?;
    let mut opts = handle.search_options();
    opts.alignment_mode = SearchAlignment::Sensitive;
    opts.min_identity = 0.75;
    opts.top_k = 2;
    let mut cluster_sizes = BTreeMap::new();
    for label in truth.values() {
        *cluster_sizes.entry(label).or_insert(0u64) += 1;
    }
    let mut report = File::create(output.join("search_quality.tsv"))?;
    writeln!(
        report,
        "query\tpostings_budget\talignment_cell_budget\trelevant\tfound\trecall_at_2"
    )?;
    let mut recall = 0.0;
    for (postings, cells) in [
        (0, 0),
        (8, 20_000),
        (opts.work_budget, opts.alignment_cell_budget),
    ] {
        opts.work_budget = postings;
        opts.alignment_cell_budget = cells;
        let mut relevant = 0;
        let mut found = 0;
        for (id, query) in &queries {
            let label = &labels[id];
            let count = cluster_sizes.get(label).copied().ok_or_else(|| {
                Error::new(
                    ErrorKind::InvalidData,
                    format!("no indexed sequences for query label {label:?}"),
                )
            })?;
            let hits = handle.search(query, &opts).map_err(Error::other)?;
            let matches = hits
                .iter()
                .filter(|hit| {
                    let hit_id = hit
                        .target_name
                        .split_whitespace()
                        .next()
                        .unwrap_or_default();
                    truth.get(hit_id) == Some(label)
                })
                .count() as u64;
            relevant += count;
            found += matches;
            writeln!(
                report,
                "{id}\t{postings}\t{cells}\t{count}\t{matches}\t{:.6}",
                matches as f64 / count as f64
            )?;
        }
        recall = found as f64 / relevant as f64;
        writeln!(
            report,
            "ALL\t{postings}\t{cells}\t{relevant}\t{found}\t{recall:.6}"
        )?;
    }
    Ok(recall)
}
