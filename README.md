# kira-cluster

`kira-cluster` is a deterministic Rust CLI for MMseqs2-like approximate high-throughput sequence clustering/search workflows.

## Contract

The project contract is MMseqs2-like approximate high-throughput clustering:

- optimize for large FASTA/FASTQ inputs, deterministic output, and bounded work per query;
- use k-mer/minimizer candidate generation plus cascaded filters rather than exhaustive all-vs-all alignment;
- prefer stable, reproducible cluster representatives over exact transitive closure;
- expose MMseqs2-shaped commands where practical, but do not promise byte-for-byte MMseqs2 compatibility.

## Competitive Goal

`kira-cluster` is intentionally positioned as a small deterministic MMseqs2-like engine:

- reproducible clustering/search output from the same inputs, seed, and options;
- incremental multi-segment indexes with stable global sequence IDs;
- Rust-native embeddability and simple filesystem artifacts;
- high-throughput approximate clustering/search, not a full replacement for the mature MMseqs2/CD-HIT/VSEARCH feature surface.

## FASTQ Contract

- FASTQ framing, gzip/BGZF detection, multi-line records, and quality validation are delegated to `kira-fastq`.
- Sequence alphabet validation is owned by `createdb --dbtype`.
- `--dbtype nucleotide` accepts nucleotide/IUPAC symbols only.
- `--dbtype protein` accepts uppercase protein-like ASCII letters.
- `--dbtype auto` keeps ingestion permissive and resolves the DB type to nucleotide only when all records look nucleotide-like; otherwise it resolves to protein.

## Support

- `createdb <input> <dbdir>`
- `easy-cluster <input> <result_dir> <tmp_dir>` (deterministic greedy clustering)
- `build-index <dbdir> <indexdir>`
- `search-index <indexdir> <query_input> <out_tsv>`
- `update-index <indexdir> <new_dbdir>`
- `tune-index <indexdir>`
- `serve <indexdir>` (HTTP stub + core API)
- `kira_kv_engine` PGM key lookup (`kv_pgm.bin`) per segment
- Adaptive query-time pruning (`--prune-df-quantile`, `--max-seeds-per-query`, `--work-budget`)
- Fixed-k seed policy metadata (`seed_policy.json`)
- Adaptive cascade levels: `--cascade-level <fast|medium|sensitive|ultra>`
- Batch scheduler: `--batch-size`, `--gpu-memory-limit`, `--cpu-threads`
- Sensitive alignment controls: `--alignment-mode`, `--sensitivity`, `--gap-open`, `--gap-extend`
- GPU path (feature-gated): `--gpu --gpu-backend cuda`
- Runtime SIMD backend report (`avx2`, `neon`, `scalar`)
- Anti-diagonal SIMD Gotoh score kernel for AVX2/NEON with scalar tie tracking for deterministic `matches/aligned_len`
- FASTA parsing and FASTQ parsing through `kira-fastq` (plain, gzip/BGZF, multi-line FASTQ)
- Global sequence IDs across appended index segments (`global_seq_base` in `segment_meta.json`)
- Deterministic DB directory output
- Cluster outputs:
  - `clusters.tsv`
  - `rep_seqs.fasta`
- Search output TSV columns:
  `query_id`, `target_global_id`, `score`, `identity`, `coverage`, `seed_hits`, `segment_id`, `explain`, `target_name`, `target_local_id`

## Examples

```bash
cargo run -- createdb tests/data/small.fasta target/tmp/db
cargo run -- easy-cluster tests/data/small.fasta target/tmp/result target/tmp/tmp --print-plan
cargo run -- easy-cluster tests/data/cluster_small.fasta target/tmp/result target/tmp/tmp
cargo run -- easy-cluster tests/data/cluster_sensitive.fasta target/tmp/result target/tmp/tmp --alignment-mode sensitive
cargo run -- easy-cluster tests/data/cluster_small.fasta target/tmp/result target/tmp/tmp --cascade-level ultra --batch-size 2048
cargo run -- build-index target/tmp/db target/tmp/index --k 5 --m 8
cargo run -- tune-index target/tmp/index --pgm-epsilon 64 --seed-policy fixed-k
cargo run -- search-index target/tmp/index tests/data/index_query.fasta target/tmp/hits.tsv --k 5 --m 8 --top-k 10 --prune-df-quantile 0.9 --max-seeds-per-query 128
cargo run -- update-index target/tmp/index target/tmp/db2 --k 5 --m 8
cargo build --release
cargo bench --bench tool_compare
```

## Clustering benchmark

Each synthetic FASTA contains 10,000 sequences of 240 residues in 1,000
labeled families. Measurements use the median of two sequential runs on
Ubuntu 26.04.1 LTS and an Intel Core i7-12700 with one thread pinned to logical
CPU 2. Wall time includes input parsing, tool-specific database preparation,
clustering and output writing. Peak RSS comes from GNU `time`. All runs achieved
pairwise precision and recall of 1.00 on these fixtures.

| Dataset | Tool | Wall time (s) | Peak RSS (MiB) | Kira speedup |
| --- | --- | ---: | ---: | ---: |
| Protein | Kira 0.2.0 | 1.513 | 14.3 | **1.00×** |
| Protein | MMseqs2 18-8cc5c+ds-1 | 1.498 | 404.7 | 0.99× |
| Protein | CD-HIT 4.8.1 | 0.293 | 88.5 | 0.19× |
| Nucleotide | Kira 0.2.0 | 1.280 | 13.6 | **1.00×** |
| Nucleotide | MMseqs2 18-8cc5c+ds-1 | 0.466 | 31.0 | 0.36× |
| Nucleotide | CD-HIT-EST 4.8.1 | 0.375 | 24.9 | 0.29× |
| Nucleotide | VSEARCH 2.30.4 | 1.436 | 18.5 | 1.12× |

Kira speedup is the row's wall time divided by Kira's wall time on the same
dataset. Values above 1 mean Kira finished sooner. Kira used the least peak
memory on both fixtures and completed the nucleotide fixture 1.12× as fast as
VSEARCH. The runs used the benchmark's single-threaded settings with a 0.90
identity threshold and 0.80 bidirectional coverage. Score and alignment
definitions vary across tools.

Reproduce with the external tools on `PATH` and an available CPU ID in place of 2.

```bash
python3 benches/generate_cluster_benchmark.py target/cluster-benchmark-input
cargo build --locked --release

for trial in 1 2; do
  for dataset in protein nucleotide; do
    KIRA_REQUIRE_EXTERNAL=1 taskset -c 2 cargo bench --locked --bench tool_compare -- \
      "$dataset" "target/cluster-benchmark-input/$dataset.fasta" \
      "target/cluster-benchmark-input/$dataset.tsv" target/cluster-benchmark-runs
  done
done
```

## UniRef50 Trial

UniRef50 is large. Use a release build, a fast local SSD, and enough free disk for the compressed FASTA plus the uncompressed DB/index artifacts.

```bash
mkdir -p data target/uniref50
curl -L -o data/uniref50.fasta.gz \
  https://ftp.uniprot.org/pub/databases/uniprot/uniref/uniref50/uniref50.fasta.gz

cargo build --release

./target/release/kira-cluster createdb \
  data/uniref50.fasta.gz target/uniref50/db \
  --dbtype protein --threads 8

./target/release/kira-cluster easy-cluster \
  target/uniref50/db target/uniref50/clusters target/uniref50/tmp \
  --dbtype protein --min-seq-id 0.50 --cov 0.80 \
  --alignment-mode fast --cascade-level fast --threads 8 --profile \
  --profile-json target/uniref50/profile.json

./target/release/kira-cluster build-index \
  target/uniref50/db target/uniref50/index \
  --k 14 --m 20 --pgm-epsilon 64

./target/release/kira-cluster search-index \
  target/uniref50/index tests/data/cluster_small.fasta target/uniref50/hits.tsv \
  --k 14 --m 20 --top-k 10 --min-seed-hits 2 \
  --prune-df-quantile 0.90 --max-seeds-per-query 128
```

For quicker comparisons, create a representative FASTA subset first and run:

```bash
KIRA_CLUSTER_BIN=target/release/kira-cluster \
  cargo bench --bench tool_compare -- protein data/uniref50_sample.fasta labels.tsv target/bench-uniref50-sample
```

## Sensitivity defaults

- Protein clustering seeds use a reduced (Dayhoff-6) amino-acid alphabet with a
  shorter default `k`, and alignment uses BLOSUM62 by default. This lets
  clustering surface homologs well below ~90% identity (exact long k-mers almost
  never collide across diverged proteins). `--sub-matrix simple` restores flat
  match/mismatch scoring.
- The default cascade is `fast` (positional, no gapped alignment) for
  predictable speed on any input size. Pass `--alignment-mode sensitive` (or
  `--cascade-level sensitive`) to enable banded, BLOSUM62-scored gapped alignment
  that also catches indel-containing homologs.
- `--cov-mode {0,1,2,3}` selects the MMseqs2-style coverage definition:
  `0` bidirectional (default), `1` target, `2` query, `3` target/query length ratio.
  In clustering the query is the representative and the target is the member.
  Coverage uses the aligned span on each input, and `-c` is an alias for `--cov`.

For indexed searches with offsets or indels, pass
`search-index --alignment-mode sensitive` to align seed-selected candidates
without the positional identity filter. Use `--cov-mode 1` for target coverage
or `--cov-mode 2` for query coverage. Indexed pair alignment is capped at 16
million cells. `--work-budget` caps postings per query across all segments
(default 1,000,000), and `--alignment-cell-budget` caps total candidate DP cells
per query (default 256,000,000). Seed posting lists are budgeted across all segments before decoding.
Document frequencies and candidate priorities are computed over the index. The search summary reports budget-limited queries.

## Streaming input

Use `-` as the input to `createdb`, `easy-cluster`, or `search-index` to read
FASTA or FASTQ from stdin. Plain, gzip, and BGZF streams are detected from
their contents without seeking or spooling the stream.

## Rust library

The CLI uses the same library as downstream Rust applications. Use
`db::SeqDb` to open a database, `index::IndexHandle` to open an index and
search sequences, and `cluster::run_clustering` to cluster a database. The
library checks search parameters against the persisted index configuration.

## Interoperability

Use `easy-cluster --cluster-format mmseqs` for a headerless two-column
representative/member TSV. The first whitespace-delimited token of each input
header must be unique. `sequence_ids.tsv` maps those identifiers and internal
numeric IDs to the original headers. Native clustering output remains the default.

Use `--cluster-format cd-hit` for `clusters.clstr` or `--cluster-format uc`
for nucleotide `clusters.uc`. These formats include identity and coordinates
or CIGAR from Kira's own pair alignments. Exporting alignment details can require
another pass over accepted pairs.

For search, select fields with `--format-output query,target,pident,qstart,qend,tstart,tend,qcov,tcov,raw,rank_score`.
`--format-header` writes the column names. Coordinates are one-based inclusive.
`raw` is the alignment score and `rank_score` includes seed evidence. Supported
fields also include `fident`, `nident` and `alnlen`. E-values and bit scores are
not computed. In native TSV, complete headers escape backslashes, tabs, and line
breaks.

For nucleotide indexes, use `--strand plus|minus|both` to select query
orientations. Minus and both append `query_strand` to native TSV. Add `strand`
to custom output fields to show the orientation. Query coordinates refer to the
original input in ascending order. Both checks the forward orientation first,
shares the work budgets across orientations, and keeps one hit per target.

## Database snapshots and verification

`createdb` publishes a complete database generation by replacing its
`CURRENT` pointer. Indexes retain the generation they were built against.
Keep referenced generations with the database directory. Older flat databases
and their indexes remain readable.

Searches on new immutable generations check their stored fingerprint on open.
Run `index-info <indexdir> --verify` to rescan and check all referenced
sequence contents. Indexes over flat databases retain the full check on open.

## Index upgrades

Indexes created before the position-independent seed hash require a rebuild
into a new index directory from their sequence databases. The sequence database format is unchanged.

## Limitations / Experimental

- `serve` is a stub: it binds, answers a single request with a static JSON body,
  and exits. It is not a production server.
- Single-k indexes reject `--seed-policy variable-k` and `--seed-policy syncmer`.
- GPU (`--gpu --gpu-backend cuda`) is feature-gated (`--features cuda`) and falls
  back to CPU with a deterministic `KW2001 GPU_BACKEND_UNAVAILABLE_FALLBACK`
  warning when unavailable. CUDA screens flat-matrix pairs by score and the CPU
  computes the final alignment. BLOSUM62 uses the CPU.
- `roaring` hot-posting storage is feature-gated (`--features roaring`).
- Indexes use exact seeds by default. For protein indexes, use
  `build-index --seed-alphabet dayhoff6` with a suitable `--k` to include
  candidates with conservative substitutions. Searches and updates inherit
  the stored seed alphabet.

## Notes

- If GPU is requested but unavailable, deterministic warning `KW2001 GPU_BACKEND_UNAVAILABLE_FALLBACK cuda` is emitted and CPU fallback is used.
- `tool_compare` checks cluster membership against labeled protein and
  nucleotide fixtures and reports pairwise precision, recall, singleton
  fraction, and Kira recall@2 on held-out queries with shifts, indels and
  conservative substitutions. The default search profile uses a 0.75 identity
  threshold and Dayhoff-6 seeds for proteins. Each run writes
  `search_quality.tsv` with per-query and aggregate recall at three work budgets.
  Custom comparisons take a cluster-label/member-ID reference TSV and allow
  two optional trailing arguments for held-out FASTA and cluster-label/query-ID
  TSV. Set `KIRA_REQUIRE_EXTERNAL=1` to require external tools and enforce
  fixture quality thresholds.
- The comparison uses bidirectional coverage of 0.8, identity of 0.9, and one
  thread. MMseqs2 uses aligned identity, CD-HIT/CD-HIT-EST use local identity,
  and VSEARCH uses internal identity (definition 2) on the nucleotide fixture.
  These identity definitions and the local/global alignment choices can yield
  different clusters on other inputs.
