# L3Rseq Synthetic Test Suite

Automated tests for verifying the L3Rseq pipeline on synthetic data.

## Quick start

```bash
bash tests/run_tests.sh --quick            # small suite (~3 min, 310 checks)
bash tests/run_tests.sh --skip-preprocess  # without blocks 1 and 1b (~3 min, 387 checks)
bash tests/run_tests.sh                    # full suite (~4 min, 399 checks)
bash tests/run_tests.sh --no-viewer        # skip IGV viewer after tests
```

The test runner starts the IGV viewer after tests by default.
Use `--no-viewer` to suppress it (e.g., in CI).

## Test data

The `data/` directory contains pre-generated synthetic FASTQ files:

- **2 barcodes** (barcode01, barcode02) × **2 RPIs** (RPI_1, RPI_2)
- ~190 UMI clusters per RPI (~180 kept bins above threshold)
- barcode01 reads contain **C-to-T** edits at fixed sites (for `--pattern CT` testing)
- barcode02 reads contain **A-to-G** edits at fixed sites (for `--pattern AG` testing)
- Chimeric reads with mock cDNA right-clips (for BLAST filtering)
- Poly-A tails on ~30% of clusters

### Directory layout

```
data/
  raw_fastq/          5 .fastq.gz files per barcode (for step 01)
  demux/              pre-demuxed FASTQs (for step 04+)
  (RPI barcodes for step 03 are in resources/rpi_barcodes/)
  slam_test/          synthetic SLAM-seq data (pre-mapped, 40 reads with T→C gradient)
  splice_test/        synthetic splice data (pre-mapped, 30 reads)
  blast_test/         synthetic BLAST data (pre-mapped, 32 reads)
  test_regions.tsv    gene regions for counting tests (TSV format)
  test_regions.bed    gene regions for counting tests (BED format)

expected/             reference results from a validated run
  csv_CT/             step 10 CSVs with --pattern CT
  consensus_CT/       step 05 consensus FASTAs

known_molecules/      makes a library with real genes in which every molecule is known, and
                      compares the results with it (Test 10; described in docs/testing.md)
```

### Resource files used

The synthetic tests use these files from `resources/`:

| File | Used by |
|------|---------|
| `references/test_gene.fasta` | Steps 04-10 (main synthetic reference) |
| `references/test_gene_with_intron.fasta` | Splice test (Test 4) |
| `references/test_gene_ccmC.fasta`, `test_gene_nad5.fasta` | Known molecules (Test 10): *ccmC* and *ccmB*; *nad5* with an intron |
| `rpi_barcodes/RPI_Barcode_20nt.fasta` | Step 03 demux (Test 1) |
| `blast/mock_chrm/` | BLAST walk correction test (Test 5) |
| `blast/mock_cdna/` | BLAST chimeric detection test (Test 5) |

## What the tests check

| Check | Type | Tolerance |
|-------|------|-----------|
| Step 04 bin count | range | ≥ final mapped reads |
| Step 05 consensus count | exact | must match bins |
| Step 05 sequence identity | exact | ≥99% (deterministic) |
| Step 06 extracted count | exact | must match |
| Step 07 mapped read count | exact | must match |
| Step 09 editing count (EC) | tolerant | ±10% |
| Step 09 NC/SC tags | exact | must match |
| Step 10 CSV row count | exact | must match |
| CT vs AG pattern specificity | tolerant | correct pattern = high EC, wrong = low EC |
| SLAM-seq EC/SC/NC | exact | fixed C→T sites + random T→C gradient |
| Splice SJ/SI/IR tags | exact | must match |
| BLAST walk correction | exact | per-read CIGAR before→after checked |
| BLAST chimeric detection | exact | cDNA-matching clips removed |
| BLAST translocation | exact | ChrM-matching clips flagged TL:i:1 |
| Known molecules, final tables | exact | every molecule as it was put in, or gone; those of 2 to 4 reads may have up to two wrong bases (all rules: `known_molecules/check.py`) |
| Settings | exact | 43 of the 59 settings of `config.yaml` in the records of their steps (the others: docs/testing.md, Test 11) |
| Gene regions (GFF, BED, coordinates, reads) | exact | tables written by hand |
| Gene counting | tolerant | total counted vs flagstat (±20%); exact for the known molecules |
| BED/TSV equivalence | exact | BED-derived counts match TSV counts |
| Housekeeping normalization | exact | self-normalization ratio = 1.000 |

The pipeline is fully deterministic: racon runs single-threaded (`-t 1`) with
deterministic seed selection (median-length read). Consensus sequences are
identical across runs on the same container. Tools have pinned versions
(`vsearch=2.30.4` from conda, racon 1.5.0 compiled when the image is built),
so the same image gives the same output on every host. The images for amd64 and
arm64 have not been compared on whole runs.

## Real data tests

Separate from the synthetic suite, `tests/test_real_data.sh` checks the
outputs of a run on your own data (it needs `--ref` and `--input` or
`--reads`; no real data is in the repository). Run it with `--help` for the
options.

## Regenerating test data

All generators live in `tests/generators/`. Each can be re-run independently:

```bash
python3 tests/generators/generate_synthetic_data.py   # full pipeline data → tests/synthetic_data/
python3 tests/generators/generate_blast_test_data.py   # BLAST fixtures → tests/data/blast_test/
python3 tests/generators/generate_slam_test_data.py    # SLAM fixtures → tests/data/slam_test/
python3 tests/generators/generate_splice_test_data.py  # splice fixtures → tests/data/splice_test/
python3 tests/generators/generate_demo_data.py <dir>   # demo (needs minimap2) → <dir>
```

RPI barcode FASTAs live in `resources/rpi_barcodes/` and are not regenerated.
After regenerating, run the pipeline once and copy the key outputs to
`expected/` to update the reference results.
