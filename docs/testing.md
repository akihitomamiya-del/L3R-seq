# Testing

Internal reference for test suite structure, coverage gaps, and known issues.

## Running tests

```bash
bash tests/run_tests.sh --quick            # Smoke test (~3 min, 233 checks) — good for CI
bash tests/run_tests.sh --skip-preprocess  # Skip steps 01-03 (~30s)
bash tests/run_tests.sh                    # Full suite, 314 checks (~4 min)
bash tests/test_shell_functions.sh         # Unit tests only (~1s)
bash tests/test_step05_failures.sh         # Step 05 with failing tools (stand-ins for racon and minimap2), 28 checks
bash tests/check_racon.sh racon 1.5.0-bounded  # In the environment longread_umi: the racon of the image, as in its build
```

Use `--test N` or `--test NAME` to run a single test block.

`tests/test_run_folders.py` runs a small library through both launchers and then
continues, repeats, changes, copies and damages the run ([run folders](run-folders.md)).
Three smaller files test damaged input of steps 01 to 03, options of the launchers and
the alignments of step 07. They need the named conda environments:

```bash
source activate l3rseq_py
export PATH="$PATH:/opt/miniforge/envs/NanoporeMap/bin:/opt/miniforge/envs/cutadaptenv/bin"
python tests/test_run_folders.py -j 8              # about 6 min on 8 cores
python tests/test_run_folders.py files_of_the_user # one test
python tests/test_input_audit.py
python tests/test_launcher_audit.py
PYTHONPATH=src pytest -q tests/test_mapping_audit.py
```

`L3R_TEST_TREE=<checkout>` runs the first three against another checkout.

## Test blocks

| Block | Scope | Skipped by |
|-------|-------|-----------|
| TEST 1 | Steps 01-03 (preprocess) | `--skip-preprocess` |
| TEST 1b | Filter step | `--skip-preprocess` |
| TEST 1c | Negative/error tests | never (always runs) |
| TEST 1d-1f | Step 03 ambiguous RPIs, RPI files with few reads, failing tools and very long reads | never |
| TEST 1g | Step 04: a read is assigned by its whole UMI | never |
| TEST 1h | Step 04: a UMI one substitution from a much larger UMI is joined to it (`umi_join_ratio`) | never |
| TEST 1i | Step 04: a UMI with one inserted base is joined when its reads show it; the length rule of the join (`umi_join_length_tol`); the old default flank | never |
| TEST 1j | Step 07: second mapping pass for the sequences left unmapped (`map_second_pass`) | never |
| TEST 2 | Steps 04-10, CT pattern; speed-up and consensus-setting checks (among them the window plan of step 05 on 12 made-up bins, and the bin writer); `flag-bins` with and without `--low-reads` | never |
| TEST 2b | CT,AG dual pattern | `--quick` |
| TEST 3 | SLAM-seq + count-pattern | `--quick` |
| TEST 4 | Splicing + introns | `--quick` |
| TEST 5 | BLAST + walk correction | `--quick` |
| TEST 6 | IGV viewer API | `--quick` |
| TEST 7 | Plot generation | `--quick` |
| TEST 8 | Gene counting (step 11) + splice-aware counting (8f) | `--quick` |

## Coverage gaps (as of 2026-04-04)

### High impact — functional code never exercised

| # | Feature | Risk |
|---|---------|------|
| 2 | `--no-target-fwd` | Changes step 06 extraction to skip forward primer. Never invoked in any test. |
| 3 | `regions --append` | Adds regions to an existing file. |
| 5 | Multi-gene counting (step 11) | Main pipeline test has 1 gene (`test_gene`). Test 8f adds splice-aware counting with 3 regions (exon1/intron/exon2) on the splice dataset. Real-world multi-gene with overlapping regions and cross-gene isoform discovery remain untested. |
| 6 | Multi-chromosome references | All tests use single-contig `test_gene.fasta`. Multi-chromosome FAI reference matching in the viewer and step 07 is untested. |
| 7 | `validate_introns()` | Input validation function in `L3Rseq` for BED format, `start >= end`, bad extensions, empty files — never called in tests. |

### Low impact — edge cases and defensive paths

| Feature | Notes |
|---------|-------|
| `--verbose` | Alters stderr routing only |
| Empty FASTQ / malformed BAM input | No defensive tests |
| Invalid `--pattern` values (e.g., "XY") | Passes through unchecked to LoFreq/step 09 |
| `--prefix`, `--target-fwd/rev`, `--var` overrides | Always use defaults in tests |
| DS:i: tag in SAM/CSV output | Never explicitly validated |
| Combined SLAM + splice + BLAST in one run | Each tested in isolation, never combined |
| Step 09 with `--introns` but zero spliced reads | Splice test always includes spliced reads |
| Step 10 TL column value validation | Column exists but values not checked in CSV |

## Dispatcher test coverage

The `L3Rseq` dispatcher (argument parsing, subcommand routing, `--help` output)
is tested in `tests/test_dispatcher.sh`. Remaining gaps:

- Invalid argument combinations (e.g., `--ref` without a file)
- Help text for individual subcommands (`L3Rseq map --help`)

## Linting

Shell scripts are not currently linted. Adding shellcheck would catch common
bugs (unquoted variables, incorrect test operators, unreachable code).

```bash
# Manual shellcheck run (shellcheck must be installed)
shellcheck -x L3Rseq scripts/*.sh longread_umi_L3Rseq/scripts/*.sh
```

Known: `scripts/04_umi.sh` has one intentional `# shellcheck disable=SC2086`
for unquoted expansion.

## Known issues (as of 2026-04-04)

### Pipeline logic

| # | Severity | File : Line | Description |
|---|----------|-------------|-------------|
| P1 | **Fixed** (v1.2.3) | `src/l3rseq/count.py` | **Coverage depth ignored `--min-mapq`.** `samtools depth` was called without `-Q`, so low-MAPQ reads inflated coverage plots even when `--min-mapq` filtered them from the gene counts. `generate_coverage` now passes `-Q` when `--min-mapq` is above 0. (The unused bash twin in `scripts/11_count.sh` is unchanged.) |
| P2 | Closed | `L3Rseq` | ~~Step 07 intermediate cleanup is a no-op.~~ **Settled after v1.2.3 by keeping the files.** The clean-up of `aligned.sam` / `aligned.bam` matched nothing since commit `53b478e` (2026-04-02) gave the files the RPI prefix, so every run since then has kept them. The dead code was removed and the help text and `docs/code-overview.md` now say what `--keep-intermediates` covers (steps 02-04). |
| P3 | Low | `scripts/11_count.sh:148` | **Fallback BAM discovery uses old naming.** Globs for `*/primary.sort.bam` but post-rename files are `*_primary.sort.bam`. Only affects the edge case of passing a non-standard directory to `L3Rseq count`. Fix: `*/*_primary.sort.bam`. |

### Test suite

All items fixed in commit `5820e8f`.

| # | Status | Description |
|---|--------|-------------|
| T1 | **Fixed** | Variant check now sample-aware — RPI_1 asserts non-empty, RPI_2 accepts empty. |
| T2 | **Fixed** | `check_range` floors lower bound at 1 when expected > 0. |
| T3 | **Fixed** | Three `grep -c` calls guarded with `\|\| true`. |
| T4 | **Fixed** | Test 1b split into own `should_run 1b` block. |
| T5 | **Fixed** | `OUT` set as default before test blocks; `--test` without value errors. |
| T6 | **Fixed** | Row count uses `tail -n +2 \| wc -l` instead of `grep -cv '^gene'`. |
