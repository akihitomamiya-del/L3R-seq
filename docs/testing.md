# Testing

Internal reference for test suite structure, coverage gaps, and known issues.

## Running tests

```bash
bash tests/run_tests.sh --quick            # Small suite, 310 checks (~3 min)
bash tests/run_tests.sh --skip-preprocess  # Without blocks 1 and 1b, 387 checks (~3 min)
bash tests/run_tests.sh                    # Full suite, 399 checks (~4 min)
bash tests/test_shell_functions.sh         # Unit tests only (~1s)
bash tests/test_step05_failures.sh         # Step 05 with failing tools (stand-ins for racon and minimap2), 29 checks
bash tests/check_racon.sh racon 1.5.0-bounded  # In the environment longread_umi: the racon of the image, as in its build
```

Use `--test N` or `--test NAME` to run a single test block, one name at a time. A name that does not
exist stops with an error. A run in which nothing was checked fails.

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

These tests start conda thousands of times, and each start takes 0.4 s. With the light one of
`tests/light_conda/`, which changes the environment without starting Python, they need about a
third of the time:

```bash
export PATH="$PWD/tests/light_conda:$PATH" L3RSEQ_CONDA_SH="$PWD/tests/light_conda/conda.sh"
```

Inside an activated environment it is like the real conda. Outside it is not: the real one goes
back to `base`, the light one to the environment in which the test was started. So a command of
the pipeline that needs an environment but does not activate it can pass here. The tests with the
real conda are there for that (`run_tests.sh`, `run_tests_snake.sh`).

## On GitHub

`.github/workflows/test.yml` is the only list of tests. It runs for every pull request, for
`main`, on Mondays and by hand, with the code of the branch in the published image
(`:latest`). A release (`docker-publish.yml`) runs the same list with its new image, on amd64
and arm64, and moves `:latest` only when everything has passed.

| Job | What it runs |
|---|---|
| `shellcheck` | The launcher, the step scripts and the scripts of steps 04 and 05 (see [Linting](#linting)) |
| `suite` | `run_tests.sh --no-viewer`, `run_tests_snake.sh`, `test_step05_failures.sh`; the viewer in a headless browser with the results of the suite, on amd64 (there is no Chrome for Testing for arm64) |
| `snakemake-test` | The bundled test data through the Snakefile: molecules per sample, gene counts, continuing a run, `skip_correct` |
| `python-test` | `check_config_sync.py`, ruff, mypy, pytest, and the run folders and damaged files described above, with the light conda |
| `image` | `test_docker_image.sh`, the image as its users start it. A pull request builds the image when it changes something that the Dockerfile compiles or installs (the list is in the job), and does not publish it. A release tests the one it has published |

A failure in any job fails the run. The jobs in the image run as root; the job `image` starts it as
ordinary users too. In a pull request that changes the Dockerfile, the other jobs still use the
published image. `L3Rseq`, `scripts/`, `src/`, `resources/` and most of `igv_viewer/` are only copied
into the image, so a change of them does not build it. The release is the first to test that copy.

## Test blocks

| Block | Scope | Skipped by |
|-------|-------|-----------|
| TEST 1 | Steps 01-03 (preprocess) | `--skip-preprocess`, `--quick` |
| TEST 1b | Filter step | `--skip-preprocess`, `--quick` |
| TEST 1c | Negative/error tests | never (always runs) |
| TEST 1d-1f | Step 03 ambiguous RPIs, RPI files with few reads, failing tools and very long reads | never |
| TEST 1g | Step 04: a read is assigned by its whole UMI | never |
| TEST 1h | Step 04: a UMI one substitution from a much larger UMI is joined to it (`umi_join_ratio`) | never |
| TEST 1i | Step 04: a UMI with one inserted base is joined when its reads show it; the length rule of the join (`umi_join_length_tol`); the old default flank | never |
| TEST 1j | Step 07: second mapping pass for the sequences left unmapped (`map_second_pass`); a molecule that the mapper loses stops the step | never |
| TEST 2 | Steps 04-10, CT pattern; speed-up and consensus-setting checks (among them the window plan of step 05 on 12 made-up bins, and the bin writer); `flag-bins` with and without `--low-reads` | never; with `--quick` only one of the four samples is compared with the expected results |
| TEST 2b | CT,AG dual pattern | `--quick` |
| TEST 3 | SLAM-seq + count-pattern | never |
| TEST 4 | Splicing + introns | never |
| TEST 5 | BLAST + walk correction | never |
| TEST 10 | [Known molecules](#known-molecules): steps 01-12 with both launchers, every molecule compared with what was put in | never |
| TEST 11 | The settings of `config.yaml` reach their steps, with both launchers (`test_settings.py`): 43 of the 59 get another value than the shipped one, and the records of the steps must show it. `test_run_folders.py` changes 9 others, the last 7 belong to UMIC-seq | never |
| TEST 6 | IGV viewer API | never |
| TEST 7 | Plot generation | `--quick` |
| TEST 8 | `L3Rseq regions` against tables written by hand (`test_regions.sh`), gene counting (step 11), splice-aware counting (8f) | `--quick` |
| TEST 9 | Shell functions (`test_shell_functions.sh`), unit tests in the environments `UMIC-seq` and `analysis` | never |
| dispatcher | Arguments of `L3Rseq` (`test_dispatcher.sh`) | never |

## Known molecules

Most tests compare a result with an earlier result, or look at one step. TEST 10 compares the
final tables with the truth. `tests/known_molecules/library.py` makes three samples of molecules
whose start, 3' end, tail, edited sites and labels are known, and `check.py` looks for every one of
them in the tables of step 10. It must be there once, in its own sample, as it was put in, or must
be gone. The counts of step 07, the sites of step 08, every line of the tables of step 11 and the
summary must fit too. The genes, the edited sites and the build of the reads are real, the
molecules are made up. Each run always gets the same library.

| Run | Launcher | Library | Settings |
|---|---|---|---|
| `labelling` | Snakemake | 641 molecules, 8,057 reads | For a labelling experiment: two reads are enough, both repairs of step 09, BLAST, flags |
| `as_shipped` | `L3Rseq` | 641 molecules, 7,897 reads | `config.yaml`, with a second kind of editing and labels counted |
| `no_5_primer` | `L3Rseq` | the same reads | The same without a 5' primer (`target_fwd: ""`) |
| `intron` | `L3Rseq` | 123 molecules, 1,651 reads | *nad5* with its first intron, mapped with `splice:hq` |

| Molecules that must come back (`labelling`, all samples) | |
|---|---|
| *ccmC* as in the plant; *ccmB* in the same samples; completely unedited | 180; 72; 24 |
| tail of 70-200 A; of 300-450 A; with another base inside; beginning with G | 18; 12; 12; 12 |
| 3' end right behind an edited site; label 1, 2 or 3 bases before the 3' end | 18; 36 |
| labels on both sides of an edited base | 18 |
| short, 38-78 bases | 18 |
| 2, 3 or 4 reads; 300 reads; reads without any error | 45; 2; 12 |
| UMI with an error in some reads (one molecule); UMIs one base apart (two molecules) | 18; 12 |
| some reads mixed with another molecule by PCR; two genes joined in one molecule | 12; 9 |
| primer bound further inside the gene | 9 |

| Molecules that must be gone | | Left out by |
|---|---|---|
| adapter at both ends; no adapter | 12; 12 | step 02 |
| unknown index | 12 | step 03 |
| a single read | 36 | step 04 |
| no 5' primer; other bases in front of it | 12; 9 | step 06 |
| foreign sequence | 9 | step 07 |

A difference is accepted only where the reads or the aligner leave no other way (the rules are in
`check.py`):

- a start or 3' end that the aligner must prefer to the true one, for example where the gene goes on
  with A like the tail
- a tail that is one base or 5 % longer or shorter, if this is the middle length of its reads
- up to two wrong bases in a molecule of 2 to 4 reads, which cannot outvote all mistakes. Four of
  five such molecules must have none

```bash
bash tests/run_tests.sh --no-viewer --test known     # about 20 s on 8 cores
L3Rseq viewer --dir tests/output                     # the molecules, as known_molecules/<run>/run
# the same, or single runs of it, into a folder of your own:
/opt/miniforge/envs/l3rseq_py/bin/python tests/known_molecules/run.py <new folder> as_shipped
```

If something is wrong, the test shows the first lines and `<run>/wrong.txt` has all of them. The
name of a molecule is in the name of its reads (`in/`) and in `truth.json`. The references are
`test_gene_ccmC.fasta` (*ccmC* and *ccmB*) and `test_gene_nad5.fasta` in `resources/references/`,
because the viewer looks only there.

## Coverage gaps (as of 2027-01-02)

| Feature | Notes |
|---------|-------|
| UMIC-seq (`umi_method: umic-seq`) | TEST 1e runs it on two small samples and compares the number of groups. Not in TEST 10; TEST 11 leaves its settings out |
| `flag-bins` | TEST 2 and the unit tests check its rules and tables. TEST 10 has no PCR copies and no carry-over between samples |
| BLAST hits together with everything else | TEST 5 has them in alignments made for it. In TEST 10 no molecule has one |
| Molecules below 80 bases in a splice-aware run | `splice:hq` loses many of them, so the run `intron` has none |
| Molecules longer than 1,700 bases; the RT primer bound inside the gene; two molecules in one read; reads that end inside the adapter | In no test |
| Several introns in one molecule | In unit tests only |
| Genes on the minus strand | Step 09 has unit tests with such alignments. That step 11 counts both strands is in no test |
| An intron file for another reference, or with start and end exchanged; `discover-introns` with reads on several references | In no test. The name of the reference in an intron file is not looked at |
| Values without a meaning: `XY` as `pattern` or `count_pattern`, `min_frac` or `min_af` above 1 | Not refused: nothing is found or counted, without a message |
| Step 04 takes the reads that `--prefilter` has kept; step 06 uses `target_min_overlap`; step 05 lists the tails that it could not measure (`runs_left_open.tsv`) | In no test: each could stop working without a failure here |
| Options on the command line | TEST 11 gives the settings in a config file. Not tested are `--verbose`, `--prefix`, `--no-target-fwd` and `--var` (`target_fwd: ""` in the config is, in TEST 10), nor `--chr`, `--name-pattern` and `--feature-type` of `L3Rseq regions` |
| The pages of the viewer on arm64 | The browser tests run on amd64 only |
| Docker on macOS and Windows | `test_docker_image.sh` and `test_bind_mount.sh`, by hand |

## Linting

GitHub checks Python with ruff and mypy, and the shell scripts of the pipeline with
shellcheck (warnings and errors; the rules left out are listed in the job `shellcheck` of
`test.yml`). shellcheck is not in the image:

```bash
shellcheck -S warning -e SC1090,SC1091,SC2034,SC2154,SC2155,SC2188,SC2320 L3Rseq scripts/*.sh
# steps 04 and 05
shellcheck -S warning -e SC1090,SC1091,SC2034,SC2154,SC2155,SC2188,SC2320,SC2209,SC2213 \
    longread_umi_L3Rseq/*.sh longread_umi_L3Rseq/scripts/*.sh
```

The scripts of `tests/` are not checked.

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
