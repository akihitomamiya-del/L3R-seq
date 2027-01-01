#!/bin/bash
# tests/run_tests_snake.sh — Phase 4 snakemake test parity harness
#
# Proves the snakemake execution path produces byte-identical step 09
# (corrected BAM) and step 11 (gene counts) output to the bash dispatcher
# (`L3Rseq run`) on the synthetic fixtures. CI runs this after the existing
# bash-path quick test, so any future drift between the two paths fails CI.
#
# What it does:
#
#   1. Generates the bash baseline at tests/output/pipeline_CT/ if missing
#      (runs `bash tests/run_tests.sh --quick --no-viewer --test 2`),
#      then runs the bash `count` subcommand to populate
#      tests/output/pipeline_CT/11_count/ with `--min-frac 0.3`.
#
#   2. Pre-stages tests/output/snake_quick/03_demux/ from tests/data/demux/
#      so snakemake resumes from step 04 with the *same* step-04 input the
#      bash baseline used. (The Snakefile has no --start-at equivalent,
#      and starting from raw_fastq diverges at the demux step — that's a
#      separate, expected drift; pre-staging isolates the comparison to
#      the steps where parity matters.)
#
#   3. Runs `snakemake --cores N --configfile tests/config_synthetic.yaml`
#      (l3rseq_py env). The synthetic config enables step 11 with
#      tests/data/test_regions.tsv and `min_frac=0.3`, matching the bash
#      side.
#
#   4. Diffs the equivalent files between the two output trees:
#        - step 09: `samtools view | sort | cmp` for each corrected BAM
#        - step 11: text diff of gene_counts_all.tsv (set-equal via sort)
#                   and per-sample / coverage TSVs
#
#   5. Exits 0 on full match, non-zero with a clear summary on any drift.
#
# Usage:
#   bash tests/run_tests_snake.sh             # full harness
#   bash tests/run_tests_snake.sh --cores 8   # override snakemake cores
#   bash tests/run_tests_snake.sh --refresh   # force-regenerate bash baseline
#
# Exit codes:
#   0   all comparisons identical
#   1   one or more files drifted (details in stdout)
#   2   harness setup failed (missing fixture, env, etc.)

set -euo pipefail

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$REPO_ROOT"

PY_ENV_BIN="/opt/miniforge/envs/l3rseq_py/bin"
SAMTOOLS="/opt/miniforge/envs/NanoporeMap/bin/samtools"

DEMUX_FIXTURE="$SCRIPT_DIR/data/demux"
REGIONS="$SCRIPT_DIR/data/test_regions.tsv"
CONFIG="$SCRIPT_DIR/config_synthetic.yaml"

CORES=4
REFRESH_BASELINE=0
MODE="full"
while [ $# -gt 0 ]; do
    case "$1" in
        --cores)    CORES="${2:?}"; shift 2 ;;
        --refresh)  REFRESH_BASELINE=1; shift ;;
        --mode)     MODE="${2:?}"; shift 2 ;;
        -h|--help)
            sed -n '2,45p' "$0" | sed 's/^# \{0,1\}//'
            exit 0 ;;
        *) echo "Unknown option: $1" >&2; exit 2 ;;
    esac
done

# `full`         — bash 1→10 + count vs snake 1→11 (full DAG)
# `skip-correct` — bash 1→7 + count   vs snake 1→7+11 (skip_correct=true), proves
#                  the new flag closes the bash-vs-snake gap for the no-editing
#                  workflow. count.py auto-falls-back to 07_map/ when 09_correct/
#                  is absent.
case "$MODE" in
    full)
        BASH_OUT="$SCRIPT_DIR/output/pipeline_CT"
        SNAKE_OUT="$SCRIPT_DIR/output/snake_quick"
        ;;
    skip-correct)
        BASH_OUT="$SCRIPT_DIR/output/pipeline_skip_correct"
        SNAKE_OUT="$SCRIPT_DIR/output/snake_quick_skip"
        ;;
    *)
        echo "ERROR: unknown --mode '$MODE' (expected 'full' or 'skip-correct')" >&2
        exit 2
        ;;
esac

# ---------------------------------------------------------------------------
# Pre-flight checks
# ---------------------------------------------------------------------------
[ -x "$PY_ENV_BIN/snakemake" ] || {
    echo "ERROR: $PY_ENV_BIN/snakemake not found. Is the l3rseq_py env installed?" >&2
    exit 2
}
[ -x "$SAMTOOLS" ] || {
    echo "ERROR: $SAMTOOLS not found." >&2
    exit 2
}
[ -f "$CONFIG" ] || {
    echo "ERROR: $CONFIG not found." >&2
    exit 2
}
[ -d "$DEMUX_FIXTURE" ] || {
    echo "ERROR: $DEMUX_FIXTURE not found (synthetic demux fixture)." >&2
    exit 2
}
[ -f "$REGIONS" ] || {
    echo "ERROR: $REGIONS not found (synthetic regions TSV)." >&2
    exit 2
}

echo "========================================"
echo "Phase 4 — Snakemake parity harness ($MODE mode)"
echo "========================================"
echo "  Repo root: $REPO_ROOT"
echo "  Bash baseline:  $BASH_OUT"
echo "  Snakemake out:  $SNAKE_OUT"
echo "  Cores: $CORES"
echo ""

# ---------------------------------------------------------------------------
# Step 1: bash baseline (run_tests.sh --quick + step 11)
# ---------------------------------------------------------------------------
if [ "$REFRESH_BASELINE" -eq 1 ]; then
    echo "[1/4] --refresh: removing existing bash baseline ..."
    rm -rf "$BASH_OUT"
fi

# Marker for "bash baseline pipeline already produced what we need to diff":
# full mode wants steps 04-10 (so 09_correct/ is the indicator), skip-correct
# mode only goes through step 07.
if [ "$MODE" = "full" ]; then
    BASELINE_MARKER="$BASH_OUT/09_correct"
else
    BASELINE_MARKER="$BASH_OUT/07_map"
fi

if [ ! -d "$BASELINE_MARKER" ]; then
    if [ "$MODE" = "full" ]; then
        echo "[1/4] Bash baseline missing — running bash tests/run_tests.sh --quick --no-viewer --test 2 ..."
        # `--test 2` runs only the steps 04-10 pipeline block; that's all the
        # parity test compares. Avoid running test 1 (preprocess) and test 8
        # (counting) here — we run step 11 explicitly below with the same
        # parameters the snake config uses.
        mkdir -p "$SCRIPT_DIR/output"   # a fresh checkout has no tests/output yet
        bash "$SCRIPT_DIR/run_tests.sh" --quick --no-viewer --test 2 \
            > "$SCRIPT_DIR/output/_bash_baseline.log" 2>&1 || {
                echo "ERROR: bash baseline run_tests.sh failed. Log:" >&2
                tail -50 "$SCRIPT_DIR/output/_bash_baseline.log" >&2
                exit 2
            }
    else
        echo "[1/4] Running the dispatcher with skip_correct and automatic counting ..."
        rm -rf "$BASH_OUT"
        mkdir -p "$BASH_OUT"
        printf "skip_correct: 'true'\nregions: %s\nmin_frac: 0.3\n" "$REGIONS" > "$BASH_OUT/skip.yaml"
        "$REPO_ROOT/L3Rseq" run --config-file "$BASH_OUT/skip.yaml" \
            --input "$DEMUX_FIXTURE" \
            --outdir "$BASH_OUT" \
            --ref resources/references/test_gene.fasta \
            --pattern CT --method longread-umi \
            --threads "$CORES" --start-at 4 \
            > "$SCRIPT_DIR/output/_bash_baseline.log" 2>&1 || {
                echo "ERROR: bash baseline L3Rseq run failed. Log:" >&2
                tail -50 "$SCRIPT_DIR/output/_bash_baseline.log" >&2
                exit 2
            }
    fi
    echo "  Done."
else
    echo "[1/4] Bash baseline already present at $BASH_OUT — skipping."
    echo "      (Use --refresh to force regeneration.)"
fi

if [ "$MODE" = "skip-correct" ]; then
    if [ ! -s "$BASH_OUT/11_count/gene_counts_all.tsv" ] ||
       [ -e "$BASH_OUT/08_variants" ] || [ -e "$BASH_OUT/09_correct" ] || [ -e "$BASH_OUT/10_csv" ]; then
        echo "ERROR: skip_correct must count the current mapping directly. Refresh the baseline." >&2
        exit 2
    fi
fi

# Run step 11 on the bash baseline if not already there.
if [ ! -f "$BASH_OUT/11_count/gene_counts_all.tsv" ]; then
    echo "[1/4] Running bash step 11 (L3Rseq count) on baseline ..."
    "$REPO_ROOT/L3Rseq" count \
        --input "$BASH_OUT" \
        --outdir "$BASH_OUT" \
        --regions "$REGIONS" \
        --min-frac 0.3 \
        > "$SCRIPT_DIR/output/_bash_count.log" 2>&1 || {
            echo "ERROR: bash L3Rseq count failed. Log:" >&2
            tail -50 "$SCRIPT_DIR/output/_bash_count.log" >&2
            exit 2
        }
    echo "  Done."
else
    echo "[1/4] Bash step 11 output already present — skipping."
fi

# ---------------------------------------------------------------------------
# Step 2: pre-stage 03_demux/ + run snakemake
# ---------------------------------------------------------------------------
echo ""
echo "[2/4] Pre-staging snake_quick/03_demux/ from $DEMUX_FIXTURE ..."
rm -rf "$SNAKE_OUT"
mkdir -p "$SNAKE_OUT/03_demux"
# Copy (not symlink) — snakemake's mtime-based resume logic compares against
# the materialized files, and a directory symlink can confuse the checkpoint.
cp -r "$DEMUX_FIXTURE"/barcode01 "$SNAKE_OUT/03_demux/"
cp -r "$DEMUX_FIXTURE"/barcode02 "$SNAKE_OUT/03_demux/"
echo "  Copied $(find "$SNAKE_OUT/03_demux" -name '*.fastq' | wc -l) demuxed FASTQs."

# Snakemake takes ONE --config flag with space-separated `key=val` pairs;
# repeating the flag overwrites earlier values. Build the override list once
# so dry-run and actual run see the same overrides.
SNAKE_OVERRIDE="output_dir=$SNAKE_OUT"
if [ "$MODE" = "skip-correct" ]; then
    SNAKE_OVERRIDE="$SNAKE_OVERRIDE skip_correct=true"
fi

# DAG contract assertion (only meaningful in skip-correct mode): with
# 03_demux/ pre-staged, snakemake can fully enumerate the post-checkpoint
# DAG, so a dry-run must show zero variants/correct/export_csv jobs when
# skip_correct=true. Catches "flag wired wrong" before any computation.
if [ "$MODE" = "skip-correct" ]; then
    echo ""
    echo "[2/4] DAG contract: dry-run must NOT include rules variants/correct/export_csv ..."
    DRY_LOG="$SCRIPT_DIR/output/_snake_dryrun.log"
    "$PY_ENV_BIN/snakemake" \
        --configfile "$CONFIG" \
        --cores 1 --dry-run \
        --config $SNAKE_OVERRIDE \
        > "$DRY_LOG" 2>&1 || {
            echo "ERROR: dry-run failed. Log tail:" >&2
            tail -40 "$DRY_LOG" >&2
            exit 2
        }
    for r in variants correct export_csv; do
        if grep -qE "^${r} +[0-9]+$" "$DRY_LOG"; then
            n=$(grep -E "^${r} +[0-9]+$" "$DRY_LOG" | awk '{print $2}')
            echo "  [FAIL] dry-run scheduled $n '$r' job(s); skip_correct should exclude this rule"
            tail -40 "$DRY_LOG" >&2
            exit 1
        fi
    done
    echo "  [OK]   no variants/correct/export_csv jobs scheduled."
fi

# DAG contract (both modes): which RPI files become samples. Step 03 writes a
# FASTQ for every RPI of the barcode file, also for RPIs that are not in the
# library; a file with fewer than 10 reads is no sample (the rule of step 04,
# STEP04_MIN_READS). The Snakefile reads only the first 40 lines of a file
# for this. (Until v1.2.9 it counted every line of every file each time the
# job graph was built: minutes for a run of 100 GB.) Four files are staged:
# no read, 9 reads, 10 reads, and a whole fixture file.
# The same dry run shows that the Snakefile hands umi_join_ratio to step 04:
# it is given a value that is no default anywhere (7) and must appear among the
# last arguments of the step-04 command of both samples.
echo ""
echo "[2/4] DAG contract: an RPI file with fewer than 10 reads is no sample; umi_join_ratio reaches step 04 ..."
RPI_CHECK="$SCRIPT_DIR/output/_snake_rpi_check"
rm -rf "$RPI_CHECK"
mkdir -p "$RPI_CHECK/in/barcode01" "$RPI_CHECK/out/03_demux/barcode01"
cp "$DEMUX_FIXTURE/barcode01/barcode01_RPI_1.fastq" "$RPI_CHECK/out/03_demux/barcode01/"
awk 'NR <= 36' "$DEMUX_FIXTURE/barcode01/barcode01_RPI_1.fastq" > "$RPI_CHECK/out/03_demux/barcode01/barcode01_RPI_5.fastq"
awk 'NR <= 40' "$DEMUX_FIXTURE/barcode01/barcode01_RPI_1.fastq" > "$RPI_CHECK/out/03_demux/barcode01/barcode01_RPI_6.fastq"
: > "$RPI_CHECK/out/03_demux/barcode01/barcode01_RPI_7.fastq"
RPI_LOG="$SCRIPT_DIR/output/_snake_rpi_check.log"
"$PY_ENV_BIN/snakemake" \
    --configfile "$CONFIG" \
    --cores 1 --dry-run --printshellcmds \
    --config input_dir="$RPI_CHECK/in" output_dir="$RPI_CHECK/out" umi_join_ratio=7 \
    > "$RPI_LOG" 2>&1 || {
        echo "ERROR: dry-run failed. Log tail:" >&2
        tail -40 "$RPI_LOG" >&2
        exit 2
    }
RPI_SAMPLES=$(grep -oE 'rpi=barcode01_RPI_[0-9]+' "$RPI_LOG" | sort -u | tr '\n' ' ')
if [ "$RPI_SAMPLES" = "rpi=barcode01_RPI_1 rpi=barcode01_RPI_6 " ]; then
    echo "  [OK]   samples of the dry run: the files with 10 reads and with all reads; not those with 0 and 9 reads."
else
    echo "  [FAIL] samples of the dry run: '$RPI_SAMPLES' (expected RPI_1 and RPI_6 only; see $RPI_LOG)"
    exit 1
fi
# the step-04 command ends with: ... <5' flank> <3' flank> <join ratio>
#     <length tolerance of the join> <errors in the 3' flank>
RPI_RATIO=$(grep -c 'run_step_04 .* CTGAC TGGAATTCTCGGGTGCCAAGGA 7 20 3$' "$RPI_LOG" || true)
if [ "$RPI_RATIO" = "2" ]; then
    echo "  [OK]   umi_join_ratio=7, umi_join_length_tol and umi_flank_errors are the last arguments of the step-04 command of both samples."
else
    echo "  [FAIL] umi_join_ratio=7 was found in $RPI_RATIO step-04 command(s), expected 2 (see $RPI_LOG)"
    exit 1
fi
# A configfile written for v1.2.10 or earlier has none of the keys added
# since. Every one of them must then get the default of config.yaml (the
# default `L3Rseq run` uses), not an empty value: the second mapping pass was
# off for such a file in a first version of this change. Run from another
# folder, so that the repo's config.yaml is not laid under the file.
OLD_CFG="$SCRIPT_DIR/output/_snake_old_config.yaml"
OLD_LOG="$SCRIPT_DIR/output/_snake_old_config.log"
grep -v -E '^(umi_flank_errors|umi_join_length_tol|consensus_window|consensus_run_vote|map_second_pass|lofreq_strand_filter|restore_clipped_ends):' \
    "$CONFIG" > "$OLD_CFG"
( cd "$RPI_CHECK" && "$PY_ENV_BIN/snakemake" -s "$REPO_ROOT/Snakefile" --directory "$RPI_CHECK" \
    --configfile "$OLD_CFG" --cores 1 --dry-run --printshellcmds \
    --config input_dir="$RPI_CHECK/in" output_dir="$RPI_CHECK/out" \
        ref="$REPO_ROOT/resources/references/test_gene.fasta" \
        rpi_fasta="$REPO_ROOT/resources/rpi_barcodes/RPI_Barcode_20nt.fasta" \
        regions="$REPO_ROOT/tests/data/test_regions.tsv" ) > "$OLD_LOG" 2>&1 || {
        echo "ERROR: dry-run with a configfile without the new keys failed. Log tail:" >&2
        tail -40 "$OLD_LOG" >&2
        exit 2
    }
OLD_OK=0
grep -q 'run_step_04 .* 5 20 3$' "$OLD_LOG" && OLD_OK=$((OLD_OK + 1))                               # length rule, flank errors
grep -q "run_step_05 .* 0 '' auto 1$" "$OLD_LOG" && OLD_OK=$((OLD_OK + 1))                          # window plan, run vote
grep -q "run_step_07 .* lr:hq '-k11 -w5 -n2 -m20 -s40'$" "$OLD_LOG" && OLD_OK=$((OLD_OK + 1))       # second pass
grep -q "run_step_08 .* CT '' 0$" "$OLD_LOG" && OLD_OK=$((OLD_OK + 1))                              # no strand filter
if [ "$OLD_OK" = "4" ]; then
    echo "  [OK]   a configfile without the keys added after v1.2.10 gets their defaults in steps 04, 05, 07 and 08."
else
    echo "  [FAIL] a configfile without the new keys: $OLD_OK of 4 defaults found in the commands (see $OLD_LOG)"
    exit 1
fi
rm -rf "$RPI_CHECK"

echo ""
echo "[2/4] Running snakemake --cores $CORES --configfile tests/config_synthetic.yaml --config $SNAKE_OVERRIDE ..."
SNAKE_LOG="$SCRIPT_DIR/output/_snake_run.log"
if ! "$PY_ENV_BIN/snakemake" \
        --configfile "$CONFIG" \
        --cores "$CORES" \
        --config $SNAKE_OVERRIDE \
        > "$SNAKE_LOG" 2>&1; then
    echo "ERROR: snakemake run failed. Log tail:" >&2
    tail -80 "$SNAKE_LOG" >&2
    exit 2
fi
echo "  Done."

# DAG contract (full mode): flag_low_reads reaches the step-12 command only
# when it is switched on (flag_bins: true writes 12_flags/, which this run
# does not have, so the dry run plans that one job and prints its command).
if [ "$MODE" = "full" ]; then
    FLAGS_LOG="$SCRIPT_DIR/output/_snake_flags_dryrun.log"
    : > "$FLAGS_LOG"
    for _low in true false; do
        "$PY_ENV_BIN/snakemake" \
            --configfile "$CONFIG" \
            --cores 1 --dry-run --printshellcmds \
            --config $SNAKE_OVERRIDE flag_bins=true flag_low_reads=$_low \
            > "$FLAGS_LOG.$_low" 2>&1 || {
                echo "ERROR: dry-run with flag_bins=true failed. Log tail:" >&2
                tail -40 "$FLAGS_LOG.$_low" >&2
                exit 2
            }
        cat "$FLAGS_LOG.$_low" >> "$FLAGS_LOG"
    done
    if [ "$(grep -c 'l3rseq.flag_bins --input .* --low-reads ' "$FLAGS_LOG.true")" = "1" ] \
       && [ "$(grep -c 'l3rseq.flag_bins --input' "$FLAGS_LOG.false")" = "1" ] \
       && [ "$(grep -c -e '--low-reads ' "$FLAGS_LOG.false")" = "0" ]; then
        echo "  [OK]   flag_low_reads=true adds --low-reads to the step-12 command; false does not."
    else
        echo "  [FAIL] flag_low_reads is not handed to the step-12 command as expected (see $FLAGS_LOG)"
        exit 1
    fi
    rm -f "$FLAGS_LOG.true" "$FLAGS_LOG.false"
fi

# Post-run contract assertion (skip-correct only): the new flag's contract
# is "steps 8/9/10 are NOT executed". The diff alone could pass even if the
# flag silently no-op'd and those steps still ran, so check directly.
if [ "$MODE" = "skip-correct" ]; then
    for d in 08_variants 09_correct 10_csv; do
        if [ -d "$SNAKE_OUT/$d" ]; then
            echo "  [FAIL] skip_correct produced $SNAKE_OUT/$d (should not exist)"
            exit 1
        fi
    done
    echo "  [OK]   no 08_variants/, 09_correct/, 10_csv/ directories created."
fi

# ---------------------------------------------------------------------------
# Step 3: diff step-09 corrected BAMs (samtools view | sort | cmp). Skipped in
#         skip-correct mode — step 09 doesn't run, so there are no BAMs.
# ---------------------------------------------------------------------------
TMPDIR=$(mktemp -d)
trap 'rm -rf "$TMPDIR"' EXIT

declare -i FAIL=0 OK=0
DRIFT_FILES=()

SAMPLES=(
    "barcode01/barcode01_RPI_1"
    "barcode01/barcode01_RPI_2"
    "barcode02/barcode02_RPI_1"
    "barcode02/barcode02_RPI_2"
)

if [ "$MODE" = "full" ]; then
    echo ""
    echo "[3/4] Diffing step-09 corrected BAMs ..."

    for bc_rpi in "${SAMPLES[@]}"; do
        rpi="${bc_rpi##*/}"
        bash_bam="$BASH_OUT/09_correct/$bc_rpi/${rpi}_corrected.sort.bam"
        snake_bam="$SNAKE_OUT/09_correct/$bc_rpi/${rpi}_corrected.sort.bam"

        if [ ! -f "$bash_bam" ]; then
            echo "  [MISS] 09_correct/$bc_rpi — bash BAM not found"
            DRIFT_FILES+=("$bash_bam")
            FAIL+=1
            continue
        fi
        if [ ! -f "$snake_bam" ]; then
            echo "  [MISS] 09_correct/$bc_rpi — snake BAM not found"
            DRIFT_FILES+=("$snake_bam")
            FAIL+=1
            continue
        fi

        "$SAMTOOLS" view "$bash_bam"  | sort > "$TMPDIR/bash_$rpi.sam"
        "$SAMTOOLS" view "$snake_bam" | sort > "$TMPDIR/snake_$rpi.sam"

        if cmp -s "$TMPDIR/bash_$rpi.sam" "$TMPDIR/snake_$rpi.sam"; then
            n=$(wc -l < "$TMPDIR/bash_$rpi.sam")
            echo "  [OK]   09_correct/$bc_rpi — $n reads identical"
            OK+=1
        else
            echo "  [FAIL] 09_correct/$bc_rpi — SAM body differs (first 5 diff lines):"
            { diff "$TMPDIR/bash_$rpi.sam" "$TMPDIR/snake_$rpi.sam" || true; } | head -5 | sed 's/^/         /' || true
            DRIFT_FILES+=("$snake_bam")
            FAIL+=1
        fi
    done
else
    echo ""
    echo "[3/4] Skipping step-09 BAM diff (skip-correct mode — no 09_correct/ output to diff)."
fi

# ---------------------------------------------------------------------------
# Step 04, both modes: the two paths join the same UMIs (both run with the
# default ratio; that the Snakefile hands the ratio of the config file to
# step 04 is checked with the dry run above). The table of joined UMIs is
# only written when the join is on.
# ---------------------------------------------------------------------------
echo ""
echo "[3b] Diffing the step-04 tables of joined UMIs ..."
_join_rows=0
_join_bad=0
for bc_rpi in "${SAMPLES[@]}"; do
    bash_join="$BASH_OUT/04_umi/$bc_rpi/read_binning/umi_joined.tsv"
    snake_join="$SNAKE_OUT/04_umi/$bc_rpi/read_binning/umi_joined.tsv"
    if [ ! -f "$bash_join" ] || [ ! -f "$snake_join" ] || ! cmp -s "$bash_join" "$snake_join"; then
        echo "  [FAIL] 04_umi/$bc_rpi/read_binning/umi_joined.tsv — missing on one side, or the two differ"
        DRIFT_FILES+=("$snake_join")
        _join_bad=1
    else
        _join_rows=$(( _join_rows + $(wc -l < "$snake_join") - 1 ))
    fi
done
if [ "$_join_bad" -eq 0 ]; then
    echo "  [OK]   04_umi/*/*/read_binning/umi_joined.tsv — ${#SAMPLES[@]} tables identical ($_join_rows joined UMI(s))"
    OK+=1
else
    FAIL+=1
fi

# ---------------------------------------------------------------------------
# Step 4: diff step-11 outputs (gene counts + coverage; pattern lifted from
#         tests/benchmarks/diff_step11.sh)
# ---------------------------------------------------------------------------
echo ""
echo "[4/4] Diffing step-11 gene counts + coverage ..."

# 4a: merged gene_counts_all.tsv — set-equal comparison (rows may be in any
#     order, so sort first)
bash_merged="$BASH_OUT/11_count/gene_counts_all.tsv"
snake_merged="$SNAKE_OUT/11_count/gene_counts_all.tsv"

if [ ! -f "$bash_merged" ]; then
    echo "  [MISS] 11_count/gene_counts_all.tsv — bash side missing"
    DRIFT_FILES+=("$bash_merged")
    FAIL+=1
elif [ ! -f "$snake_merged" ]; then
    echo "  [MISS] 11_count/gene_counts_all.tsv — snake side missing"
    DRIFT_FILES+=("$snake_merged")
    FAIL+=1
else
    bash_rows=$(tail -n +2 "$bash_merged"  | sort)
    snake_rows=$(tail -n +2 "$snake_merged" | sort)
    if [ "$bash_rows" = "$snake_rows" ]; then
        n=$(echo "$bash_rows" | wc -l)
        echo "  [OK]   11_count/gene_counts_all.tsv — $n rows identical (set-equal)"
        OK+=1
    else
        echo "  [FAIL] 11_count/gene_counts_all.tsv — set differs (first 5 diff lines):"
        { diff <(echo "$bash_rows") <(echo "$snake_rows") || true; } | head -5 | sed 's/^/         /' || true
        DRIFT_FILES+=("$snake_merged")
        FAIL+=1
    fi
fi

# 4b: per-sample gene_counts.tsv files
for bc_rpi in "${SAMPLES[@]}"; do
    bc="${bc_rpi%%/*}"
    rpi="${bc_rpi##*/}"
    fname="${bc}_${rpi}_gene_counts.tsv"
    bash_per="$BASH_OUT/11_count/$fname"
    snake_per="$SNAKE_OUT/11_count/$fname"

    if [ ! -f "$bash_per" ] || [ ! -f "$snake_per" ]; then
        echo "  [MISS] 11_count/$fname — one side missing (bash=$( [ -f "$bash_per" ] && echo present || echo missing), snake=$( [ -f "$snake_per" ] && echo present || echo missing))"
        DRIFT_FILES+=("$snake_per")
        FAIL+=1
        continue
    fi
    bash_pl=$(tail -n +2 "$bash_per"  | sort)
    snake_pl=$(tail -n +2 "$snake_per" | sort)
    if [ "$bash_pl" = "$snake_pl" ]; then
        echo "  [OK]   11_count/$fname identical (set-equal)"
        OK+=1
    else
        echo "  [FAIL] 11_count/$fname — differs (first 5 diff lines):"
        { diff <(echo "$bash_pl") <(echo "$snake_pl") || true; } | head -5 | sed 's/^/         /' || true
        DRIFT_FILES+=("$snake_per")
        FAIL+=1
    fi
done

# 4c: coverage depth files
declare -i COV_OK=0 COV_FAIL=0
for bash_cov in "$BASH_OUT"/11_count/coverage/*.depth.tsv; do
    [ -f "$bash_cov" ] || continue
    fname=$(basename "$bash_cov")
    snake_cov="$SNAKE_OUT/11_count/coverage/$fname"
    if [ ! -f "$snake_cov" ]; then
        echo "  [FAIL] 11_count/coverage/$fname — snake side missing"
        DRIFT_FILES+=("$snake_cov")
        COV_FAIL+=1
        continue
    fi
    if cmp -s "$bash_cov" "$snake_cov"; then
        COV_OK+=1
    else
        echo "  [FAIL] 11_count/coverage/$fname — bytes differ"
        DRIFT_FILES+=("$snake_cov")
        COV_FAIL+=1
    fi
done
if [ "$COV_FAIL" -eq 0 ] && [ "$COV_OK" -gt 0 ]; then
    echo "  [OK]   11_count/coverage/*.depth.tsv — all $COV_OK files identical"
    OK+=1
elif [ "$COV_FAIL" -gt 0 ]; then
    FAIL+=$COV_FAIL
fi

# 4d: the folders as a whole, with the header lines, the CSV files and the reports. Only test 8 of
#     run_tests.sh, whose results the bash side can be, writes normalized counts.
for dir in 10_csv 11_count; do
    [ "$dir" != 10_csv ] || [ "$MODE" = "full" ] || continue
    if differ=$(diff -rq -x gene_counts_normalized.tsv "$BASH_OUT/$dir" "$SNAKE_OUT/$dir" 2>&1); then
        echo "  [OK]   $dir/ — all $(find "$SNAKE_OUT/$dir" -type f | wc -l) files identical"
        OK+=1
    else
        echo "  [FAIL] $dir/ — not the same files:"
        sed 's/^/         /' <<<"$differ"
        DRIFT_FILES+=("$SNAKE_OUT/$dir")
        FAIL+=1
    fi
done

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
echo ""
echo "========================================"
if [ "$FAIL" -eq 0 ]; then
    echo "PARITY OK — $OK comparison group(s) identical"
    echo "========================================"
    exit 0
else
    echo "DRIFT DETECTED — $FAIL comparison group(s) differ, $OK matched"
    echo ""
    echo "Drifted files:"
    for f in "${DRIFT_FILES[@]}"; do
        echo "  - $f"
    done
    echo "========================================"
    exit 1
fi
