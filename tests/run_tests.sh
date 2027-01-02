#!/bin/bash
# run_tests.sh — Run L3Rseq pipeline tests on synthetic data
#
# Tests all steps of the pipeline, the viewer's API and the helper scripts. docs/testing.md lists the
# test blocks and says what each one covers.
#
# Usage: bash tests/run_tests.sh [--skip-preprocess] [--quick] [--no-viewer] [--test N|NAME]
#   Default:                all blocks, then starts the IGV viewer on the results
#   With --skip-preprocess: without tests 1 and 1b (steps 01-03)
#   With --quick:           without tests 1, 1b, 2b, 7 and 8; test 2 with one sample only
#   With --no-viewer:       does not start the IGV viewer after the tests
#   With --test N:          only test block N (1, 1b, 1c, 1d, 1e, 1f, 1g, 1h, 1i, 1j, 2, 2b, 3, 4, 5, 6, 7, 8, 9,
#                           10, 11, dispatcher)
#                           aliases: preprocess=1, negative=1c, smallrpi=1e, longread=1f, umiassign=1g,
#                           umijoin=1h, umiinsert=1i, secondpass=1j, pipeline=2, slam=3,
#                           splice=4, blast=5, viewer=6, plots=7, counting=8,
#                           shell=9, known=10, settings=11
#
# All blocks take about 3 minutes on four fast cores, half a minute each for tests 2 and 10. Each block
# prints its time.
#
# Requirements: all conda environments (docs/requirements.md)

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_DIR="$(dirname "$SCRIPT_DIR")"
DATA_DIR="$SCRIPT_DIR/data"
EXPECTED_DIR="$SCRIPT_DIR/expected"
OUTPUT_DIR="$SCRIPT_DIR/output"
REF="$PIPELINE_DIR/resources/references/test_gene.fasta"

PASS=0
FAIL=0
WARN=0

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

pass() { echo "  [PASS] $1"; PASS=$((PASS + 1)); }
fail() { echo "  [FAIL] $1"; FAIL=$((FAIL + 1)); }
warn() { echo "  [WARN] $1"; WARN=$((WARN + 1)); }

check_exact() {
    local label="$1" got="$2" expected="$3"
    if [ "$got" = "$expected" ]; then
        pass "$label: $got (expected $expected)"
    else
        fail "$label: got $got, expected $expected"
    fi
}

check_range() {
    local label="$1" got="$2" expected="$3" tolerance="$4"
    local lo hi
    lo=$(echo "$expected $tolerance" | awk '{printf "%.0f", $1 * (1 - $2)}')
    hi=$(echo "$expected $tolerance" | awk '{printf "%.0f", $1 * (1 + $2)}')
    # Floor: if expected > 0, never allow 0 to pass
    if [ "$expected" -gt 0 ] && [ "$lo" -lt 1 ]; then lo=1; fi
    if [ "$got" -ge "$lo" ] && [ "$got" -le "$hi" ]; then
        pass "$label: $got (expected $expected ±${tolerance})"
    else
        fail "$label: got $got, expected $expected ±${tolerance} (range $lo-$hi)"
    fi
}

count_csv_rows() { echo $(( $(wc -l < "$1") - 1 )); }
count_fasta_seqs() { local n; n=$(grep -c '^>' "$1" 2>/dev/null) || n=0; echo "$n"; }
count_sam_reads() { local n; n=$(grep -cv '^@' "$1" 2>/dev/null) || n=0; echo "$n"; }
sum_ec_tags() { grep -v '^@' "$1" 2>/dev/null | grep -oE 'EC:i:[0-9]+' | sed 's/EC:i://' | awk '{s+=$1} END{print s+0}'; }
sum_sc_tags() { grep -v '^@' "$1" 2>/dev/null | grep -oE 'SC:i:[0-9]+' | sed 's/SC:i://' | awk '{s+=$1} END{print s+0}'; }
count_csv_cols() { head -1 "$1" | awk -F',' '{print NF}'; }

# csv_columns <file> <column...>: these columns of every row, without the type of a tag (TL:i:1 -> 1)
csv_columns() {
    python3 -c '
import csv, sys
csv.field_size_limit(10**9)
for row in csv.DictReader(open(sys.argv[1])):
    print(*(row[name].split(":", 2)[-1] for name in sys.argv[2:]))' "$@"
}

# run_script <label> <command...>: another test script, whose [PASS] and [FAIL] lines count here. One
# that tests nothing, or ends with an error and does not say what is wrong, is a failure too. So is a
# bash script that stops early: its last lines say "N passed, M failed", with the numbers counted here.
run_script() {
    local label="$1" rc=0 out passed failed; shift
    out=$("$@" 2>&1) || rc=$?
    echo "$out"
    passed=$(grep -c '^ *\[PASS\]' <<<"$out") || true
    failed=$(grep -c '^ *\[FAIL\]' <<<"$out") || true
    PASS=$((PASS + passed)); FAIL=$((FAIL + failed))
    WARN=$((WARN + $(grep -c '^ *\[SKIP\]' <<<"$out" || true)))
    if [ "$failed" -eq 0 ] && { [ "$rc" -ne 0 ] || [ "$passed" -eq 0 ]; }; then
        fail "$label: exit status $rc after $passed checks"
    elif [ "$1" = bash ] && ! grep -q " $passed passed, $failed failed" <<<"$out"; then
        fail "$label: stopped before its end, after $passed checks"
    fi
}

# ---------------------------------------------------------------------------
# Parse args
# ---------------------------------------------------------------------------

SKIP_PREPROCESS=0
QUICK=0
START_VIEWER=1
RUN_TEST=""
while [ $# -gt 0 ]; do
    case "$1" in
        --skip-preprocess) SKIP_PREPROCESS=1; shift ;;
        --quick)           QUICK=1; shift ;;
        --viewer)          START_VIEWER=1; shift ;;
        --no-viewer)       START_VIEWER=0; shift ;;
        --test)
            shift
            if [ -z "${1:-}" ]; then echo "ERROR: --test requires a value" >&2; exit 1; fi
            case "$1" in
                # Name aliases
                preprocess)  RUN_TEST="1" ;;
                negative)    RUN_TEST="1c" ;;
                smallrpi)    RUN_TEST="1e" ;;
                longread)    RUN_TEST="1f" ;;
                umiassign)   RUN_TEST="1g" ;;
                umijoin)     RUN_TEST="1h" ;;
                umiinsert)   RUN_TEST="1i" ;;
                secondpass)  RUN_TEST="1j" ;;
                pipeline)    RUN_TEST="2" ;;
                slam)        RUN_TEST="3" ;;
                splice)      RUN_TEST="4" ;;
                blast)       RUN_TEST="5" ;;
                viewer)      RUN_TEST="6" ;;
                plots)       RUN_TEST="7" ;;
                counting)    RUN_TEST="8" ;;
                shell)       RUN_TEST="9" ;;
                known)       RUN_TEST="10" ;;
                settings)    RUN_TEST="11" ;;
                *)           RUN_TEST="$1" ;;
            esac
            shift ;;
        *) echo "Unknown option: $1" >&2; exit 1 ;;
    esac
done
# --quick implies --skip-preprocess
if [ "$QUICK" -eq 1 ]; then SKIP_PREPROCESS=1; fi

# The test blocks that these options leave. One that is not among them must not pass with 0 checks
BLOCKS=" 1c 1d 1e 1f 1g 1h 1i 1j 2 3 4 5 10 11 6 9 dispatcher "
[ "$SKIP_PREPROCESS" -eq 1 ] || BLOCKS=" 1 1b$BLOCKS"
[ "$QUICK" -eq 1 ] || BLOCKS="${BLOCKS}2b 7 8 "
if [ -n "$RUN_TEST" ] && [[ "$RUN_TEST" == *" "* || "$BLOCKS" != *" $RUN_TEST "* ]]; then
    echo "ERROR: there is no test '$RUN_TEST' with these options. Tests:$BLOCKS" >&2
    exit 1
fi

# should_run: returns 0 (true) if the given test block should run
should_run() {
    [[ "$BLOCKS" == *" $1 "* ]] && { [ -z "$RUN_TEST" ] || [ "$RUN_TEST" = "$1" ]; }
}

# ---------------------------------------------------------------------------
# Initialization
# ---------------------------------------------------------------------------

eval "$(conda shell.bash hook)"

if [ ! -f "$REF" ]; then
    echo "ERROR: Reference not found at $REF"
    exit 1
fi

# Pre-flight: racon must polish, and like the original racon 1.5.0. One compiled for another
# processor still prints its version and stops only here.
conda activate longread_umi 2>/dev/null
if ! bash "$SCRIPT_DIR/check_racon.sh" racon; then
    echo "  Use the current image, or build it again (docs/troubleshooting.md, \"racon SIGILL\")."
    exit 1
fi
conda deactivate 2>/dev/null

echo "========================================"
echo "L3Rseq Pipeline Tests"
echo "========================================"
echo ""

# System specs
if [ "$(uname -s)" = "Darwin" ]; then
    echo "CPU:  $(sysctl -n machdep.cpu.brand_string 2>/dev/null || echo 'unknown')"
    echo "CPUs: $(sysctl -n hw.logicalcpu 2>/dev/null || echo '?')"
    _mem_bytes=$(sysctl -n hw.memsize 2>/dev/null || echo 0)
    echo "RAM:  $(( _mem_bytes / 1073741824 ))G"
else
    echo "CPU:  $(lscpu 2>/dev/null | grep 'Model name' | sed 's/.*: *//' || echo 'unknown')"
    echo "CPUs: $(nproc 2>/dev/null || echo '?')"
    echo "RAM:  $(free -h 2>/dev/null | awk '/Mem:/{print $2}' || echo '?')"
fi
echo "Disk: $(df -h / | awk 'NR==2{print $2 " total, " $4 " avail"}')"
echo ""

SUITE_START=$SECONDS

# Default OUT so downstream tests (demo, 2b) can reference it even when --test
# skips test 2.  Test 2 overwrites this after running the pipeline.
OUT="$OUTPUT_DIR/pipeline_CT"

# Keep prerequisites for blocks that consume earlier results.
if [ "$RUN_TEST" = 1b ]; then
    [ -d "$OUTPUT_DIR/full_preprocess/03_demux" ] || { echo "Run test 1 before 1b" >&2; exit 1; }
elif [[ "$RUN_TEST" = 2b || "$RUN_TEST" = 7 || "$RUN_TEST" = 8 ]]; then
    [ -d "$OUT/07_map" ] || { echo "Run test 2 before $RUN_TEST" >&2; exit 1; }
    if [ "$RUN_TEST" = 2b ]; then rm -rf "$OUTPUT_DIR/pipeline_CTAG"; fi
else
    rm -rf "$OUTPUT_DIR"
fi
mkdir -p "$OUTPUT_DIR"

# ---------------------------------------------------------------------------
# Test 1: Steps 01-03 (optional, with --full)
# ---------------------------------------------------------------------------

if should_run 1; then
    T_START=$SECONDS
    echo "[TEST 1] Steps 01-03: concat, trim, demux"
    echo ""

    "$PIPELINE_DIR/L3Rseq" run \
        --input "$DATA_DIR/raw_fastq" \
        --outdir "$OUTPUT_DIR/full_preprocess" \
        --ref "$REF" \
        --rpi-fasta "$PIPELINE_DIR/resources/rpi_barcodes/RPI_Barcode_20nt.fasta" \
        --method longread-umi \
        --pattern CT \
        --keep-intermediates \
        --start-at 1 --stop-at 3 \
        --threads 4 > "$OUTPUT_DIR/test1.log" 2>&1

    # Check concat: 3440 reads per barcode (2 RPIs × 1720)
    for bc in barcode01 barcode02; do
        got=$(gzip -dc "$OUTPUT_DIR/full_preprocess/01_concat/${bc}.fastq.gz" | awk 'NR%4==1' | wc -l)
        check_exact "Step 01 concat $bc" "$got" "3440"
    done

    # Check trim: trim3 should have fewer reads than concat (chimeric reads removed)
    for bc in barcode01 barcode02; do
        trim3="$OUTPUT_DIR/full_preprocess/02_trim/$bc/${bc}_trim3.fastq.gz"
        if [ -f "$trim3" ]; then
            got=$(gzip -dc "$trim3" | awk 'NR%4==1' | wc -l)
            # Expect ~3330 after trimming (3440 - chimeric/no-adapter reads)
            check_range "Step 02 trim $bc" "$got" "3330" "0.10"
        else
            fail "Step 02 trim3 missing for $bc"
        fi
    done

    # Check demux: reads assigned to RPI_1 and RPI_2
    for bc in barcode01 barcode02; do
        for rpi in RPI_1 RPI_2; do
            got=$(( $(wc -l < "$OUTPUT_DIR/full_preprocess/03_demux/$bc/${bc}_${rpi}.fastq") / 4 ))
            # Expect ~1530 after trimming+demux (errors in adapters reduce yield)
            check_range "Step 03 demux $bc/$rpi" "$got" "1530" "0.10"
        done
    done
fi  # should_run 1
# ---------------------------------------------------------------------------
# Test 1b: Optional filter step (depends on test 1 output)
# ---------------------------------------------------------------------------
if should_run 1 || should_run 1b; then
    if [ "$RUN_TEST" = 1b ]; then T_START=$SECONDS; fi
    echo "[TEST 1b] Optional filter step"
    echo ""

    "$PIPELINE_DIR/L3Rseq" filter \
        --input "$OUTPUT_DIR/full_preprocess/03_demux" \
        --outdir "$OUTPUT_DIR/full_preprocess" \
        --ref "$REF" > "$OUTPUT_DIR/test1b.log" 2>&1

    # Each RPI has 20 non-mapping reads with valid adapters — filter must remove these and no others.
    for bc in barcode01 barcode02; do
        if [ -d "$OUTPUT_DIR/full_preprocess/filter/$bc" ]; then
            for rpi_label in RPI_1 RPI_2; do
                rpi_fq="$OUTPUT_DIR/full_preprocess/filter/$bc/${bc}_${rpi_label}.fastq"
                [ -f "$rpi_fq" ] || { fail "Filter output missing for $bc/$rpi_label"; continue; }
                filtered=$(( $(wc -l < "$rpi_fq") / 4 ))
                demuxed=$(( $(wc -l < "$OUTPUT_DIR/full_preprocess/03_demux/$bc/${bc}_${rpi_label}.fastq") / 4 ))
                check_exact "Filter $bc/$rpi_label: reads removed of $demuxed" "$(( demuxed - filtered ))" "20"
            done
        else
            fail "Filter output missing for $bc"
        fi
    done
    echo "  ⏱ Test 1b: $(( SECONDS - T_START ))s"
    echo ""
fi  # should_run 1b

# ---------------------------------------------------------------------------
# Test 1c: Negative tests (error handling)
# ---------------------------------------------------------------------------

if should_run 1c; then
T_START=$SECONDS
echo "[TEST 1c] Negative tests (error handling)"
echo ""

# Missing --ref should fail at step 07
if "$PIPELINE_DIR/L3Rseq" run \
    --input "$DATA_DIR/demux" \
    --outdir "$OUTPUT_DIR/neg_test" \
    --method longread-umi --pattern CT \
    --start-at 7 --stop-at 7 \
    --threads 4 > /dev/null 2>&1; then
    fail "Missing --ref should error"
else
    pass "Missing --ref errors correctly"
fi

# Non-existent --ref file should fail
if "$PIPELINE_DIR/L3Rseq" run \
    --input "$DATA_DIR/demux" \
    --outdir "$OUTPUT_DIR/neg_test" \
    --ref "/nonexistent/ref.fa" \
    --method longread-umi --pattern CT \
    --start-at 7 --stop-at 7 \
    --threads 4 > /dev/null 2>&1; then
    fail "Non-existent --ref should error"
else
    pass "Non-existent --ref errors correctly"
fi

# Non-existent --rpi-fasta should fail
if "$PIPELINE_DIR/L3Rseq" run \
    --input "$DATA_DIR/demux" \
    --outdir "$OUTPUT_DIR/neg_test" \
    --ref "$REF" \
    --rpi-fasta "/nonexistent/rpi.fasta" \
    --method longread-umi --pattern CT \
    --start-at 3 --stop-at 3 \
    --threads 4 > /dev/null 2>&1; then
    fail "Non-existent --rpi-fasta should error"
else
    pass "Non-existent --rpi-fasta errors correctly"
fi

# UMIC-seq without --probe should fail
if "$PIPELINE_DIR/L3Rseq" run \
    --input "$DATA_DIR/demux" \
    --outdir "$OUTPUT_DIR/neg_test" \
    --method umic-seq \
    --start-at 4 --stop-at 4 \
    --threads 4 > /dev/null 2>&1; then
    fail "UMIC-seq without --probe should error"
else
    pass "UMIC-seq without --probe errors correctly"
fi
echo "  ⏱ Test 1c: $(( SECONDS - T_START ))s"
echo ""
fi  # should_run 1c

# ---------------------------------------------------------------------------
# Test 1d: demux --drop-ambiguous (synthetic reads tied between two RPIs)
# ---------------------------------------------------------------------------
# RPI_1/RPI_9 and RPI_8/RPI_12 are 2 edits apart, so with -e 1 a read can sit
# 1 edit from both. Without the option cutadapt gives it to the RPI listed
# first; with it, the read moves to <barcode>_unclassified_ambiguous.fastq.

if should_run 1d; then
T_START=$SECONDS
echo "[TEST 1d] demux --drop-ambiguous"
echo ""

_amb_dir="$OUTPUT_DIR/demux_ambiguous"
rm -rf "$_amb_dir"
mkdir -p "$_amb_dir/in/barcode01"
python3 - "$PIPELINE_DIR/resources/rpi_barcodes/RPI_Barcode_20nt.fasta" \
    "$_amb_dir/in/barcode01/barcode01_trim3.fastq" <<'PY'
import random
import sys

random.seed(7)
bars, name = {}, None
for line in open(sys.argv[1]):
    line = line.strip()
    if line.startswith(">"):
        name = line[1:]
    elif line:
        bars[name] = line


def one_edit(b):
    out = {b[:i] + c + b[i + 1:] for i in range(len(b)) for c in "ACGT" if c != b[i]}
    out |= {b[:i] + b[i + 1:] for i in range(len(b))}
    out |= {b[:i] + c + b[i:] for i in range(len(b) + 1) for c in "ACGT"}
    return out


def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def rand(n):
    return "".join(random.choice("ACGT") for _ in range(n))


windows = [bars[r] for r in ("RPI_1", "RPI_9", "RPI_8", "RPI_12", "RPI_2") for _ in range(10)]
for a, b in (("RPI_1", "RPI_9"), ("RPI_8", "RPI_12")):
    windows += sorted(one_edit(bars[a]) & one_edit(bars[b])) * 5   # 2 tied windows x 5
with open(sys.argv[2], "w") as fh:
    for k, w in enumerate(windows):
        seq = rand(300) + "T" * 20 + w + rand(40)
        if k % 2:
            seq = rc(seq)  # step 03 searches both orientations (--rc)
        fh.write(f"@r{k}\n{seq}\n+\n{'I' * len(seq)}\n")
PY
gzip "$_amb_dir/in/barcode01/barcode01_trim3.fastq"

_amb_n() { local f="$1"; [ -f "$f" ] && echo $(( $(wc -l < "$f") / 4 )) || echo 0; }
"$PIPELINE_DIR/L3Rseq" demux --input "$_amb_dir/in" --outdir "$_amb_dir/default" \
    --rpi-fasta "$PIPELINE_DIR/resources/rpi_barcodes/RPI_Barcode_20nt.fasta" > "$_amb_dir/default.log" 2>&1
"$PIPELINE_DIR/L3Rseq" demux --input "$_amb_dir/in" --outdir "$_amb_dir/drop" \
    --rpi-fasta "$PIPELINE_DIR/resources/rpi_barcodes/RPI_Barcode_20nt.fasta" --drop-ambiguous > "$_amb_dir/drop.log" 2>&1
_d="$_amb_dir/default/03_demux/barcode01"
_k="$_amb_dir/drop/03_demux/barcode01"
check_exact "Demux default: tied reads go to the first-listed RPI (RPI_1)" "$(_amb_n "$_d/barcode01_RPI_1.fastq")" "20"
check_exact "Demux default: RPI_12 keeps only its own reads" "$(_amb_n "$_d/barcode01_RPI_12.fastq")" "10"
for r in RPI_1 RPI_9 RPI_8 RPI_12 RPI_2; do
    check_exact "Demux --drop-ambiguous: $r keeps its 10 reads" "$(_amb_n "$_k/barcode01_$r.fastq")" "10"
done
check_exact "Demux --drop-ambiguous: tied reads moved out" "$(_amb_n "$_k/barcode01_unclassified_ambiguous.fastq")" "20"
if awk -F'\t' '$1=="RPI_1" && $4==10 {f=1} END {exit !f}' "$_k/barcode01_ambiguous_report.tsv"; then
    pass "Demux --drop-ambiguous: report lists 10 ambiguous reads for RPI_1"
else
    fail "Demux --drop-ambiguous: report missing RPI_1 row (see $_k/barcode01_ambiguous_report.tsv)"
fi
echo "  ⏱ Test 1d: $(( SECONDS - T_START ))s"
echo ""
fi  # should_run 1d

# ---------------------------------------------------------------------------
# Test 1e: step 04 with RPI files that are empty or too small
# ---------------------------------------------------------------------------
# Step 03 writes a FASTQ for every RPI in --rpi-fasta, so RPIs that are not in
# the library reach step 04 empty or with a few misassigned reads. Step 04 must
# go on (v1.2.1 stopped the whole run at the first one), with both UMI
# methods: a file under 10 reads is no sample; a file with 10 reads or more
# and no UMI bin is an empty sample with longread-umi (its folder stays, with
# no_umi_bins.txt and an empty UMIclusterfull/; until v1.2.10 it was removed)
# and with UMIC-seq. Also the only test that runs UMIC-seq on reads.

if should_run 1e; then
T_START=$SECONDS
echo "[TEST 1e] Step 04: RPI files that are empty or too small"
echo ""

_u_dir="$OUTPUT_DIR/unused_rpi"
_u_src="$DATA_DIR/demux/barcode01/barcode01_RPI_1.fastq"
mkdir -p "$_u_dir/in/barcode01" "$_u_dir/bad/barcode01"
cp "$_u_src" "$_u_dir/in/barcode01/"
: > "$_u_dir/in/barcode01/barcode01_RPI_10.fastq"                 # no reads
head -n 12 "$_u_src" > "$_u_dir/in/barcode01/barcode01_RPI_11.fastq"   # 3 reads
head -n 48 "$_u_src" > "$_u_dir/in/barcode01/barcode01_RPI_12.fastq"   # 12 reads, no UMI group
cp "$_u_dir/in/barcode01/barcode01_RPI_12.fastq" "$_u_dir/bad/barcode01/"
_u_probe="$PIPELINE_DIR/resources/probes/RPI_probe_bottom_20nt.fasta"

for _u_m in longread-umi umic-seq; do
    _u_args=(--method "$_u_m")
    [ "$_u_m" = "umic-seq" ] && _u_args+=(--probe "$_u_probe")
    if "$PIPELINE_DIR/L3Rseq" umi --input "$_u_dir/in" --outdir "$_u_dir/$_u_m" "${_u_args[@]}" \
        > "$_u_dir/$_u_m.log" 2>&1; then
        pass "Step 04 ($_u_m) finishes when some RPI files are empty or too small"
    else
        fail "Step 04 ($_u_m) stopped on an empty or small RPI file (see $_u_dir/$_u_m.log)"
    fi
    _u_want="barcode01_RPI_1 barcode01_RPI_12 "
    check_exact "Step 04 ($_u_m): real and empty samples are present" \
        "$(ls "$_u_dir/$_u_m/04_umi/barcode01" 2>/dev/null | tr '\n' ' ')" "$_u_want"
    check_exact "Step 04 ($_u_m): the sample without UMI bins has the marker file and no bin" \
            "$([ -s "$_u_dir/$_u_m/04_umi/barcode01/barcode01_RPI_12/no_umi_bins.txt" ] && echo marker) $(find "$_u_dir/$_u_m/04_umi/barcode01/barcode01_RPI_12/UMIclusterfull" -name '*bins.fastq' 2>/dev/null | wc -l | tr -d ' ')" \
            "marker 0"
    check_exact "Step 04 ($_u_m): files under 10 reads are skipped before the UMI tool runs" \
        "$(grep -c '^  Skipping barcode01/' "$_u_dir/$_u_m.log" || true)" "2"
    check_exact "Step 04 ($_u_m): a sample without a UMI group is reported" \
        "$(grep -c 'WARNING: barcode01/barcode01_RPI_12: no UMI bins' "$_u_dir/$_u_m.log" || true)" "1"
    if "$PIPELINE_DIR/L3Rseq" umi --input "$_u_dir/bad" --outdir "$_u_dir/${_u_m}_bad" "${_u_args[@]}" \
        > "$_u_dir/${_u_m}_bad.log" 2>&1; then
        fail "Step 04 ($_u_m) should fail when no sample gives UMI bins"
    else
        pass "Step 04 ($_u_m) fails when no sample gives UMI bins"
    fi
done
check_exact "Step 04 (longread-umi): UMI bins for barcode01_RPI_1" \
    "$(find "$_u_dir/longread-umi/04_umi/barcode01/barcode01_RPI_1/UMIclusterfull" -name '*bins.fastq' | wc -l | tr -d ' ')" "185"
# The UMI is read by position: a UMI that contains something like the short
# flank is kept (until v1.2.6 such reads were dropped: 962 of these 1,720 reads
# got a UMI and there were 115 bins), and the QC table gives the reads that
# went in as total_reads, not the reads with a UMI. (1,517 until v1.2.10:
# four errors were allowed in the long flank, one of them used up by the old
# default flank; with the flank as it stands in the reads and three errors
# one read with four errors is no longer found.)
check_exact "Step 04 (longread-umi): reads in, reads with a UMI (QC table)" \
    "$(awk -F'\t' '$2 == "total_reads" || $2 == "umis_extracted" { printf "%s ", $3 }' "$_u_dir/longread-umi/04_umi/barcode01/barcode01_RPI_1/read_binning/umi_cluster_stats.tsv" 2>/dev/null)" "1720 1516 "
check_exact "Step 04 (umic-seq): UMI bins for barcode01_RPI_1" \
    "$(find "$_u_dir/umic-seq/04_umi/barcode01/barcode01_RPI_1/UMIclusterfull" -name '*bins.fastq' | wc -l | tr -d ' ')" "186"
echo "  ⏱ Test 1e: $(( SECONDS - T_START ))s"
echo ""
fi  # should_run 1e

# ---------------------------------------------------------------------------
# Test 1f: reads longer than cutadapt's input buffer (steps 02-04), and a
# failing tool in step 04
# ---------------------------------------------------------------------------
# On more than one core cutadapt reads its input in pieces of 4 MB and stops
# with "record does not fit into buffer" at a longer record (a Nanopore read
# above ~2 Mb). Until v1.2.2 that stopped step 02, and the UMI script of step
# 04 did not look at cutadapt's exit status and went on with the reads before
# the long one. Steps 02-04 now run cutadapt again with a larger buffer.
# The long read here is a real fixture read with 5 Mb put into its middle.

if should_run 1f; then
T_START=$SECONDS
echo "[TEST 1f] Reads longer than cutadapt's buffer; a failing tool in step 04"
echo ""

_lr="$OUTPUT_DIR/long_read"
rm -rf "$_lr"
mkdir -p "$_lr/concat" "$_lr/demux/barcode01" "$_lr/two/barcode01"
_lr_fix="$DATA_DIR/demux/barcode01/barcode01_RPI_1.fastq"
head -n 4 "$_lr_fix" | awk -v n=5000 '
    BEGIN { srand(11); for (i = 0; i < 1000; i++) { unit = unit substr("ACGT", int(rand() * 4) + 1, 1); qual = qual "I" } }
    NR == 1 { print "@long_read_5Mb" }
    NR == 2 { printf "%s", substr($0, 1, 200); for (i = 0; i < n; i++) printf "%s", unit; print substr($0, 201) }
    NR == 3 { print "+" }
    NR == 4 { printf "%s", substr($0, 1, 200); for (i = 0; i < n; i++) printf "%s", qual; print substr($0, 201) }
' > "$_lr/long.fastq"
check_exact "Test read is longer than cutadapt's 4 MB buffer" \
    "$(awk 'NR == 2 { print (length($0) > 5000000) }' "$_lr/long.fastq")" "1"

# Steps 02 and 03: 800 fixture reads with the long read in the middle, and
# the same 800 reads alone as the control.
mkdir -p "$_lr/concat0"
{ head -n 1600 "$_lr_fix"; sed -n '1601,3200p' "$_lr_fix"; } | gzip -1 > "$_lr/concat0/barcode01.fastq.gz"
{ head -n 1600 "$_lr_fix"; cat "$_lr/long.fastq"; sed -n '1601,3200p' "$_lr_fix"; } | gzip -1 > "$_lr/concat/barcode01.fastq.gz"
_lr_rpi="$PIPELINE_DIR/resources/rpi_barcodes/RPI_Barcode_20nt.fasta"
"$PIPELINE_DIR/L3Rseq" trim --input "$_lr/concat0" --outdir "$_lr/out0" > "$_lr/trim0.log" 2>&1
"$PIPELINE_DIR/L3Rseq" demux --input "$_lr/out0/02_trim" --outdir "$_lr/out0" --rpi-fasta "$_lr_rpi" > "$_lr/demux0.log" 2>&1
_lr_n02=$(gzip -dc "$_lr/out0/02_trim/barcode01/barcode01_trim3.fastq.gz" | awk 'NR % 4 == 1' | wc -l | tr -d ' ')
_lr_n03=$(( $(wc -l < "$_lr/out0/03_demux/barcode01/barcode01_RPI_1.fastq") / 4 ))
if "$PIPELINE_DIR/L3Rseq" trim --input "$_lr/concat" --outdir "$_lr/out" > "$_lr/trim.log" 2>&1; then
    pass "Step 02 finishes with a 5 Mb read in the input"
else
    fail "Step 02 stopped on a 5 Mb read (see $_lr/trim.log)"
fi
_lr_trim3="$_lr/out/02_trim/barcode01/barcode01_trim3.fastq.gz"
check_exact "Step 02: reads kept (those of the control + the long one)" \
    "$( { gzip -dc "$_lr_trim3" 2>/dev/null || true; } | awk 'NR % 4 == 1' | wc -l | tr -d ' ')" "$(( _lr_n02 + 1 ))"
check_exact "Step 02: says that cutadapt was run again (3 passes)" \
    "$(grep -c "too long for cutadapt's input buffer" "$_lr/trim.log" || true)" "3"
if "$PIPELINE_DIR/L3Rseq" demux --input "$_lr/out/02_trim" --outdir "$_lr/out" \
        --rpi-fasta "$_lr_rpi" > "$_lr/demux.log" 2>&1; then
    pass "Step 03 finishes with a 5 Mb read in the input"
else
    fail "Step 03 stopped on a 5 Mb read (see $_lr/demux.log)"
fi
check_exact "Step 03: reads in barcode01_RPI_1 (control + 1), the long one among them" \
    "$(( $(wc -l < "$_lr/out/03_demux/barcode01/barcode01_RPI_1.fastq" 2>/dev/null || echo 0) / 4 )) $(grep -c '^@long_read_5Mb' "$_lr/out/03_demux/barcode01/barcode01_RPI_1.fastq" 2>/dev/null || true)" "$(( _lr_n03 + 1 )) 1"

# Step 04 (longread-umi): the whole fixture sample with the long read in its
# middle gives the same bins as without it (185, see Test 1e), and the long
# read is in one of them.
{ head -n 1600 "$_lr_fix"; cat "$_lr/long.fastq"; sed -n '1601,$p' "$_lr_fix"; } > "$_lr/demux/barcode01/barcode01_RPI_1.fastq"
if "$PIPELINE_DIR/L3Rseq" umi --input "$_lr/demux" --outdir "$_lr/umi" --method longread-umi > "$_lr/umi.log" 2>&1; then
    pass "Step 04 finishes with a 5 Mb read in the input"
else
    fail "Step 04 stopped on a 5 Mb read (see $_lr/umi.log)"
fi
check_exact "Step 04: UMI bins with a 5 Mb read in the input" \
    "$(find "$_lr/umi/04_umi/barcode01/barcode01_RPI_1/UMIclusterfull" -name '*bins.fastq' 2>/dev/null | wc -l | tr -d ' ')" "185"
check_exact "Step 04: the long read is in a UMI bin" \
    "$(grep -rl '^@long_read_5Mb' "$_lr/umi/04_umi/barcode01/barcode01_RPI_1/UMIclusterfull" 2>/dev/null | wc -l | tr -d ' ')" "1"

# Step 04: a tool that fails for one sample (vsearch replaced by a script that
# is "killed" for RPI_2). Until v1.2.2 the UMI script went on and reported "no
# UMI clusters", which step 04 treats as an RPI that is not in the library: a
# warning and exit status 0. Called as Snakemake's rule umi calls it, because
# `L3Rseq` itself always sets USEARCH=vsearch.
cp "$_lr_fix" "$DATA_DIR/demux/barcode01/barcode01_RPI_2.fastq" "$_lr/two/barcode01/"
cat > "$_lr/vsearch_killed_for_rpi2" <<'SHIM'
#!/bin/bash
case "$*" in *RPI_2*) echo "simulated: killed" >&2; exit 137 ;; esac
exec vsearch "$@"
SHIM
chmod +x "$_lr/vsearch_killed_for_rpi2"
# (Not `( ... ) || _lr_rc=$?`: bash would ignore `set -e` in the subshell.)
set +e
(
    set -euo pipefail
    conda activate longread_umi
    _summary_append() { :; }; export -f _summary_append
    export USEARCH="$_lr/vsearch_killed_for_rpi2" USEARCH_SORTOUT_FLAG="--output" \
        USEARCH_MINSIZE_FLAG="" USEARCH_MINSEQLENGTH_FLAG="--minseqlength 1"
    source "$PIPELINE_DIR/scripts/04_umi.sh"
    run_step_04 "$_lr/two" "$_lr/two_out" "" 15 down 33 24 3 "15 29 1" 50 longread-umi CTGAC TGGAATTCTCGGGTGCCAAGGA
) > "$_lr/two.log" 2>&1
_lr_rc=$?
set -e
check_exact "Step 04: exit status when a tool fails for one sample" "$_lr_rc" "1"
if grep -q '^\[Step 04\] ERROR: a tool failed for 1 sample(s): barcode01/barcode01_RPI_2' "$_lr/two.log"; then
    pass "Step 04: the sample with the failed tool is named"
else
    fail "Step 04: a failed tool is not reported (see $_lr/two.log)"
fi
check_exact "Step 04: the other sample is complete, the failed one has no output" \
    "$(ls "$_lr/two_out/04_umi/barcode01" 2>/dev/null | tr '\n' ' ')" "barcode01_RPI_1 "
rm -rf "$_lr"
echo "  ⏱ Test 1f: $(( SECONDS - T_START ))s"
echo ""
fi  # should_run 1f

# ---------------------------------------------------------------------------
# Test 1g: step 04 assigns a read by its whole UMI (longread-umi)
# ---------------------------------------------------------------------------
# A read joins a UMI bin when its 15-base UMI is the bin's UMI or differs from
# it by one substitution. Until v1.2.8 the bin's UMI was mapped with BWA onto
# all UMIs written one after the other, and a hit could begin in one read's UMI
# and end in the next read's. Sixteen reads made here (in the order below;
# reads 2, 8, 13 and 15 are written as their reverse complement, as half the
# reads of a library are):
#   famA (3 reads) + one read with one substitution  -> one bin of 4
#   crossX, crossY: neighbours in the file; the end of X's UMI and the start
#     of Y's UMI together read as famA's UMI with one substitution. Neither
#     carries that UMI                                  -> not assigned (v1.2.8: X in famA)
#   famC, famD (2 reads each, UMIs two substitutions apart) and tieCD, one
#     substitution from both                            -> tieCD in umi_ties.txt (v1.2.8: in famC)
#   famE and famErc (2 reads each): the UMI of one is the reverse complement
#     of the other's; the reads are already turned the same way, so these
#     are two molecules                                 -> two bins of 2 (v1.2.8: one bin of 4)
#   shiftA: famA's UMI moved by one base (a base lost)  -> not assigned

if should_run 1g; then
T_START=$SECONDS
echo "[TEST 1g] Step 04: reads are assigned by their whole UMI"
echo ""

_ua="$OUTPUT_DIR/umi_assign"
rm -rf "$_ua"
mkdir -p "$_ua/in/barcode01"
awk '
    function revcomp(s,    i, o, c) {
        o = ""
        for (i = length(s); i >= 1; i--) { c = substr(s, i, 1); o = o (c == "A" ? "T" : c == "C" ? "G" : c == "G" ? "C" : "A") }
        return o
    }
    BEGIN { srand(7) }
    {
        body = ""; for (i = 0; i < 150; i++) body = body substr("ACGT", int(rand() * 4) + 1, 1)
        s = "GCCTTGGCACCCGAGAATTCCA" $2 "GTCAG" body      # long flank, UMI, short flank, RNA
        if ($3 == "rc") s = revcomp(s)
        q = s; gsub(/./, "I", q)
        print "@" $1 "\n" s "\n+\n" q
    }' > "$_ua/in/barcode01/barcode01_RPI_1.fastq" <<'UMI_READS'
famA_1 ACGTTGCAAGCTTAG fw
famA_2 ACGTTGCAAGCTTAG rc
famA_3 ACGTTGCAAGCTTAG fw
famA_sub ACGTTGCCAGCTTAG fw
crossX GGATCCACGATGCAA fw
crossY GCTTAGTCCAGGTAA fw
famC_1 TTGACCGGTATCAAC fw
famC_2 TTGACCGGTATCAAC rc
famD_1 TTTACCGGTAACAAC fw
famD_2 TTTACCGGTAACAAC fw
tieCD TTTACCGGTATCAAC fw
famE_1 CATGGTCAAGTCCTA fw
famE_2 CATGGTCAAGTCCTA rc
famErc_1 TAGGACTTGACCATG fw
famErc_2 TAGGACTTGACCATG rc
shiftA CGTTGCAAGCTTAGC fw
UMI_READS
if "$PIPELINE_DIR/L3Rseq" umi --input "$_ua/in" --outdir "$_ua/out" --method longread-umi > "$_ua/umi.log" 2>&1; then
    pass "Step 04 finishes on the UMI assignment reads"
else
    fail "Step 04 stopped on the UMI assignment reads (see $_ua/umi.log)"
fi
_ua_s="$_ua/out/04_umi/barcode01/barcode01_RPI_1"
# read, UMI of its bin, substitutions
check_exact "Step 04: each read is in the bin of its own UMI (identical or one substitution)" \
    "$(awk 'NR == FNR { if (/^>/) n = substr($1, 2); else umi[n] = $0; next } { print $2 ":" umi[$1] ":" $3 }' \
        "$_ua_s/umi_ref/umi_ref.fa" "$_ua_s/read_binning/umi_bin_map.txt" 2>/dev/null | sort | tr '\n' ' ')" \
    "famA_1:ACGTTGCAAGCTTAG:0 famA_2:ACGTTGCAAGCTTAG:0 famA_3:ACGTTGCAAGCTTAG:0 famA_sub:ACGTTGCAAGCTTAG:1 famC_1:TTGACCGGTATCAAC:0 famC_2:TTGACCGGTATCAAC:0 famD_1:TTTACCGGTAACAAC:0 famD_2:TTTACCGGTAACAAC:0 famE_1:CATGGTCAAGTCCTA:0 famE_2:CATGGTCAAGTCCTA:0 famErc_1:TAGGACTTGACCATG:0 famErc_2:TAGGACTTGACCATG:0 "
check_exact "Step 04: a read one substitution from two UMIs is left out and listed" \
    "$(tr '\t' ' ' < "$_ua_s/read_binning/umi_ties.txt" 2>/dev/null)" "tieCD TTTACCGGTATCAAC 2"
check_exact "Step 04: reads per bin (bin of 4, four bins of 2)" \
    "$(awk 'NR > 1 { print $2 }' "$_ua_s/read_binning/umi_binning_stats.txt" 2>/dev/null | sort -n | tr '\n' ' ')" "2 2 2 2 4 "
echo "  ⏱ Test 1g: $(( SECONDS - T_START ))s"
echo ""
fi  # should_run 1g

# ---------------------------------------------------------------------------
# Test 1h: step 04 joins a UMI to a much larger UMI one substitution away
# ---------------------------------------------------------------------------
# A UMI that is changed when it is copied or read gives a second UMI with far
# fewer reads. Read once, it is given to the original by the assignment (test
# 1g). Read twice or more, it is a UMI reference of its own and was a bin of
# its own until v1.2.9: one molecule counted twice. Now a UMI that is one
# substitution from a UMI with at least umi_join_ratio (5) times its reads
# gets no bin; its reads go to the bin of the larger UMI. 139 reads made here
# (UMI, reads; every third read is written as its reverse complement):
#   A 12, varA 2 (first base changed)                -> varA joined to A
#     sameposA 1: first base changed to a third base; one substitution from
#       A and from varA                               -> in A's bin (no join: a tie)
#     otherposA 1: one substitution from A only       -> in A's bin
#     nearVarA 1: one substitution from varA, two from A -> in A's bin, 2 substitutions (no join: in varA's bin)
#   B1 4, B2 3: one substitution apart, similar reads -> two bins (two molecules)
#   C0 50, C1 10 (one substitution from C0), C2 2 (one from C1, two from C0)
#                                                     -> both joined to C0 (a chain)
#   P1 10, P2 10 (two substitutions apart), X 2 (one substitution from both)
#                                                     -> X left out, its reads in umi_ties.txt
#     nearX 1: one substitution from X only           -> in umi_ties.txt too (no join: in X's bin)
#     Y 6 (two substitutions from X), nearXY 1: one substitution from X and
#       from Y                                        -> a tie with or without the join; Y keeps its 6 reads
#   D 10, d 2: exactly 5 times                        -> joined
#   E 9, e 2: less than 5 times                       -> two bins

if should_run 1h; then
T_START=$SECONDS
echo "[TEST 1h] Step 04: a UMI one substitution from a much larger UMI is joined to it"
echo ""

_uj="$OUTPUT_DIR/umi_join"
rm -rf "$_uj"
mkdir -p "$_uj/in/barcode01"
awk '
    function revcomp(s,    i, o, c) {
        o = ""
        for (i = length(s); i >= 1; i--) { c = substr(s, i, 1); o = o (c == "A" ? "T" : c == "C" ? "G" : c == "G" ? "C" : "A") }
        return o
    }
    BEGIN { srand(11) }
    {
        for (k = 1; k <= $3; k++) {
            body = ""; for (i = 0; i < 150; i++) body = body substr("ACGT", int(rand() * 4) + 1, 1)
            s = "GCCTTGGCACCCGAGAATTCCA" $2 "GTCAG" body      # long flank, UMI, short flank, RNA
            if (++n % 3 == 0) s = revcomp(s)
            q = s; gsub(/./, "I", q)
            print "@" $1 "_" k "\n" s "\n+\n" q
        }
    }' > "$_uj/in/barcode01/barcode01_RPI_1.fastq" <<'UMI_READS'
A ACGTTGCAAGCTTAG 12
varA GCGTTGCAAGCTTAG 2
sameposA TCGTTGCAAGCTTAG 1
otherposA ACGTTGCCAGCTTAG 1
nearVarA GCGTTGCAAGCTTAC 1
B1 TTGACCGGTATCAAC 4
B2 TTGACCGGTATCAAG 3
C0 GGATCCACGATGCAA 50
C1 GGATCCACGATGCAT 10
C2 GGATCCACGATCCAT 2
P1 CATGGTCAAGTCCTA 10
P2 CATGGTCAAGTGGTA 10
X CATGGTCAAGTCGTA 2
nearX AATGGTCAAGTCGTA 1
Y CCGGGTCAAGTCGTA 6
nearXY CCTGGTCAAGTCGTA 1
D TACCAGTTCGGATAC 10
d TACCAGTTCGGATAA 2
E AGTCCGATTACGGTC 9
e AGTCCGATTACGGTA 2
UMI_READS
# size threshold 2 so that the bins of 2 and 3 reads are kept as bins
_uj_rc=0
"$PIPELINE_DIR/L3Rseq" umi --input "$_uj/in" --outdir "$_uj/join" --method longread-umi --size-thresh 2 > "$_uj/join.log" 2>&1 || _uj_rc=$?
"$PIPELINE_DIR/L3Rseq" umi --input "$_uj/in" --outdir "$_uj/nojoin" --method longread-umi --size-thresh 2 --umi-join-ratio 0 > "$_uj/nojoin.log" 2>&1 || _uj_rc=$?
check_exact "Step 04 finishes on the UMI join reads (with and without the join)" "$_uj_rc" "0"
_uj_j="$_uj/join/04_umi/barcode01/barcode01_RPI_1"
_uj_n="$_uj/nojoin/04_umi/barcode01/barcode01_RPI_1"
# reads per bin as "UMI of the bin:reads"
_uj_bins() {
    awk 'NR == FNR { if (/^>/) n = substr($1, 2); else umi[n] = $0; next } FNR > 1 { print umi[$1] ":" $2 }' \
        "$1/umi_ref/umi_ref.fa" "$1/read_binning/umi_binning_stats.txt" 2>/dev/null | LC_ALL=C sort | tr '\n' ' '
}
check_exact "Step 04, join: reads per bin" "$(_uj_bins "$_uj_j")" \
    "ACGTTGCAAGCTTAG:17 AGTCCGATTACGGTA:2 AGTCCGATTACGGTC:9 CATGGTCAAGTCCTA:10 CATGGTCAAGTGGTA:10 CCGGGTCAAGTCGTA:6 GGATCCACGATGCAA:62 TACCAGTTCGGATAC:12 TTGACCGGTATCAAC:4 TTGACCGGTATCAAG:3 "
check_exact "Step 04, no join: reads per bin (as until v1.2.9)" "$(_uj_bins "$_uj_n")" \
    "ACGTTGCAAGCTTAG:13 AGTCCGATTACGGTA:2 AGTCCGATTACGGTC:9 CATGGTCAAGTCCTA:10 CATGGTCAAGTCGTA:3 CATGGTCAAGTGGTA:10 CCGGGTCAAGTCGTA:6 GCGTTGCAAGCTTAG:3 GGATCCACGATCCAT:2 GGATCCACGATGCAA:50 GGATCCACGATGCAT:10 TACCAGTTCGGATAA:2 TACCAGTTCGGATAC:10 TTGACCGGTATCAAC:4 TTGACCGGTATCAAG:3 "
# sequence:reads:status:bin it was joined to:substitutions:larger neighbours:candidate bins
check_exact "Step 04, join: table of the joined UMIs (a chain of two, a tie, exactly 5 times)" \
    "$(awk -F'\t' 'NR > 1 { print $2 ":" $3 ":" $4 ":" $6 ":" $8 ":" $9 ":" $10 }' "$_uj_j/read_binning/umi_joined.tsv" 2>/dev/null | LC_ALL=C sort | tr '\n' ' ')" \
    "CATGGTCAAGTCGTA:2:left_out:::2:2 GCGTTGCAAGCTTAG:2:joined:ACGTTGCAAGCTTAG:1:1:1 GGATCCACGATCCAT:2:joined:GGATCCACGATGCAA:2:1:1 GGATCCACGATGCAT:10:joined:GGATCCACGATGCAA:1:1:1 TACCAGTTCGGATAA:2:joined:TACCAGTTCGGATAC:1:1:1 "
check_exact "Step 04, join: header of the table" "$(awk 'NR == 1' "$_uj_j/read_binning/umi_joined.tsv" 2>/dev/null | tr '\t' ' ')" \
    "umi sequence reads status joined_to joined_to_sequence joined_to_reads substitutions larger_neighbours candidate_bins inserted_base_neighbours neighbours_refused length reads_at_length reads_with_length compared_with compared_reads compared_length_from compared_length_to"
# read:substitutions from the UMI of its bin, for the reads that are not in a bin of their own UMI
check_exact "Step 04, join: substitutions between a read's UMI and the UMI of its bin" \
    "$(awk '$3 > 0 { print $2 ":" $3 }' "$_uj_j/read_binning/umi_bin_map.txt" 2>/dev/null | LC_ALL=C sort | tr '\n' ' ')" \
    "C1_10:1 C1_1:1 C1_2:1 C1_3:1 C1_4:1 C1_5:1 C1_6:1 C1_7:1 C1_8:1 C1_9:1 C2_1:2 C2_2:2 d_1:1 d_2:1 nearVarA_1:2 otherposA_1:1 sameposA_1:1 varA_1:1 varA_2:1 "
# read, its UMI, number of bins it could belong to
check_exact "Step 04, join: reads of a UMI between two larger ones, and reads one substitution from it, are left out and listed" \
    "$(LC_ALL=C sort "$_uj_j/read_binning/umi_ties.txt" 2>/dev/null | tr '\t\n' ' ;')" \
    "X_1 CATGGTCAAGTCGTA 2;X_2 CATGGTCAAGTCGTA 2;nearXY_1 CCTGGTCAAGTCGTA 3;nearX_1 AATGGTCAAGTCGTA 2;"
check_exact "Step 04, no join: reads one substitution from two UMIs are ties, no table is written" \
    "$(LC_ALL=C sort "$_uj_n/read_binning/umi_ties.txt" 2>/dev/null | tr '\t\n' ' ;') $([ -e "$_uj_n/read_binning/umi_joined.tsv" ] && echo table || echo no-table)" \
    "nearXY_1 CCTGGTCAAGTCGTA 2;sameposA_1 TCGTTGCAAGCTTAG 2; no-table"
check_exact "Step 04: join lines of umi_cluster_stats.tsv (join / no join)" \
    "$(awk -F'\t' '$1 == "join" { printf "%s=%s ", $2, $3 }' "$_uj_j/read_binning/umi_cluster_stats.tsv" 2>/dev/null)/ $(grep -c '^join' "$_uj_n/read_binning/umi_cluster_stats.tsv" 2>/dev/null)" \
    "join_ratio=5 umis_joined=4 umis_left_out=1 umis_joined_inserted_base=0 join_length_tol=20 umis_kept_apart=0 / 0"
# No read is lost from the record: a read that had a bin or was listed as a
# tie without the join has a bin or is listed with it (here all 139 reads).
check_exact "Step 04: reads in bins + reads listed as ties, without the join / with it" \
    "$(wc -l < "$_uj_n/read_binning/umi_bin_map.txt" 2>/dev/null | tr -d ' ')+$(wc -l < "$_uj_n/read_binning/umi_ties.txt" 2>/dev/null | tr -d ' ') $(wc -l < "$_uj_j/read_binning/umi_bin_map.txt" 2>/dev/null | tr -d ' ')+$(wc -l < "$_uj_j/read_binning/umi_ties.txt" 2>/dev/null | tr -d ' ')" "137+2 135+4"
# the ratio from a config file, and a ratio that is not allowed
printf 'umi_join_ratio: 0\n' > "$_uj/nojoin.yaml"
"$PIPELINE_DIR/L3Rseq" --config-file "$_uj/nojoin.yaml" umi --input "$_uj/in" --outdir "$_uj/yaml" --method longread-umi --size-thresh 2 > "$_uj/yaml.log" 2>&1 || true
if [ -s "$_uj/yaml/04_umi/barcode01/barcode01_RPI_1/read_binning/umi_bin_map.txt" ] \
   && diff -r "$_uj_n/read_binning" "$_uj/yaml/04_umi/barcode01/barcode01_RPI_1/read_binning" > "$_uj/yaml.diff" 2>&1; then
    pass "Step 04: umi_join_ratio 0 in a config file gives the files of --umi-join-ratio 0"
else
    fail "Step 04: umi_join_ratio from a config file is not used (see $_uj/yaml.diff, $_uj/yaml.log)"
fi
# a key without a value must not become the default without a word
printf 'umi_join_ratio:\n' > "$_uj/empty.yaml"
_uj_empty=0
"$PIPELINE_DIR/L3Rseq" --config-file "$_uj/empty.yaml" umi --input "$_uj/in" --outdir "$_uj/empty" --method longread-umi > "$_uj/empty.log" 2>&1 || _uj_empty=$?
if [ "$_uj_empty" -ne 0 ] && grep -q 'umi_join_ratio has no value' "$_uj/empty.log" && [ ! -e "$_uj/empty/04_umi" ]; then
    pass "Step 04: umi_join_ratio without a value in a config file is refused"
else
    fail "Step 04: umi_join_ratio without a value was accepted (exit status $_uj_empty; see $_uj/empty.log)"
fi
_uj_bad=0
"$PIPELINE_DIR/L3Rseq" umi --input "$_uj/in" --outdir "$_uj/bad" --method longread-umi --umi-join-ratio 1 > "$_uj/bad.log" 2>&1 || _uj_bad=$?
if [ "$_uj_bad" -ne 0 ] && grep -q 'umi_join_ratio must be 0 (no join) or a number above 1' "$_uj/bad.log" \
   && [ ! -e "$_uj/bad/04_umi/barcode01/barcode01_RPI_1" ]; then
    pass "Step 04: a join ratio of 1 is refused before any sample is processed"
else
    fail "Step 04: a join ratio of 1 was accepted (exit status $_uj_bad; see $_uj/bad.log)"
fi
echo "  ⏱ Test 1h: $(( SECONDS - T_START ))s"
echo ""
fi  # should_run 1h

# ---------------------------------------------------------------------------
# Test 1i: step 04, a UMI with one inserted base, and the length rule of the join
# ---------------------------------------------------------------------------
# The UMI is the 15 bases behind the long flank. A read with one base too many
# in the UMI has 16 bases between the flanks; it passes the short-flank check
# when the 16th base is the first base of the short flank (G), and its window
# of 15 bases is then another UMI. Read twice or more, that UMI was a second
# bin of the molecule until v1.2.10. Now it joins the larger UMI when the
# reads show it: the short flank one base late in most reads of the smaller
# UMI, in its place in most reads of the larger one. And no UMI is joined
# (by a substitution or by an inserted base) when its reads have a clearly
# different length. Reads made here (name, bases between the flanks, reads,
# bases behind the short flank; every third read as its reverse complement):
#   M 12, Mi 2: M with a T inserted, 16 bases          -> Mi joined to M
#   N 12, Nn 2: a UMI of 15 bases that is N with an A inserted by its
#     sequence, but its reads have the short flank in place -> two bins
#   Q 6: 16 bases, no partner                          -> a bin (a molecule
#     whose adapter has one base more)
#   R 10, Ri 3: R with an A inserted, less than 5 times -> two bins
#   L 30, Lv 3: one substitution, reads 90 bases shorter -> kept apart
#   K 30, Kv 3: one substitution, same length          -> joined
#   S 20, Si 2: S with a T inserted, reads 90 bases shorter -> kept apart

if should_run 1i; then
T_START=$SECONDS
echo "[TEST 1i] Step 04: a UMI with one inserted base; the length rule of the join"
echo ""

_ui="$OUTPUT_DIR/umi_insert"
rm -rf "$_ui"
mkdir -p "$_ui/in/barcode01"
awk '
    function revcomp(s,    i, o, c) {
        o = ""
        for (i = length(s); i >= 1; i--) { c = substr(s, i, 1); o = o (c == "A" ? "T" : c == "C" ? "G" : c == "G" ? "C" : "A") }
        return o
    }
    BEGIN { srand(13) }
    {
        for (k = 1; k <= $3; k++) {
            body = ""; for (i = 0; i < $4; i++) body = body substr("ACGT", int(rand() * 4) + 1, 1)
            s = "TCCTTGGCACCCGAGAATTCCA" $2 "GTCAG" body      # long flank, UMI, short flank, RNA
            if (++n % 3 == 0) s = revcomp(s)
            q = s; gsub(/./, "I", q)
            print "@" $1 "_" k "\n" s "\n+\n" q
        }
    }' > "$_ui/in/barcode01/barcode01_RPI_1.fastq" <<'UMI_READS'
M ACGGTCATTGACCAG 12 150
Mi ACGGTTCATTGACCAG 2 150
N TTGCAACGTACCTAG 12 150
Nn TTGCAAACGTACCTA 2 150
Q CCATGGTTAACCGGTG 6 150
R GATTCCGGAATCGTG 10 150
Ri GATTCCGGAAATCGTG 3 150
L CAGTTAGCCTAGGAC 30 150
Lv CAGTTAGCCTAGGAT 3 60
K GTCCAATGGCATTCA 30 150
Kv GTCCAATGGCATTCC 3 150
S TGACCTGAATGCAAG 20 150
Si TGACCTTGAATGCAAG 2 60
UMI_READS
_ui_rc=0
"$PIPELINE_DIR/L3Rseq" umi --input "$_ui/in" --outdir "$_ui/join" --method longread-umi --size-thresh 2 > "$_ui/join.log" 2>&1 || _ui_rc=$?
printf 'umi_join_length_tol: 0\n' > "$_ui/nolength.yaml"
"$PIPELINE_DIR/L3Rseq" --config-file "$_ui/nolength.yaml" umi --input "$_ui/in" --outdir "$_ui/nolength" --method longread-umi --size-thresh 2 > "$_ui/nolength.log" 2>&1 || _ui_rc=$?
printf 'umi_flank3: TGGAATTCTCGGGTGCCAAGGC\n' > "$_ui/oldflank.yaml"
"$PIPELINE_DIR/L3Rseq" --config-file "$_ui/oldflank.yaml" umi --input "$_ui/in" --outdir "$_ui/oldflank" --method longread-umi --size-thresh 2 > "$_ui/oldflank.log" 2>&1 || _ui_rc=$?
check_exact "Step 04 finishes on the inserted-base reads (three settings)" "$_ui_rc" "0"
_ui_j="$_ui/join/04_umi/barcode01/barcode01_RPI_1"
_ui_n="$_ui/nolength/04_umi/barcode01/barcode01_RPI_1"
_ui_bins() {
    awk 'NR == FNR { if (/^>/) n = substr($1, 2); else umi[n] = $0; next } FNR > 1 { print umi[$1] ":" $2 }' \
        "$1/umi_ref/umi_ref.fa" "$1/read_binning/umi_binning_stats.txt" 2>/dev/null | LC_ALL=C sort | tr '\n' ' '
}
check_exact "Step 04, inserted base: reads per bin" "$(_ui_bins "$_ui_j")" \
    "ACGGTCATTGACCAG:14 CAGTTAGCCTAGGAC:30 CAGTTAGCCTAGGAT:3 CCATGGTTAACCGGT:6 GATTCCGGAAATCGT:3 GATTCCGGAATCGTG:10 GTCCAATGGCATTCA:33 TGACCTGAATGCAAG:20 TGACCTTGAATGCAA:2 TTGCAAACGTACCTA:2 TTGCAACGTACCTAG:12 "
# sequence:reads:status:joined to:inserted-base neighbours:neighbours refused:length:range of the larger UMI
check_exact "Step 04, inserted base: the table (joined by an inserted base, by a substitution, two kept apart by length)" \
    "$(awk -F'\t' 'NR > 1 { print $2 ":" $3 ":" $4 ":" $6 ":" $11 ":" $12 ":" $13 ":" $18 "-" $19 }' "$_ui_j/read_binning/umi_joined.tsv" 2>/dev/null | LC_ALL=C sort | tr '\n' ' ')" \
    "ACGGTTCATTGACCA:2:joined:ACGGTCATTGACCAG:1:0:150:150-150 CAGTTAGCCTAGGAT:3:kept_apart::0:1:60:150-150 GTCCAATGGCATTCC:3:joined:GTCCAATGGCATTCA:0:0:150:150-150 TGACCTTGAATGCAA:2:kept_apart::1:1:60:150-150 "
check_exact "Step 04, inserted base: join lines of umi_cluster_stats.tsv" \
    "$(awk -F'\t' '$1 == "join" { printf "%s=%s ", $2, $3 }' "$_ui_j/read_binning/umi_cluster_stats.tsv" 2>/dev/null)" \
    "join_ratio=5 umis_joined=2 umis_left_out=0 umis_joined_inserted_base=1 join_length_tol=20 umis_kept_apart=2 "
check_exact "Step 04, inserted base: reads with the short flank in place / one base late / other (umi_reads.tsv)" \
    "$(awk -F'\t' '{ c[$4]++ } END { print c["n"] + 0, c["s"] + 0, c["o"] + 0 }' "$_ui_j/umi_ref/umi_reads.tsv" 2>/dev/null)" "122 13 0"
check_exact "Step 04, umi_join_length_tol 0: reads per bin (the two UMIs with shorter reads are joined too)" "$(_ui_bins "$_ui_n")" \
    "ACGGTCATTGACCAG:14 CAGTTAGCCTAGGAC:33 CCATGGTTAACCGGT:6 GATTCCGGAAATCGT:3 GATTCCGGAATCGTG:10 GTCCAATGGCATTCA:33 TGACCTGAATGCAAG:22 TTGCAAACGTACCTA:2 TTGCAACGTACCTAG:12 "
check_exact "Step 04, umi_join_length_tol 0: join lines of umi_cluster_stats.tsv" \
    "$(awk -F'\t' '$1 == "join" { printf "%s=%s ", $2, $3 }' "$_ui_n/read_binning/umi_cluster_stats.tsv" 2>/dev/null)" \
    "join_ratio=5 umis_joined=4 umis_left_out=0 umis_joined_inserted_base=2 join_length_tol=0 umis_kept_apart=0 "
# every bin has a line in the table of read lengths; the joined bin of M has one insert length of 150 bases
check_exact "Step 04: umi_bin_lengths.tsv (bins / the line of the bin with the inserted-base reads)" \
    "$(awk 'NR > 1' "$_ui_j/read_binning/umi_bin_lengths.tsv" 2>/dev/null | wc -l | tr -d ' ') $(awk -F'\t' -v b="$(awk 'NR == FNR { if (/^>/) n = substr($1, 2); else if ($0 == "ACGGTCATTGACCAG") { sub(/;.*/, "", n); print n }; next }' "$_ui_j/umi_ref/umi_ref.fa" /dev/null)bins" '$1 == b { print $2, $3, $4, $6, $9 }' "$_ui_j/read_binning/umi_bin_lengths.tsv" 2>/dev/null)" \
    "11 14 150 14 0 main"
# the default flank of v1.2.10 and earlier is read as the flank in the reads
if grep -q 'NOTE: umi_flank3 TGGAATTCTCGGGTGCCAAGGC .* is read as TGGAATTCTCGGGTGCCAAGGA' "$_ui/oldflank.log" \
   && diff -r "$_ui_j/read_binning" "$_ui/oldflank/04_umi/barcode01/barcode01_RPI_1/read_binning" > "$_ui/oldflank.diff" 2>&1; then
    pass "Step 04: the old default umi_flank3 is read as the flank in the reads (same files, with a note)"
else
    fail "Step 04: the old default umi_flank3 gives other files or no note (see $_ui/oldflank.diff, $_ui/oldflank.log)"
fi
# Check terminal parents, both sides of the 20-base boundary, and an
# insertion candidate refused while a substitution succeeds.
mkdir -p "$_ui/boundary/barcode01"
awk -v out="$_ui/boundary/barcode01" '
    {
        for (i=0; i<$3; i++) {
            body = sprintf("%*s", $4, ""); gsub(/ /, "A", body)
            s = "TCCTTGGCACCCGAGAATTCCA" $2 "GTCAG" body
            q = s; gsub(/./,"I",q)
            print "@r" ++n "\n" s "\n+\n" q > (out "/" $1 ".fastq")
        }
    }' <<'UMI_EDGES'
chain ACGGTTCATTGACCA 2 100
chain TCGGTTCATTGACCA 10 120
chain CCGGTTCATTGACCA 50 140
near ACGGTTCATTGACCAG 2 120
near ACGGTCATTGACCAG 10 100
far ACGGTTCATTGACCAG 2 79
far ACGGTCATTGACCAG 10 100
mixed ACGGTTCATTGACCAG 2 100
mixed TCGGTTCATTGACCA 10 100
mixed ACGGTCATTGACCAG 11 160
UMI_EDGES
if "$PIPELINE_DIR/L3Rseq" umi --input "$_ui/boundary" --outdir "$_ui/edge" --method longread-umi --size-thresh 2 > "$_ui/edge.log" 2>&1; then
    _edge="$_ui/edge/04_umi/barcode01"
    check_exact "Step 04: length guard at the final parent" "$(_ui_bins "$_edge/chain")" \
        "ACGGTTCATTGACCA:2 CCGGTTCATTGACCA:60 "
    check_exact "Step 04: true inserts at +20 and -21 bases" "$(_ui_bins "$_edge/near")/ $(_ui_bins "$_edge/far")" \
        "ACGGTCATTGACCAG:12 / ACGGTCATTGACCAG:10 ACGGTTCATTGACCA:2 "
    check_exact "Step 04: a refused insertion is excluded from insertion joins" \
        "$(awk '$2 == "umis_joined" || $2 == "umis_joined_inserted_base" { printf "%s ", $3 }' "$_edge/mixed/read_binning/umi_cluster_stats.tsv")" "1 0 "
    # An RPI removed by filtering must not leak from a previous run.
    : > "$_ui/boundary/barcode01/far.fastq"
    if "$PIPELINE_DIR/L3Rseq" umi --input "$_ui/boundary" --outdir "$_ui/edge" --method longread-umi > "$_ui/stale.log" 2>&1; then
        fail "Step 04 accepted a stale skipped sample"
    elif grep -q 'has barcode01/far, which is not in this run' "$_ui/stale.log"; then
        pass "Step 04 names an earlier sample that is not in the run any more"
    else
        fail "Step 04 did not name the earlier sample (see $_ui/stale.log)"
    fi
else
    fail "Step 04 stopped on the length boundary fixture (see $_ui/edge.log)"
fi

# An explicit C is a literal override. With zero errors this input will not
# match if the wrapper rewrites the flank.
mkdir -p "$_ui/literal/barcode01"
sed 's/^TCCTTGGCACCCGAGAATTCCA/GCCTTGGCACCCGAGAATTCCA/' "$_ui/boundary/barcode01/near.fastq" > "$_ui/literal/barcode01/literal.fastq"
if "$PIPELINE_DIR/L3Rseq" umi --input "$_ui/literal" --outdir "$_ui/exact" --method longread-umi \
        --umi-flank3 TGGAATTCTCGGGTGCCAAGGC --umi-flank-errors 0 > "$_ui/exact.log" 2>&1; then
    check_exact "Step 04: a literal C-ending flank is preserved" \
        "$(cat "$_ui/exact/04_umi/barcode01/literal/umi_ref/effective_flank3.txt")" "TGGAATTCTCGGGTGCCAAGGC"
else
    fail "Step 04 rewrote an explicit C-ending flank (see $_ui/exact.log)"
fi
# Simulate a partial fallback copy that incorrectly reports success. The
# staged set must contain exactly the bins the writer marked as kept.
_stage="$_ui/staging"
mkdir -p "$_stage/read_binning/bins/0"
printf 'bin_name\treads\tstatus\numi1bins\t2\tkept\numi2bins\t2\tkept\n' > "$_stage/read_binning/umi_bin_size_dist.tsv"
for _bin in umi1bins umi2bins; do
    head -n 8 "$_ui/boundary/barcode01/near.fastq" > "$_stage/read_binning/bins/0/$_bin.fastq"
done
if (
    source "$PIPELINE_DIR/scripts/04_umi.sh"
    ln() { return 1; }
    cp() { command cp "$1" "${!#}"; }
    _step04_stage_bins "$_stage"
) && [ -d "$_stage/UMIclusterfull" ]; then
    fail "Step 04 accepted a partial fallback copy"
elif [ -s "$_stage/UMIclusterfull/0/umi1bins.fastq" ] && [ ! -e "$_stage/UMIclusterfull/0/umi2bins.fastq" ]; then
    pass "Step 04 rejects a partial fallback copy"
else
    fail "Step 04 did not exercise the partial copy check"
fi
echo "  ⏱ Test 1i: $(( SECONDS - T_START ))s"
echo ""
fi  # should_run 1i

# ---------------------------------------------------------------------------
# Test 1j: step 07, second mapping pass
# ---------------------------------------------------------------------------
# minimap2 -ax lr:hq needs three exact 19-base seeds. A short sequence with
# several mismatches (4sU conversions, editing sites) has none and was left
# unmapped. Step 07 maps the unmapped sequences a second time with shorter
# seeds (map_second_pass) and puts the records into the same SAM file, marked
# XP:i:2. Six sequences on the test gene (tests/data/step07_second_pass):
#   plain_400         400 bases, no mismatch            -> first pass
#   labelled_150      150 bases, every third T read as C -> second pass
#   labelled_150_A20  the same with a tail of 20 A       -> second pass
#   labelled_60       60 bases with conversions          -> second pass
#   short_45          45 bases, no mismatch              -> second pass
#   shuffled_150      shuffled bases                     -> unmapped

if should_run 1j; then
T_START=$SECONDS
export L3RSEQ_UNCHECKED_INPUT=1   # made-up sequences: no record of step 06
echo "[TEST 1j] Step 07: second mapping pass for the sequences left unmapped"
echo ""

_m2="$OUTPUT_DIR/second_pass"
rm -rf "$_m2"
mkdir -p "$_m2/in/barcode01/barcode01_RPI_1"
cp "$DATA_DIR/step07_second_pass/reads.fa" "$_m2/in/barcode01/barcode01_RPI_1/barcode01_RPI_1_extracted_trimmed.fa"
_m2_rc=0
"$PIPELINE_DIR/L3Rseq" map --input "$_m2/in" --outdir "$_m2/on" --ref "$REF" > "$_m2/on.log" 2>&1 || _m2_rc=$?
"$PIPELINE_DIR/L3Rseq" map --input "$_m2/in" --outdir "$_m2/off" --ref "$REF" --second-pass "" > "$_m2/off.log" 2>&1 || _m2_rc=$?
check_exact "Step 07 finishes with and without the second pass" "$_m2_rc" "0"
_m2_on="$_m2/on/07_map/barcode01/barcode01_RPI_1/barcode01_RPI_1"
_m2_off="$_m2/off/07_map/barcode01/barcode01_RPI_1/barcode01_RPI_1"
# sequences, mapped in the first pass, in the second pass, unmapped, empty
check_exact "Step 07, second pass: counts of the sample (on / off)" \
    "$(awk 'NR == 2 { print $3, $4, $5, $6, $7 }' "${_m2_on}_mapping_counts.tsv" 2>/dev/null) / $(awk 'NR == 2 { print $3, $4, $5, $6, $7 }' "${_m2_off}_mapping_counts.tsv" 2>/dev/null)" \
    "6 1 4 1 0 / 6 1 0 5 0"
# read:flag:position:CIGAR:mark of the second pass
check_exact "Step 07, second pass: the records (start 101 for all, tails and ends clipped, mark XP:i:2)" \
    "$(awk -F'\t' '!/^@/ { m = ""; for (i = 12; i <= NF; i++) if ($i == "XP:i:2") m = "XP"; print $1 ":" $2 ":" $4 ":" $6 ":" m }' "${_m2_on}_aligned.sam" 2>/dev/null | LC_ALL=C sort | tr '\n' ' ')" \
    "labelled_150:0:101:150M:XP labelled_150_A20:0:101:150M20S:XP labelled_60:0:101:58M2S:XP plain_400:0:101:400M: short_45:0:101:45M:XP shuffled_150:4:0:*: "
if [ "$(grep -c '^plain_400' "${_m2_on}_aligned.sam" 2>/dev/null)" = "1" ] \
   && [ "$(grep '^plain_400' "${_m2_on}_aligned.sam")" = "$(grep '^plain_400' "${_m2_off}_aligned.sam" 2>/dev/null)" ]; then
    pass "Step 07, second pass: the record of a sequence mapped in the first pass is the same with and without it"
else
    fail "Step 07, second pass: the record of plain_400 differs between the two runs (see $_m2)"
fi
check_exact "Step 07, second pass: rows of the table of its reads (on) / the table without it" \
    "$(awk 'NR > 1' "${_m2_on}_second_pass.tsv" 2>/dev/null | wc -l | tr -d ' ') $([ -e "${_m2_off}_second_pass.tsv" ] && echo table || echo no-table)" "4 no-table"
check_exact "Step 07, second pass: mapped reads in the sorted BAM of the viewer (on / off)" \
    "$(conda run -n NanoporeMap samtools view -c -F 4 "${_m2_on}_primary.sort.bam" 2>/dev/null) $(conda run -n NanoporeMap samtools view -c -F 4 "${_m2_off}_primary.sort.bam" 2>/dev/null)" "5 1"
# Inject a supplementary hit into the real second-pass output. The raw
# alignment must retain it, while downstream input stays one row per read.
(
    conda activate NanoporeMap
    source "$PIPELINE_DIR/scripts/07_map.sh"
    minimap2() {
        if [[ "${!#}" == *_second_pass.fa ]]; then
            command minimap2 "$@" | awk 'BEGIN {FS=OFS="\t"}
                {print}
                $1=="labelled_150" && $2==0 {$2=2048; print}'
        else
            command minimap2 "$@"
        fi
    }
    run_step_07 "$_m2/in" "$_m2/split" "$REF" lr:hq "-k11 -w5 -n2 -m20 -s40"
) > "$_m2/split.log" 2>&1
_m2_split="$_m2/split/07_map/barcode01/barcode01_RPI_1/barcode01_RPI_1"
check_exact "Step 07: split rescue in complete / mapped primary / rescue table / sorted BAM" \
    "$(grep -c '^labelled_150[[:space:]]' "${_m2_split}_aligned.sam") $(grep -c '^labelled_150[[:space:]]' "${_m2_split}_mapped_only.sam") $(grep -c '^labelled_150[[:space:]]' "${_m2_split}_second_pass.tsv") $(conda run -n NanoporeMap samtools view "${_m2_split}_primary.sort.bam" | grep -c '^labelled_150[[:space:]]')" "2 1 1 1"
# Calling the shell driver inside 'if' suppresses errexit. Use a fresh
# shell to ensure this failure is detected by the same path as a real run.
conda activate NanoporeMap
if bash -c '
    source "$1/scripts/07_map.sh"
    mv() {
        if [[ "$1" == *.sam.merged ]]; then echo "injected rename failure" >&2; return 42; fi
        command mv "$@"
    }
    run_step_07 "$2/in" "$2/bad" "$3" lr:hq "-k11 -w5 -n2 -m20 -s40"
' _ "$PIPELINE_DIR" "$_m2" "$REF" > "$_m2/rename.log" 2>&1; then
    fail "Step 07: failed rename was ignored"
else
    check_exact "Step 07: rename failure detected / rescue and count tables left" \
        "$(grep -c 'injected rename failure' "$_m2/rename.log") $(find "$_m2/bad" -name '*.tsv' | wc -l | tr -d ' ')" "1 0"
fi
rm -rf "$_m2/bad"
# So must a molecule that the mapper does not report
if bash -c '
    source "$1/scripts/07_map.sh"
    minimap2() { if [[ "${!#}" == *_second_pass.fa ]]; then command minimap2 "$@"; else command minimap2 "$@" | sed "\$d"; fi; }
    run_step_07 "$2/in" "$2/bad" "$3" lr:hq "-k11 -w5 -n2 -m20 -s40"
' _ "$PIPELINE_DIR" "$_m2" "$REF" > "$_m2/lost.log" 2>&1; then
    fail "Step 07: a lost molecule was ignored"
else
    check_exact "Step 07: a lost molecule stops the step" "$(grep -c 'ValueError: 1 missing primary SAM records' "$_m2/lost.log")" "1"
fi
rm -rf "$_m2/bad"   # has no alignments: the viewer tests load every run in tests/output
conda deactivate
for option in --eqx --sam-hit-only; do
    if "$PIPELINE_DIR/L3Rseq" map --input "$_m2/in" --outdir "$_m2/incompatible" --ref "$REF" \
        --preset "lr:hq $option" >"$_m2/$option.log" 2>&1; then
        fail "Step 07 accepted $option"
    else
        check_exact "Step 07 rejects $option" "$(grep -c 'incompatible with molecule' "$_m2/$option.log")" "1"
    fi
done
unset L3RSEQ_UNCHECKED_INPUT
echo "  ⏱ Test 1j: $(( SECONDS - T_START ))s"
echo ""
fi  # should_run 1j

# ---------------------------------------------------------------------------
# Test 2: Steps 04-10 with CT pattern
# ---------------------------------------------------------------------------

if should_run 2; then
T_START=$SECONDS
echo "[TEST 2] Steps 04-10: longread-umi, CT pattern"
echo "  ⏳ Running pipeline (this is the longest test) ..."

mkdir -p "$OUTPUT_DIR/pipeline_CT"

"$PIPELINE_DIR/L3Rseq" run \
    --input "$DATA_DIR/demux" \
    --outdir "$OUTPUT_DIR/pipeline_CT" \
    --ref "$REF" \
    --method longread-umi \
    --pattern CT \
    --keep-intermediates \
    --start-at 4 --stop-at 10 \
    --threads 4 2>&1 | tee "$OUTPUT_DIR/test2.log" | \
    awk '/\[Step [0-9]/ && !/Done\./ { printf "  %s\n", $0; fflush() }'
echo ""

OUT="$OUTPUT_DIR/pipeline_CT"

if [ "$QUICK" -eq 1 ]; then
    TEST2_BARCODES="barcode01"
    TEST2_RPIS="barcode01_RPI_1"
else
    TEST2_BARCODES="barcode01 barcode02"
fi

for bc in $TEST2_BARCODES; do
    if [ "$QUICK" -eq 1 ]; then
        rpi_list="$TEST2_RPIS"
    else
        rpi_list="${bc}_RPI_1 ${bc}_RPI_2"
    fi
    for rpi in $rpi_list; do
        echo "  --- $bc/$rpi ---"

        # Expected final reads from CSV (steps 07-10 should match this)
        expected_final=$(count_csv_rows "$EXPECTED_DIR/csv_CT/${bc}_${rpi}.csv")

        # Step 04: bin count (≥ final reads — some get dropped in extraction)
        got_bins=$(find "$OUT/04_umi/$bc/$rpi/read_binning/bins" -name '*bins.fastq' 2>/dev/null | wc -l)
        if [ "$got_bins" -ge "$expected_final" ]; then
            pass "Step 04 bins: $got_bins (>= $expected_final final reads)"
        else
            fail "Step 04 bins: $got_bins (expected >= $expected_final)"
        fi

        # Step 05: consensus count (same as bins)
        got_cons=$(count_fasta_seqs "$OUT/05_consensus/$bc/$rpi/consensus_${rpi}.fa")
        check_exact "Step 05 consensus seqs" "$got_cons" "$got_bins"

        # Step 06: extracted sequence count (≥ final reads)
        got_extracted=$(count_fasta_seqs "$OUT/06_extract/$bc/$rpi/${rpi}_extracted_trimmed.fa")
        check_exact "Step 06 extracted seqs" "$got_extracted" "$expected_final"

        # Step 07: mapped reads (exact match with final)
        got_mapped=$(count_sam_reads "$OUT/07_map/$bc/$rpi/${rpi}_mapped_only.sam")
        check_exact "Step 07 mapped reads" "$got_mapped" "$expected_final"

        # Step 09: EC total (tolerant)
        got_ec=$(sum_ec_tags "$OUT/09_correct/$bc/$rpi/${rpi}_corrected.sam")
        ec_col=$(head -1 "$EXPECTED_DIR/csv_CT/${bc}_${rpi}.csv" | tr ',' '\n' | grep -n 'editing_count' | cut -d: -f1)
        expected_ec=0
        if [ -n "$ec_col" ]; then
            expected_ec=$(tail -n +2 "$EXPECTED_DIR/csv_CT/${bc}_${rpi}.csv" | awk -F',' -v c="$ec_col" '{v=$c; gsub(/[^0-9]/,"",v); s+=v+0} END{print s+0}')
        fi
        if [ "$expected_ec" -gt 10 ]; then
            check_range "Step 09 EC total" "$got_ec" "$expected_ec" "0.10"
        else
            check_range "Step 09 EC total" "$got_ec" "$expected_ec" "2.0"
        fi

        # Step 09: NC tag present on all reads
        nc_count=$(grep -v '^@' "$OUT/09_correct/$bc/$rpi/${rpi}_corrected.sam" 2>/dev/null | grep -c 'NC:i:' || true)
        check_exact "Step 09 NC tag present" "$nc_count" "$got_mapped"

        # Step 09: no SC tag when --count-pattern not used
        sc_count=$(grep -v '^@' "$OUT/09_correct/$bc/$rpi/${rpi}_corrected.sam" 2>/dev/null | grep -c 'SC:i:' || true)
        check_exact "Step 09 no SC tag (no count-pattern)" "$sc_count" "0"

        # Step 10: CSV row count (exact match)
        got_rows=$(count_csv_rows "$OUT/10_csv/${bc}_${rpi}.csv")
        check_exact "Step 10 CSV rows" "$got_rows" "$expected_final"

        # Step 10: CSV has 20 columns (with noise_count, no secondary_editing_count)
        got_cols=$(count_csv_cols "$OUT/10_csv/${bc}_${rpi}.csv")
        check_exact "Step 10 CSV columns" "$got_cols" "20"

        # Step 10: quality report generated
        if [ -f "$OUT/10_csv/${bc}_${rpi}_quality_report.txt" ]; then
            pass "Step 10 quality report exists"
        else
            fail "Step 10 quality report missing"
        fi

        # Step 08: observed variants file — sample-aware assertion.
        # Under --pattern CT: RPI_1 samples have C→T editing (expect variants),
        # RPI_2 samples have A→G or T→C editing (expect 0 CT variants).
        _vf="$OUT/08_variants/$bc/$rpi/observed_variants.txt"
        if [ -f "$_vf" ]; then
            _vlines=$(wc -l < "$_vf")
            case "$rpi" in
                # 44CT was in this list until v1.2.10: two molecules of 14
                # reads, 11 of them with C there (the simulated molecules all
                # have C), but whose seed read had T within the stretch at its
                # end that no other read could correct.
                barcode01_RPI_1)
                    check_exact "Step 08 strand-sensitive CT list ($rpi)" \
                        "$(paste -sd, "$_vf")" "84CT,262CT,441CT,581CT,607CT,608CT,819CT" ;;
                *_RPI_1) # Has CT editing — must produce variants
                    if [ "$_vlines" -gt 0 ]; then
                        pass "Step 08 variants ($rpi): $_vlines positions"
                    else
                        fail "Step 08 variants ($rpi): empty (expected CT variants)"
                    fi ;;
                *) # Non-CT editing — 0 variants is valid
                    pass "Step 08 variants ($rpi): $_vlines positions (non-CT sample)" ;;
            esac
        else
            fail "Step 08 variants file missing"
        fi

        # Step 05: consensus sequence identity.
        # Pipeline is deterministic on a given container (racon -t1, deterministic
        # seed selection).  However, racon links the system libm, so switching
        # containers (different glibc) can change consensus.  Use --regen to
        # update expected files for a new container.
        exp_fa="$EXPECTED_DIR/consensus_CT/${bc}.${rpi}.fa"
        got_fa="$OUT/05_consensus/$bc/$rpi/consensus_${rpi}.fa"
        if [ -f "$exp_fa" ] && [ -f "$got_fa" ]; then
            exp_seqs=$(count_fasta_seqs "$exp_fa")
            got_seqs=$(count_fasta_seqs "$got_fa")
            if [ "$exp_seqs" = "$got_seqs" ]; then
                match_pct=$(python3 -c "
rc_tab = str.maketrans('ACGTacgt', 'TGCAtgca')
def parse_fa(path):
    seqs = []
    for line in open(path):
        line = line.strip()
        if line.startswith('>'):
            seqs.append('')
        else:
            seqs[-1] += line
    return seqs
def ident(a, b):
    n = min(len(a), len(b))
    return sum(x == y for x, y in zip(a[:n], b[:n])) / n if n else 0
exp_seqs = parse_fa('$exp_fa')
got_seqs = parse_fa('$got_fa')
total_pct = 0
for es in exp_seqs:
    es_rc = es.translate(rc_tab)[::-1]
    best = max(max(ident(es, gs), ident(es_rc, gs)) for gs in got_seqs)
    total_pct += best
print(f'{total_pct / len(exp_seqs) * 100:.1f}')
")
                threshold_ok=$(python3 -c "print(1 if float('$match_pct') >= 99.0 else 0)")
                if [ "$threshold_ok" = "1" ]; then
                    pass "Step 05 sequence identity: ${match_pct}%"
                else
                    fail "Step 05 sequence identity: ${match_pct}% (expected >=99%)"
                fi
            else
                fail "Step 05 sequence count mismatch (exp=$exp_seqs got=$got_seqs)"
            fi
        fi
    done
done

# pipeline_summary.tsv should exist and have rows for all steps
if [ -f "$OUT/pipeline_summary.tsv" ]; then
    pass "pipeline_summary.tsv exists"
    tsv_rows=$(tail -n +2 "$OUT/pipeline_summary.tsv" | wc -l)
    if [ "$tsv_rows" -ge 20 ]; then
        pass "pipeline_summary.tsv has $tsv_rows data rows"
    else
        fail "pipeline_summary.tsv has only $tsv_rows rows (expected >=20)"
    fi
else
    fail "pipeline_summary.tsv missing"
fi

# Step 08 once more in the same folder: a list that is missing is made again (LoFreq
# refuses to overwrite a variants.vcf that is still there), the others are kept.
_vars_before=$(find "$OUT/08_variants" -name observed_variants.txt -exec md5sum {} + | sort | md5sum)
_rerun_mark="$OUTPUT_DIR/.test2_rerun08_start"
rm "$OUT/08_variants/barcode01/barcode01_RPI_1/observed_variants.txt"
touch "$_rerun_mark"
sleep 1
if "$PIPELINE_DIR/L3Rseq" variants --input "$OUT/07_map" --outdir "$OUT" --ref "$REF" \
        --pattern CT > "$OUTPUT_DIR/test2_rerun08.log" 2>&1; then
    check_exact "Step 08 again in the same folder: the result that was missing is made" \
        "$(find "$OUT/08_variants" -name variants.vcf -newer "$_rerun_mark" -printf '%P ')" \
        "barcode01/barcode01_RPI_1/variants.vcf "
    check_exact "Step 08 again in the same folder: the lists of all samples are those of before" \
        "$(find "$OUT/08_variants" -name observed_variants.txt -exec md5sum {} + | sort | md5sum)" "$_vars_before"
else
    fail "Step 08 again in the same folder failed (see $OUTPUT_DIR/test2_rerun08.log)"
fi
rm -f "$_rerun_mark"

# --lofreq-args must reach `lofreq call` (separate output dir, so Test 2's own
# step-08 files stay untouched): a bogus option must make lofreq fail, and
# --no-baq must run cleanly.
_la_out="$OUTPUT_DIR/lofreq_args_check"
rm -rf "$_la_out"
_la_rc=0
"$PIPELINE_DIR/L3Rseq" variants --input "$OUT/07_map" --outdir "$_la_out" --ref "$REF" \
    --pattern CT --lofreq-args --definitely-not-a-lofreq-option > "$_la_out.bogus.log" 2>&1 || _la_rc=$?
if grep -q 'lofreq failed' "$_la_out.bogus.log" && [ "$_la_rc" -ne 0 ]; then
    pass "Step 08 --lofreq-args forwarded to lofreq (bogus option rejected)"
else
    fail "Step 08 --lofreq-args: bogus option was not passed to lofreq"
fi
rm -rf "$_la_out"
if "$PIPELINE_DIR/L3Rseq" variants --input "$OUT/07_map" --outdir "$_la_out" --ref "$REF" \
        --pattern CT --lofreq-args --no-baq > "$_la_out.nobaq.log" 2>&1 \
   && ! grep -q 'lofreq failed' "$_la_out.nobaq.log" \
   && [ -n "$(find "$_la_out/08_variants" -name variants.vcf -print -quit)" ]; then
    pass "Step 08 --lofreq-args --no-baq runs cleanly"
else
    fail "Step 08 --lofreq-args --no-baq failed (see $_la_out.nobaq.log)"
fi
rm -rf "$_la_out" "$_la_out.bogus.log" "$_la_out.nobaq.log"

# Regression (N1): a sample whose tool fails must make the step, and the run,
# end with an error. Until v1.2.2 `iterate_samples` called each sample as
# `callback ... || true`: the failure was dropped, bash ignored `set -e` in
# the callback (so it carried on after the failed command), the files of an
# earlier run stayed, and `L3Rseq` ended with exit status 0.
# Each case has one good sample and one that fails; inputs are Test 2's files,
# copied without their records and used as they are (L3RSEQ_UNCHECKED_INPUT).
_fs="$OUTPUT_DIR/failed_sample"
rm -rf "$_fs"
_fs_g1="barcode01/barcode01_RPI_1"
_fs_g2="barcode01/barcode01_RPI_2"
_fs_run() {   # _fs_run <label> <L3Rseq arguments...>: prints the exit status
    local _label="$1"; shift
    local _rc=0
    L3RSEQ_UNCHECKED_INPUT=1 "$PIPELINE_DIR/L3Rseq" "$@" > "$_fs/$_label.log" 2>&1 || _rc=$?
    echo "$_rc"
}
_fs_listed() {  # 0 if the log lists the sample as failed
    grep -q "^    $2\$" "$_fs/$1.log"
}

# Step 06: a consensus file that cutadapt cannot read.
mkdir -p "$_fs/in06/barcode01" "$_fs/in06/barcode09/barcode09_RPI_9"
cp -r "$OUT/05_consensus/$_fs_g1" "$_fs/in06/barcode01/"
echo "this is not fasta" > "$_fs/in06/barcode09/barcode09_RPI_9/consensus_bad.fa"
check_exact "Step 06: exit status when one sample fails" \
    "$(_fs_run 06 extract --input "$_fs/in06" --outdir "$_fs/out")" "1"
if _fs_listed 06 "barcode09/barcode09_RPI_9"; then
    pass "Step 06: the failed sample is named at the end of the step"
else
    fail "Step 06: the failed sample is not named (see $_fs/06.log)"
fi
check_exact "Step 06: the other sample is still processed" \
    "$(count_fasta_seqs "$_fs/out/06_extract/$_fs_g1/barcode01_RPI_1_extracted_trimmed.fa")" \
    "$(count_fasta_seqs "$OUT/06_extract/$_fs_g1/barcode01_RPI_1_extracted_trimmed.fa")"
check_exact "Step 06: no FASTA is left for the failed sample" \
    "$(find "$_fs/out/06_extract/barcode09" -name '*.fa' | wc -l | tr -d ' ')" "0"

# Step 07: samtools fails for one sample (a function is found before the program).
mkdir -p "$_fs/in07/barcode01"
cp -r "$OUT/06_extract/$_fs_g1" "$OUT/06_extract/$_fs_g2" "$_fs/in07/barcode01/"
samtools() { [[ "$*" != *RPI_2* ]] || return 1; command samtools "$@"; }
export -f samtools
check_exact "Step 07: exit status when one sample fails" \
    "$(_fs_run 07 map --input "$_fs/in07" --outdir "$_fs/map" --ref "$REF")" "1"
unset -f samtools
if _fs_listed 07 "$_fs_g2"; then
    pass "Step 07: the failed sample is named at the end of the step"
else
    fail "Step 07: the failed sample is not named (see $_fs/07.log)"
fi
if [ -s "$_fs/map/07_map/$_fs_g1/barcode01_RPI_1_primary.sort.bam.bai" ]; then
    pass "Step 07: the other sample is still processed"
else
    fail "Step 07: the other sample has no indexed BAM"
fi
check_exact "Step 07: no BAM is left for the failed sample" \
    "$(find "$_fs/map/07_map/$_fs_g2" -type f -name '*.bam' | wc -l | tr -d ' ')" "0"

# Then with a preset minimap2 does not know, in the same folder: every sample
# fails and the earlier BAMs must not stay.
check_exact "Step 07: exit status with an unknown --preset" \
    "$(_fs_run 07_preset map --input "$_fs/in07" --outdir "$_fs/map" --ref "$REF" --preset no-such-preset)" "1"
check_exact "Step 07: BAMs of the earlier call left after the failed one" \
    "$(find "$_fs/map/07_map" -name '*.bam' | wc -l | tr -d ' ')" "0"

# Step 08: a BAM that LoFreq cannot read.
mkdir -p "$_fs/in08/barcode01" "$_fs/in08/barcode09/barcode09_RPI_9"
cp -r "$OUT/07_map/$_fs_g1" "$_fs/in08/barcode01/"
echo "not a BAM" > "$_fs/in08/barcode09/barcode09_RPI_9/barcode09_RPI_9_primary.sort.bam"
check_exact "Step 08: exit status when one sample fails" \
    "$(_fs_run 08 variants --input "$_fs/in08" --outdir "$_fs/sites" --ref "$REF" --pattern CT)" "1"
if _fs_listed 08 "barcode09/barcode09_RPI_9"; then
    pass "Step 08: the failed sample is named at the end of the step"
else
    fail "Step 08: the failed sample is not named (see $_fs/08.log)"
fi
if grep -q '^    lofreq: ' "$_fs/08.log"; then
    pass "Step 08: LoFreq's own error message is shown"
else
    fail "Step 08: LoFreq's error message is not in the log"
fi
if cmp -s "$_fs/sites/08_variants/$_fs_g1/observed_variants.txt" "$OUT/08_variants/$_fs_g1/observed_variants.txt"; then
    pass "Step 08: the other sample is still processed"
else
    fail "Step 08: the other sample's variants differ from Test 2's"
fi
check_exact "Step 08: files left for the failed sample" \
    "$(find "$_fs/sites/08_variants/barcode09" -type f -printf '%f ')" ""

# Step 10: a corrected SAM that cannot be read (a directory).
mkdir -p "$_fs/in10/barcode01" "$_fs/in10/$_fs_g2/barcode01_RPI_2_corrected.sam"
cp -r "$OUT/09_correct/$_fs_g1" "$_fs/in10/barcode01/"
check_exact "Step 10: exit status when one sample fails" \
    "$(_fs_run 10 export --input "$_fs/in10" --outdir "$_fs/csv")" "1"
check_exact "Step 10: only the good sample has a CSV" \
    "$(cd "$_fs/csv/10_csv" && ls *.csv | tr '\n' ' ')" "barcode01_barcode01_RPI_1.csv "

# Step 10: a SAM the quality report cannot be made from (an EC tag that is not
# a number). Until v1.2.3 the report code ran with its error output discarded:
# the CSV was written, the report was not, the only trace was "python3
# required", and the step ended with exit status 0. Now the sample fails with
# the reason, and has neither file.
mkdir -p "$_fs/in10b/barcode01" "$_fs/in10b/barcode09/barcode09_RPI_9"
cp -r "$OUT/09_correct/$_fs_g1" "$_fs/in10b/barcode01/"
sed '0,/EC:i:[0-9]*/s//EC:i:many/' \
    "$OUT/09_correct/$_fs_g1/barcode01_RPI_1_corrected.sam" \
    > "$_fs/in10b/barcode09/barcode09_RPI_9/barcode09_RPI_9_corrected.sam"
check_exact "Step 10: exit status when the report cannot be made" \
    "$(_fs_run 10b export --input "$_fs/in10b" --outdir "$_fs/out10b")" "1"
if grep -q 'barcode09_RPI_9_corrected.sam: line [0-9]*: EC tag is not an integer' "$_fs/10b.log" \
   && _fs_listed 10b "barcode09/barcode09_RPI_9"; then
    pass "Step 10: the message names the file, the line and the reason"
else
    fail "Step 10: no usable message for a SAM that cannot be exported (see $_fs/10b.log)"
fi
check_exact "Step 10: files in 10_csv (good sample only)" \
    "$(cd "$_fs/out10b/10_csv" && ls | tr '\n' ' ')" \
    "barcode01_barcode01_RPI_1.csv barcode01_barcode01_RPI_1_quality_report.txt "

# `L3Rseq run`: a failure in step 06 stops the run before step 07.
mkdir -p "$_fs/run/05_consensus/barcode01" "$_fs/run/05_consensus/barcode09/barcode09_RPI_9"
cp -r "$OUT/05_consensus/$_fs_g1" "$_fs/run/05_consensus/barcode01/"
echo "this is not fasta" > "$_fs/run/05_consensus/barcode09/barcode09_RPI_9/consensus_bad.fa"
check_exact "L3Rseq run: exit status when a sample fails in step 06" \
    "$(_fs_run run run --input "$_fs/run" --outdir "$_fs/run" --ref "$REF" --start-at 6 --stop-at 10)" "1"
if [ ! -d "$_fs/run/07_map" ] && grep -q 'ERROR: L3Rseq pipeline failed' "$_fs/run.log"; then
    pass "L3Rseq run: stops after the failed step and says so"
else
    fail "L3Rseq run: went on after a failed sample (see $_fs/run.log)"
fi
rm -rf "$_fs"

# Steps 04 and 05 were made faster after v1.2.3 without changing what they
# write (no process per bin in step 04; xargs batches and a stop when a
# polishing round changes nothing in step 05). The checks below keep it so.
_sp="$OUTPUT_DIR/speedups"
rm -rf "$_sp"
mkdir -p "$_sp"
_sp_umi="$OUT/04_umi/barcode01/barcode01_RPI_1"
_sp_tab="$_sp_umi/read_binning/umi_bin_size_dist.tsv"

# Step 04: the table of bin sizes and the bin files agree, nothing is left over.
_sp_rows=$(( $(wc -l < "$_sp_tab") - 1 ))
check_exact "Step 04: one table row per bin file" "$_sp_rows" \
    "$(find "$_sp_umi/read_binning/bins" "$_sp_umi/read_binning/bins_small" -name '*bins.fastq' | wc -l | tr -d ' ')"
_sp_bad=0
while IFS=$'\t' read -r _sp_b _sp_n _sp_st; do
    [ "$_sp_b" = "bin_name" ] && continue
    case "$_sp_st" in
        kept)  _sp_f=$(find "$_sp_umi/read_binning/bins" -name "$_sp_b.fastq") ;;
        small) _sp_f=$(find "$_sp_umi/read_binning/bins_small" -name "$_sp_b.fastq") ;;
        *)     _sp_f="" ;;
    esac
    if [ ! -f "$_sp_f" ] || [ $(( $(wc -l < "$_sp_f") / 4 )) -ne "$_sp_n" ]; then
        _sp_bad=$((_sp_bad + 1))
    fi
done < "$_sp_tab"
check_exact "Step 04: bins whose file, folder or read count disagrees with the table" "$_sp_bad" "0"
check_exact "Step 04: block folders and work files left behind" \
    "$(find "$_sp_umi/read_binning" \( -name 'job*' -o -name '.bin_*' \) | wc -l | tr -d ' ')" "0"

# Step 04: the bins are written by umi_write_bins.py, the reads of a bin in
# the order of the reads file. L3RSEQ_BIN_ORDER=v1.2.10 gives the order of
# v1.2.10 and earlier, which is the same order for a sample of one input
# block (up to 300 MB of reads): both must give the same files here. (How
# the reads of larger samples were ordered until v1.2.10, block by block, is
# tested in tests/python/test_umi_write_bins.py.)
_sp_fq="$DATA_DIR/demux/barcode01/barcode01_RPI_1.fastq"
for _sp_v in order_input order_v1210; do
    (
        conda activate longread_umi
        [ "$_sp_v" = "order_v1210" ] && export L3RSEQ_BIN_ORDER=v1.2.10
        LONGREAD_UMI_PATH="$PIPELINE_DIR/longread_umi_L3Rseq" \
            bash "$PIPELINE_DIR/longread_umi_L3Rseq/scripts/umi_binning_single.sh" \
            -d "$_sp_fq" -o "$_sp/$_sp_v" -f CTGAC -r TGGAATTCTCGGGTGCCAAGGA -l 15 -n 3 -t 2
    ) > "$_sp/$_sp_v.log" 2>&1 || true
done
if [ -s "$_sp/order_input/read_binning/umi_bin_size_dist.tsv" ] \
   && diff -r "$_sp/order_input/read_binning" "$_sp/order_v1210/read_binning" > "$_sp/order.diff" 2>&1; then
    pass "Step 04: same bins with the reads in input order and in the order of v1.2.10 ($(find "$_sp/order_input/read_binning" -name '*bins.fastq' | wc -l | tr -d ' ') bin files)"
else
    fail "Step 04: bins differ between input order and the order of v1.2.10 (see $_sp/order.diff)"
fi
if diff -r "$_sp_umi/read_binning/bins" "$_sp/order_input/read_binning/bins" > "$_sp/order_run.diff" 2>&1; then
    pass "Step 04: the script alone writes the bins of L3Rseq run"
else
    fail "Step 04: the bins of the script alone differ from those of L3Rseq run (see $_sp/order_run.diff)"
fi
check_exact "Step 04: the link to the reads names the real file" \
    "$(readlink "$_sp/order_input/trim/reads_tf.fq")" "$(readlink -f "$_sp_fq")"

# Step 05: stopping when a round changes nothing gives the consensus of all
# rounds. Both runs log the rounds they ran for each bin.
mkdir -p "$_sp/in05/barcode01/barcode01_RPI_1"
cp -r "$_sp_umi/UMIclusterfull" "$_sp/in05/barcode01/barcode01_RPI_1/"
_sp_bins=$(find "$_sp/in05" -name '*bins.fastq' | wc -l | tr -d ' ')
export L3RSEQ_UNCHECKED_INPUT=1   # copied without the records of step 04
L3RSEQ_RACON_ROUNDS_LOG="$_sp/early.rounds" \
    "$PIPELINE_DIR/L3Rseq" consensus --input "$_sp/in05" --outdir "$_sp/early" --threads 4 > "$_sp/early.log" 2>&1 || true
L3RSEQ_RACON_ALL_ROUNDS=1 L3RSEQ_RACON_ROUNDS_LOG="$_sp/all.rounds" \
    "$PIPELINE_DIR/L3Rseq" consensus --input "$_sp/in05" --outdir "$_sp/all" --threads 4 > "$_sp/all.log" 2>&1 || true
_sp_ce="$_sp/early/05_consensus/barcode01/barcode01_RPI_1/consensus_barcode01_RPI_1.fa"
_sp_ca="$_sp/all/05_consensus/barcode01/barcode01_RPI_1/consensus_barcode01_RPI_1.fa"
_sp_ct="$OUT/05_consensus/barcode01/barcode01_RPI_1/consensus_barcode01_RPI_1.fa"
_sp_sorted() { paste - - < "$1" | sort; }
if [ -s "$_sp_ce" ] && [ -s "$_sp_ca" ] && diff <(_sp_sorted "$_sp_ce") <(_sp_sorted "$_sp_ca") > /dev/null; then
    pass "Step 05: stopping early gives the consensus of all rounds ($(grep -c '^>' "$_sp_ce") sequences)"
else
    fail "Step 05: the consensus differs between stopping early and all rounds (see $_sp)"
fi
if [ -s "$_sp_ce" ] && diff <(_sp_sorted "$_sp_ce") <(_sp_sorted "$_sp_ct") > /dev/null; then
    pass "Step 05: the consensus subcommand and L3Rseq run give the same sequences"
else
    fail "Step 05: the consensus subcommand and L3Rseq run differ (see $_sp)"
fi
# The sequences are written in the order of the bin numbers, so runs on the
# same bins give the same file (until v1.2.3: the order of the directory
# listing, which differed between runs for more than 10,000 bins).
_sp_nums=$(sed -n 's/^>umi\([0-9][0-9]*\)bins;.*/\1/p' "$_sp_ce" 2>/dev/null)
if [ -n "$_sp_nums" ] && [ "$(echo "$_sp_nums" | wc -l | tr -d ' ')" = "$(grep -c '^>' "$_sp_ce")" ] \
   && echo "$_sp_nums" | sort -n -c 2>/dev/null; then
    pass "Step 05: the consensus file is in the order of the bin numbers"
else
    fail "Step 05: the consensus file is not in the order of the bin numbers ($_sp_ce)"
fi
if cmp -s "$_sp_ce" "$_sp_ca" && cmp -s "$_sp_ce" "$_sp_ct"; then
    pass "Step 05: three runs on the same bins give the same consensus file, byte for byte"
else
    fail "Step 05: runs on the same bins give consensus files that differ as files (see $_sp)"
fi
check_exact "Step 05: with L3RSEQ_RACON_ALL_ROUNDS=1 every bin runs all 4 rounds" \
    "$(awk '{print $2}' "$_sp/all.rounds" 2>/dev/null | sort | uniq -c | tr -s ' ' | tr '\n' ';')" " $_sp_bins 4;"
_sp_fewer=$(awk '$2 < 4' "$_sp/early.rounds" 2>/dev/null | wc -l | tr -d ' ')
if [ "$(wc -l < "$_sp/early.rounds" 2>/dev/null | tr -d ' ')" = "$_sp_bins" ] && [ "$_sp_fewer" -gt 0 ] \
   && [ "$(awk '$2 > 4 || $2 < 1' "$_sp/early.rounds" | wc -l | tr -d ' ')" = "0" ]; then
    pass "Step 05: $_sp_fewer of $_sp_bins bins stopped before round 4"
else
    fail "Step 05: no bin stopped early, or a round count is out of range (see $_sp/early.rounds)"
fi

# Step 05 with a stand-in for racon whose output is not one header line and
# one sequence line: every header line must still be renamed (as sed did for
# all outputs until v1.2.3), and a racon that finds no overlap (exit status 1,
# "empty overlap set") gives no sequence without stopping the others; the
# bins are then listed in bins_no_consensus.tsv. (A tool that fails in any
# other way ends the sample: tests/test_step05_failures.sh.)
mkdir -p "$_sp/shim" "$_sp/shim_none" "$_sp/shim_bins/0"
# (awk, not head: head closes the pipe early and `sort` would end with SIGPIPE)
find "$_sp/in05" -name '*bins.fastq' | sort | awk 'NR <= 3' | while read -r _sp_f; do cp "$_sp_f" "$_sp/shim_bins/0/"; done
cat > "$_sp/shim/racon" <<'SHIM'
#!/bin/bash
printf '>first tag\nACGT\nACGT\n>second\nTTTT\n'
SHIM
printf '#!/bin/bash\necho "[racon::Polisher::initialize] error: empty overlap set!" >&2\nexit 1\n' > "$_sp/shim_none/racon"
chmod +x "$_sp/shim/racon" "$_sp/shim_none/racon"
for _sp_v in shim shim_none; do
    (
        conda activate longread_umi
        PATH="$_sp/$_sp_v:$PATH" LONGREAD_UMI_PATH="$PIPELINE_DIR/longread_umi_L3Rseq" \
            L3RSEQ_RACON_ROUNDS_LOG="$_sp/$_sp_v.rounds" \
            bash "$PIPELINE_DIR/longread_umi_L3Rseq/scripts/consensus_racon.sh" \
            -d "$_sp/shim_bins" -o "$_sp/${_sp_v}_out" -t 2 -r 4 -p lr:hq
    ) > "$_sp/$_sp_v.log" 2>&1 || true
done
_sp_c="$_sp/shim_out/consensus_shim_out.fa"
check_exact "Step 05: two-record racon output: header lines renamed / other lines / old names left" \
    "$(grep -c '^>umi[0-9]*bins;ubs=[0-9][0-9]*$' "$_sp_c" 2>/dev/null) $(grep -vc '^>' "$_sp_c" 2>/dev/null) $(grep -c 'first\|second' "$_sp_c" 2>/dev/null)" \
    "6 9 0"
check_exact "Step 05: an output that repeats stops after the round that repeats it" \
    "$(awk '{print $2}' "$_sp/shim.rounds" 2>/dev/null | sort -u | tr '\n' ' ')" "2 "
check_exact "Step 05: a racon that finds no overlap: sequences / files in the result folder / bins listed as without consensus" \
    "$(grep -c '^>' "$_sp/shim_none_out/consensus_shim_none_out.fa" 2>/dev/null) $(find "$_sp/shim_none_out" -maxdepth 1 -type f | wc -l | tr -d ' ') $(awk 'NR > 1' "$_sp/shim_none_out/bins_no_consensus.tsv" 2>/dev/null | wc -l | tr -d ' ')" \
    "0 2 3"

# Step 05: the window plan (consensus_window: auto). Twelve made-up bins
# (tests/generators/generate_window_bins.py lists them): molecules of 800 to
# 1,329 bases in exact copies, plus one read with one more base at base 500,
# or reads with one more base at every 20th base, or reads that begin a base
# early; two of the molecules lose their last bases with windows of 500, or
# without extended overlaps. The consensus of every bin must be the molecule, with
# racon's default trimming and with --no-trimming. With windows of 500 as
# until v1.2.10, nine of the twelve are wrong.
mkdir -p "$_sp/window"
python3 "$SCRIPT_DIR/generators/generate_window_bins.py" "$_sp/window" > "$_sp/window/generate.log" 2>&1 || true
for _sp_v in auto auto_notrim w500_notrim; do
    case $_sp_v in
        auto)        _sp_w=auto; _sp_a="" ;;
        auto_notrim) _sp_w=auto; _sp_a="--no-trimming" ;;
        *)           _sp_w=500;  _sp_a="--no-trimming" ;;
    esac
    (
        conda activate longread_umi
        LONGREAD_UMI_PATH="$PIPELINE_DIR/longread_umi_L3Rseq" \
            bash "$PIPELINE_DIR/longread_umi_L3Rseq/scripts/consensus_racon.sh" \
            -d "$_sp/window/bins" -o "$_sp/window/out_$_sp_v" -t 2 -r 4 -p "lr:hq -f 50" -w "$_sp_w" ${_sp_a:+-a "$_sp_a"}
    ) > "$_sp/window/$_sp_v.log" 2>&1 || true
done
# number of bins whose consensus is not the molecule (12 when there is no file)
_sp_wrong() {
    awk 'NR == FNR { if (/^>/) { k = substr($1, 2); sub(/;.*/, "", k) } else want[k] = $0; next }
         /^>/ { k = substr($1, 2); sub(/;.*/, "", k); next }
         { got[k] = $0 }
         END { n = 0; for (k in want) if (got[k] != want[k]) n++; print n }' "$_sp/window/expected.fa" "$1" 2>/dev/null || echo 12
}
check_exact "Step 05, window plan: bins whose consensus is not the molecule (auto / auto with --no-trimming)" \
    "$(_sp_wrong "$_sp/window/out_auto/consensus_out_auto.fa") $(_sp_wrong "$_sp/window/out_auto_notrim/consensus_out_auto_notrim.fa")" "0 0"
check_exact "Step 05, window plan: the same bins with windows of 500 (extra bases at the borders, ends eaten)" \
    "$(_sp_wrong "$_sp/window/out_w500_notrim/consensus_out_w500_notrim.fa")" "9"

# Step 05: the minimap2 settings. The default is "lr:hq -f 50": the preset,
# then an option that leaves out seeds occurring more than 50 times in the
# seed sequence. That concerns a single-base run of about 69 bases or more
# (a long poly(A) tail); without the option minimap2 pairs every position of
# such a run with every other, and a bin of hundreds of reads with a tail of
# several hundred A's takes minutes to hours. Until v1.2.9 the default was
# "lr:hq". Checked here: the default reaches step 05; bins without such a run
# give the same consensus with both settings; the words of the setting reach
# minimap2 one by one; and a made-up bin of 30 reads with a tail of 150 A's
# gives the same consensus with both settings, with the whole tail.
check_exact "Step 05: the default minimap2 settings reach the step" \
    "$(grep -c '^  minimap2 settings: -x lr:hq -f 50$' "$_sp/early.log" 2>/dev/null)" "1"
"$PIPELINE_DIR/L3Rseq" consensus --input "$_sp/in05" --outdir "$_sp/preset_only" --threads 4 --preset lr:hq \
    > "$_sp/preset_only.log" 2>&1 || true
unset L3RSEQ_UNCHECKED_INPUT
_sp_cp="$_sp/preset_only/05_consensus/barcode01/barcode01_RPI_1/consensus_barcode01_RPI_1.fa"
if [ -s "$_sp_cp" ] && cmp -s "$_sp_ce" "$_sp_cp" && grep -q '^  minimap2 settings: -x lr:hq$' "$_sp/preset_only.log"; then
    pass "Step 05: \"lr:hq -f 50\" and \"lr:hq\" give the same consensus file for bins without a long single-base run"
else
    fail "Step 05: the consensus differs between \"lr:hq -f 50\" and \"lr:hq\" on the test bins (see $_sp)"
fi
mkdir -p "$_sp/shim_mm" "$_sp/polya_bins/0"
python3 "$SCRIPT_DIR/generators/generate_polya_bin.py" "$_sp/polya_bins/0/umi1bins.fastq" 30 150 300
cat > "$_sp/shim_mm/minimap2" <<'SHIM'
#!/bin/bash
# Stand-in: note the arguments (one pair of brackets each), then run minimap2.
printf '[%s]' "$@" >> "$MM_ARGS_LOG"; echo >> "$MM_ARGS_LOG"
exec "$MM_REAL" "$@"
SHIM
chmod +x "$_sp/shim_mm/minimap2"
for _sp_v in f50 preset; do
    _sp_p="lr:hq -f 50"; [ "$_sp_v" = "preset" ] && _sp_p="lr:hq"
    (
        conda activate longread_umi
        MM_REAL="$(command -v minimap2)" MM_ARGS_LOG="$_sp/polya_$_sp_v.args" \
            L3RSEQ_RACON_ROUNDS_LOG="$_sp/polya_$_sp_v.rounds" \
            PATH="$_sp/shim_mm:$PATH" LONGREAD_UMI_PATH="$PIPELINE_DIR/longread_umi_L3Rseq" \
            bash "$PIPELINE_DIR/longread_umi_L3Rseq/scripts/consensus_racon.sh" \
            -d "$_sp/polya_bins" -o "$_sp/polya_$_sp_v" -t 1 -r 4 -p "$_sp_p" -a "--no-trimming"
    ) > "$_sp/polya_$_sp_v.log" 2>&1 || true
done
# every call of the stand-in must have got the setting as four words, and
# there must have been calls (one per polishing round that ran)
_sp_calls=$(wc -l < "$_sp/polya_f50.args" 2>/dev/null | tr -d ' ')
_sp_good=$(grep -c '^\[-t\]\[1\]\[-x\]\[lr:hq\]\[-f\]\[50\]\[[^]]*_\(sr\|tmp\)\.fa\]\[[^]]*umi1bins\.fastq\]$' "$_sp/polya_f50.args" 2>/dev/null || true)
if [ "${_sp_calls:-0}" -ge 1 ] && [ "${_sp_calls:-0}" -le 4 ] && [ "$_sp_good" = "$_sp_calls" ] \
   && [ "$(grep -c '^\[-t\]\[1\]\[-x\]\[lr:hq\]\[[^]]*_\(sr\|tmp\)\.fa\]' "$_sp/polya_preset.args" 2>/dev/null || true)" -ge 1 ]; then
    pass "Step 05: minimap2 got -x lr:hq -f 50 as four words in all $_sp_calls call(s), and -x lr:hq alone when that is the setting"
else
    fail "Step 05: minimap2 calls ${_sp_calls:-0}, with -x lr:hq -f 50 as four words ${_sp_good:-0} (see $_sp/polya_f50.args, $_sp/polya_preset.args)"
fi
_sp_pf="$_sp/polya_f50/consensus_polya_f50.fa"
_sp_pp="$_sp/polya_preset/consensus_polya_preset.fa"
# longest run of A's in the one consensus sequence
_sp_run=$(awk '!/^>/ { n = 0; s = $0; while (match(s, /A+/)) { if (RLENGTH > n) n = RLENGTH; s = substr(s, RSTART + RLENGTH) } print n }' "$_sp_pf" 2>/dev/null | awk 'NR == 1')
if [ "$(grep -c '^>' "$_sp_pf" 2>/dev/null)" = "1" ] && [ "${_sp_run:-0}" -ge 147 ] && [ "${_sp_run:-0}" -le 153 ]; then
    pass "Step 05: a bin with a tail of 150 A's gives one consensus with the whole tail (-f 50: $_sp_run A's)"
else
    fail "Step 05: a bin with a tail of 150 A's: no consensus, or the tail is not 147-153 A's (got ${_sp_run:-none}; see $_sp/polya_f50.log)"
fi
if [ -s "$_sp_pp" ] && diff <(grep -v '^>' "$_sp_pf") <(grep -v '^>' "$_sp_pp") > /dev/null; then
    pass "Step 05: the bin with a tail of 150 A's gives the same sequence with \"lr:hq -f 50\" and \"lr:hq\""
else
    fail "Step 05: the bin with a tail of 150 A's gives another sequence with \"lr:hq\" than with \"lr:hq -f 50\" (see $_sp)"
fi
# Leaving out the seeds of the tail must not cost a molecule. The fixture bin
# (tests/data/step05: four reads with 6% errors, 27 bases between primer and
# tail) gives no consensus with "lr:hq -f 50": too few error-free seeds
# outside the tail. Such a bin is polished again with the preset alone, as
# until v1.2.9, and the script says how many bins that were. The clean bin
# above must not take that way.
mkdir -p "$_sp/noisy_bins/0"
cp "$DATA_DIR/step05/noisy_polya_bin.fastq" "$_sp/noisy_bins/0/umi1bins.fastq"
for _sp_v in f50 preset; do
    _sp_p="lr:hq -f 50"; [ "$_sp_v" = "preset" ] && _sp_p="lr:hq"
    (
        conda activate longread_umi
        LONGREAD_UMI_PATH="$PIPELINE_DIR/longread_umi_L3Rseq" L3RSEQ_RACON_ROUNDS_LOG="$_sp/noisy_$_sp_v.rounds" \
            bash "$PIPELINE_DIR/longread_umi_L3Rseq/scripts/consensus_racon.sh" \
            -d "$_sp/noisy_bins" -o "$_sp/noisy_$_sp_v" -t 1 -r 4 -p "$_sp_p"
    ) > "$_sp/noisy_$_sp_v.log" 2>&1 || true
done
_sp_nf="$_sp/noisy_f50/consensus_noisy_f50.fa"
_sp_np="$_sp/noisy_preset/consensus_noisy_preset.fa"
if [ "$(grep -c '^>' "$_sp_nf" 2>/dev/null)" = "1" ] && [ "$(grep -c '^>' "$_sp_np" 2>/dev/null)" = "1" ] \
   && diff <(grep -v '^>' "$_sp_nf") <(grep -v '^>' "$_sp_np") > /dev/null; then
    pass "Step 05: a bin without a consensus under \"lr:hq -f 50\" gets the consensus of \"lr:hq\" alone"
else
    fail "Step 05: the noisy bin has no consensus with \"lr:hq -f 50\", or not the one of \"lr:hq\" alone (see $_sp/noisy_f50.log)"
fi
check_exact "Step 05: bins polished again with the preset alone: noisy bin / message / clean bin with a tail / the 185 test bins" \
    "$(awk '$3 == "preset_alone"' "$_sp/noisy_f50.rounds" 2>/dev/null | wc -l | tr -d ' ') $(grep -c '^\[consensus_racon\] 1 of 1 UMI bin(s) gave no consensus with minimap2 -x lr:hq -f 50 and got theirs with -x lr:hq alone\.$' "$_sp/noisy_f50.log" 2>/dev/null) $(grep -c 'preset_alone' "$_sp/polya_f50.rounds" 2>/dev/null) $(grep -c 'preset_alone' "$_sp/early.rounds" 2>/dev/null)" \
    "1 1 0 0"
rm -rf "$_sp"

# flag-bins on the finished run (dispatcher -> src/l3rseq/flag_bins.py). The
# fixture is too small for a copy test (reported as such) and has no bin that
# shares a UMI with a much larger bin of another sample; the rules themselves
# are tested in tests/python/test_bin_flags.py.
_fb="$OUTPUT_DIR/pipeline_CT_flags"
rm -rf "$_fb"
set +e
"$PIPELINE_DIR/L3Rseq" flag-bins --input "$OUT" --outdir "$_fb" > "$OUTPUT_DIR/test2_flag_bins.log" 2>&1
_fb_rc=$?
set -e
check_exact "flag-bins: exit status / tables written" \
    "$_fb_rc $(find "$_fb/12_flags" -maxdepth 1 -name '*.tsv' 2>/dev/null | wc -l | tr -d ' ')" "0 4"
check_exact "flag-bins: samples / samples whose bins all have a UMI sequence" \
    "$(awk -F'\t' 'NR>1{n++; if ($3>0 && $3==$4) u++} END{print n+0, u+0}' "$_fb/12_flags/bin_flags_summary.tsv" 2>/dev/null)" "4 4"
check_exact "flag-bins: marks in the fixture / run folder left as it was" \
    "$(( $(wc -l < "$_fb/12_flags/bin_flags.tsv" 2>/dev/null || echo 0) - 1 )) $([ -e "$OUT/12_flags" ] && echo changed || echo untouched)" \
    "0 untouched"

# The optional third mark, low_reads (--low-reads): a bin with fewer than 1/8
# of the reads that are typical for a molecule of its length in its sample.
# The bins of the fixture have about 7 reads and at least 3, so at 1/8 no bin
# can be marked; at 1/2 the bins of 3 reads are marked where 7 or more reads
# are typical. With the option the two tables of marks get further columns
# at the end; without it they have the columns they always had. The rule
# itself is tested in tests/python/test_bin_flags.py.
_fbl="$OUTPUT_DIR/pipeline_CT_flags_low"
rm -rf "$_fbl"
_fbl_rc=0
"$PIPELINE_DIR/L3Rseq" flag-bins --input "$OUT" --outdir "$_fbl/eighth" --low-reads > "$OUTPUT_DIR/test2_flag_bins_low.log" 2>&1 || _fbl_rc=$?
"$PIPELINE_DIR/L3Rseq" flag-bins --input "$OUT" --outdir "$_fbl/half" --low-reads --low-reads-ratio 2 >> "$OUTPUT_DIR/test2_flag_bins_low.log" 2>&1 || _fbl_rc=$?
_fbl_last() { awk -F'\t' 'NR == 1 { print $NF }' "$1" 2>/dev/null; }
check_exact "flag-bins --low-reads: exit status / last column of the two tables without and with the option" \
    "$_fbl_rc $(_fbl_last "$_fb/12_flags/bin_flags.tsv") $(_fbl_last "$_fb/12_flags/bin_flags_summary.tsv") $(_fbl_last "$_fbl/eighth/12_flags/bin_flags.tsv") $(_fbl_last "$_fbl/eighth/12_flags/bin_flags_summary.tsv")" \
    "0 expected_by_chance copy_test typical_reads low_reads_test"
# columns of the summary: 7 bins_marked (copy or carry-over, as without the
# option), 9 low_reads, 11 bins_with_any_mark, 13 low_reads_test
check_exact "flag-bins --low-reads: marked bins per sample at 1/8 / at 1/2 / samples tested" \
    "$(awk -F'\t' 'NR > 1 { printf "%s ", $9 }' "$_fbl/eighth/12_flags/bin_flags_summary.tsv" 2>/dev/null)/ $(awk -F'\t' 'NR > 1 { printf "%s ", $9 }' "$_fbl/half/12_flags/bin_flags_summary.tsv" 2>/dev/null)/ $(awk -F'\t' 'NR > 1 && $13 == "done"' "$_fbl/half/12_flags/bin_flags_summary.tsv" 2>/dev/null | wc -l | tr -d ' ')" \
    "0 0 0 0 / 3 5 6 4 / 4"
if [ -s "$_fbl/half/12_flags/bin_flags_summary.tsv" ] \
   && cmp -s <(cut -f1-8 "$_fbl/half/12_flags/bin_flags_summary.tsv") "$_fb/12_flags/bin_flags_summary.tsv" \
   && [ "$(awk -F'\t' 'NR > 1 { printf "%s ", $11 }' "$_fbl/half/12_flags/bin_flags_summary.tsv")" = "3 5 6 4 " ]; then
    pass "flag-bins --low-reads: the first eight summary columns are those written without the option; bins with any mark 3 5 6 4"
else
    fail "flag-bins --low-reads: a summary column that existed before changed, or bins_with_any_mark is wrong (see $_fbl/half/12_flags/bin_flags_summary.tsv)"
fi
# a low_reads row: mark in column 5, no parent bin (columns 8 to 13 empty), the typical reads in column 14
check_exact "flag-bins --low-reads: rows of the table at 1/2 / rows of bins with 3 reads, no parent and a typical number of 7 or more" \
    "$(( $(wc -l < "$_fbl/half/12_flags/bin_flags.tsv" 2>/dev/null || echo 0) - 1 )) $(awk -F'\t' 'NR > 1 && $5 == "low_reads" && $4 == 3 && $8 $9 $10 $11 $12 $13 == "" && $14 >= 7' "$_fbl/half/12_flags/bin_flags.tsv" 2>/dev/null | wc -l | tr -d ' ')" \
    "18 18"
echo "  ⏱ Test 2: $(( SECONDS - T_START ))s"
echo ""
fi  # should_run 2

# ---------------------------------------------------------------------------
# Test 2b: Steps 08-10 with CT,AG dual pattern (reuses 04-07 from Test 2)
# ---------------------------------------------------------------------------

if should_run 2b; then
    T_START=$SECONDS
    echo "[TEST 2b] Steps 08-10: CT,AG dual pattern"
    echo "  ⏳ Running steps 08-10 with --pattern CT,AG ..."

    OUT_CTAG="$OUTPUT_DIR/pipeline_CTAG"
    mkdir -p "$OUT_CTAG"

    # Link the actual upstream outputs through the same path as a user restart.
    "$PIPELINE_DIR/L3Rseq" run \
        --input "$OUT" \
        --outdir "$OUT_CTAG" \
        --ref "$REF" \
        --method longread-umi \
        --pattern CT,AG \
        --keep-intermediates \
        --start-at 8 --stop-at 10 \
        --threads 4 2>&1 | tee "$OUTPUT_DIR/test2b.log" | \
        awk '/\[Step [0-9]/ && !/Done\./ { printf "  %s\n", $0; fflush() }'
    echo ""

    for bc in barcode01 barcode02; do
        for rpi in ${bc}_RPI_1 ${bc}_RPI_2; do
            echo "  --- $bc/$rpi (CT,AG) ---"
            expected_final_ctag=$(count_csv_rows "$EXPECTED_DIR/csv_CTAG/${bc}_${rpi}.csv")

            # EC total under dual pattern
            got_ec_ctag=$(sum_ec_tags "$OUT_CTAG/09_correct/$bc/$rpi/${rpi}_corrected.sam")
            ec_col_ctag=$(head -1 "$EXPECTED_DIR/csv_CTAG/${bc}_${rpi}.csv" | tr ',' '\n' | grep -n 'editing_count' | cut -d: -f1)
            expected_ec_ctag=0
            if [ -n "$ec_col_ctag" ]; then
                expected_ec_ctag=$(tail -n +2 "$EXPECTED_DIR/csv_CTAG/${bc}_${rpi}.csv" | awk -F',' -v c="$ec_col_ctag" '{v=$c; gsub(/[^0-9]/,"",v); s+=v+0} END{print s+0}')
            fi
            if [ "$expected_ec_ctag" -gt 10 ]; then
                check_range "CT,AG EC total ($rpi)" "$got_ec_ctag" "$expected_ec_ctag" "0.10"
            else
                check_range "CT,AG EC total ($rpi)" "$got_ec_ctag" "$expected_ec_ctag" "2.0"
            fi

            # CSV row count
            got_rows_ctag=$(count_csv_rows "$OUT_CTAG/10_csv/${bc}_${rpi}.csv")
            check_exact "CT,AG CSV rows ($rpi)" "$got_rows_ctag" "$expected_final_ctag"
        done
    done
    echo "  ⏱ Test 2b: $(( SECONDS - T_START ))s"
    echo ""
fi

# ---------------------------------------------------------------------------
# Demo viewer: separate dataset with 3 tracks (raw bin, consensus, corrected).
# Uses pipeline intermediates for raw bin + consensus, then generates a mixed
# track of walk-corrected + long edited reads showing C→T at position 606.
# ---------------------------------------------------------------------------

if [ -z "$RUN_TEST" ]; then     # data for the viewer, no test
T_START=$SECONDS
DEMO_DIR="$OUTPUT_DIR/demo"
mkdir -p "$DEMO_DIR"
cat > "$DEMO_DIR/description.txt" <<'EOF'
Walk correction demo

Top two tracks: raw UMI-bin reads and their racon consensus for a single bin. Bottom two tracks: bulk walk correction on 120 synthetic reads with C→T editing at positions 580, 606–607. Compare step 07 (mapping) vs step 09 (corrected) — look for soft-clips (colored tails) shrinking after correction as the walk algorithm extends alignments through the editing sites into the poly-A tail.
EOF

DEMO_BC="barcode01"
DEMO_RPI="barcode01_RPI_1"
DEMO_BIN_DIR="$OUT/04_umi/$DEMO_BC/$DEMO_RPI/UMIclusterfull/0"
DEMO_CONS_FA="$OUT/05_consensus/$DEMO_BC/$DEMO_RPI/consensus_${DEMO_RPI}.fa"

# Find the largest bin FASTQ (most reads for clear visualization)
LARGEST_BIN=""
MAX_READS=0
if [ -d "$DEMO_BIN_DIR" ]; then
    for fq in "$DEMO_BIN_DIR"/*.fastq; do
        [ -f "$fq" ] || continue
        nreads=$(awk 'NR%4==1' "$fq" | wc -l)
        if [ "$nreads" -gt "$MAX_READS" ]; then
            MAX_READS=$nreads
            LARGEST_BIN="$fq"
        fi
    done
fi

if [ -n "$LARGEST_BIN" ] && [ "$MAX_READS" -gt 0 ]; then
    conda activate NanoporeMap 2>/dev/null

    BIN_NAME=$(basename "$LARGEST_BIN" .fastq)
    RAW_DIR="$DEMO_DIR/01_raw_bin/$DEMO_BC/$DEMO_RPI"
    CONS_OUT_DIR="$DEMO_DIR/02_consensus/$DEMO_BC/$DEMO_RPI"
    mkdir -p "$RAW_DIR" "$CONS_OUT_DIR"

    # Map raw bin reads to reference (full adapter structure → soft-clips in IGV)
    minimap2 -a "$REF" "$LARGEST_BIN" 2>/dev/null | \
        samtools sort > "$RAW_DIR/raw_reads.sort.bam" 2>/dev/null
    samtools index "$RAW_DIR/raw_reads.sort.bam" 2>/dev/null

    # Extract and map ONLY the consensus for the selected bin
    if [ -f "$DEMO_CONS_FA" ]; then
        BIN_HEADER=$(grep "^>${BIN_NAME};" "$DEMO_CONS_FA" | head -1 | sed 's/^>//')
        if [ -n "$BIN_HEADER" ]; then
            SINGLE_FA="$CONS_OUT_DIR/single_bin.fa"
            awk -v hdr="$BIN_HEADER" '
                /^>/ { found = ($0 == ">" hdr) }
                found { print }
            ' "$DEMO_CONS_FA" > "$SINGLE_FA"
            minimap2 -a "$REF" "$SINGLE_FA" 2>/dev/null | \
                samtools sort > "$CONS_OUT_DIR/consensus.sort.bam" 2>/dev/null
            samtools index "$CONS_OUT_DIR/consensus.sort.bam" 2>/dev/null
        fi
    fi

    # Generate walk correction demo input (07_map SAM + variant file)
    python3 "$SCRIPT_DIR/generators/generate_demo_data.py" "$DEMO_DIR"

    # Run the actual walk correction program (step 09) on the demo data
    L3RSEQ_UNCHECKED_INPUT=1 "$PIPELINE_DIR/L3Rseq" run \
        --input "$DEMO_DIR" \
        --outdir "$DEMO_DIR" \
        --ref "$REF" \
        --pattern CT \
        --start-at 9 --stop-at 9 \
        --threads 4 > "$OUTPUT_DIR/demo.log" 2>&1

    RAW_COUNT=$(samtools view -c "$RAW_DIR/raw_reads.sort.bam" 2>/dev/null)
    CONS_COUNT=$(samtools view -c "$CONS_OUT_DIR/consensus.sort.bam" 2>/dev/null)
    WALK_MAP=$(samtools view -c "$DEMO_DIR/07_map/demo/demo_demo_RPI_1/demo_demo_RPI_1_aligned.sort.bam" 2>/dev/null)
    WALK_COR=$(samtools view -c "$DEMO_DIR/09_correct/demo/demo_demo_RPI_1/demo_demo_RPI_1_corrected.sort.bam" 2>/dev/null)
    echo "  Demo viewer: raw_bin=$RAW_COUNT reads ($BIN_NAME), consensus=$CONS_COUNT seq, walk=$WALK_MAP→$WALK_COR reads"

    conda deactivate 2>/dev/null
fi
echo "  ⏱ Demo: $(( SECONDS - T_START ))s"
echo ""

# ---------------------------------------------------------------------------
# Pipeline viewer: corrected reads for all samples.
# Creates a "pipeline" tab in the IGV viewer with every barcode/RPI from
# the Test 2 pipeline_CT run, showing only the step 09 corrected tracks.
# ---------------------------------------------------------------------------

PIPE_DIR="$OUTPUT_DIR/pipeline"
mkdir -p "$PIPE_DIR"
cat > "$PIPE_DIR/description.txt" <<'EOF'
CT-pattern pipeline — only C→T counted as editing

Tail-corrected reads (step 09) for all samples. barcode01/RPI_1 has C→T editing (high EC); barcode01/RPI_2 has A→G (not counted, appears as noise); barcode02/RPI_1 has CT+AG (only CT counted); barcode02/RPI_2 has T→C editing (not counted, appears as noise). Try "Group by EC" to see the difference.

Command:
L3Rseq run --pattern CT --method longread-umi --start-at 4 --stop-at 10
EOF
ln -sfn "$OUT/09_correct" "$PIPE_DIR/09_correct"
ln -sfn "$OUT/04_umi"     "$PIPE_DIR/04_umi"
ln -sfn "$OUT/11_count"   "$PIPE_DIR/11_count"
echo "  Pipeline CT viewer: linked corrected BAMs for all samples"

# CT+AG dual-pattern viewer tab
if [ -d "$OUTPUT_DIR/pipeline_CTAG/09_correct" ]; then
    PIPE_DUAL_DIR="$OUTPUT_DIR/pipeline_dual"
    mkdir -p "$PIPE_DUAL_DIR"
    cat > "$PIPE_DUAL_DIR/description.txt" <<'EOF'
CT+AG dual-pattern pipeline — both C→T and A→G counted as editing

Same reads as "pipeline" tab, but both C→T and A→G count as editing (EC). Compare: barcode01/RPI_2 (AG only) now shows high EC; barcode02/RPI_1 (CT+AG) shows combined EC from both patterns. barcode02/RPI_2 (T→C editing) is unchanged because TC is not in the pattern.

Command:
L3Rseq run --pattern CT,AG --method longread-umi --start-at 8 --stop-at 10
EOF
    ln -sfn "$(cd "$OUTPUT_DIR/pipeline_CTAG" && pwd)/09_correct" "$PIPE_DUAL_DIR/09_correct"
    echo "  Pipeline CT+AG viewer: linked corrected BAMs for all samples"
fi
echo ""
fi  # demo

# ---------------------------------------------------------------------------
# Test 3: Synthetic SLAM-seq validation (CT + count-pattern TC)
# ---------------------------------------------------------------------------
# Validates step 09-10 on synthetic SLAM-seq data using test_gene.fasta.
# 40 reads with fixed C->T editing sites and graduated T->C SLAM labeling.
#   Pattern: CT, count-pattern: TC
# Expected: 40 reads, EC=96, SC=590, NC=101

if should_run 3; then
T_START=$SECONDS
export L3RSEQ_UNCHECKED_INPUT=1   # alignments of a generator: no records
echo "[TEST 3] Synthetic SLAM-seq validation (steps 09-10)"
echo ""

SLAM_DATA="$DATA_DIR/slam_test"
SLAM_OUT="$OUTPUT_DIR/pipeline_SLAM"
mkdir -p "$SLAM_OUT"
cat > "$SLAM_OUT/description.txt" <<'EOF'
SLAM-seq validation — C→T editing + T→C metabolic labeling

Synthetic reads with C→T editing (EC tag) and T→C SLAM labeling (SC tag). 40 reads, EC=96, SC=590, NC=101. Try "Group by EC" or "Group by SC" to see editing vs labeling gradients.

Command:
L3Rseq run --pattern CT --count-pattern TC --start-at 9 --stop-at 10
EOF

"$PIPELINE_DIR/L3Rseq" run \
    --input "$SLAM_DATA" \
    --outdir "$SLAM_OUT" \
    --ref "$REF" \
    --method longread-umi \
    --pattern CT \
    --count-pattern TC \
    --start-at 9 --stop-at 10 \
    --threads 4 > "$OUTPUT_DIR/test4b.log" 2>&1

SLAM_SAM="$SLAM_OUT/09_correct/slam/slam_RPI_5/slam_RPI_5_corrected.sam"
SLAM_CSV="$SLAM_OUT/10_csv/slam_slam_RPI_5.csv"

# Read count
slam_reads=$(count_sam_reads "$SLAM_SAM")
check_exact "SLAM reads" "$slam_reads" "40"

# EC total (C->T editing at fixed sites)
slam_ec=$(sum_ec_tags "$SLAM_SAM")
check_exact "SLAM EC total (C->T)" "$slam_ec" "96"

# SC total (T->C secondary, SLAM-seq gradient: 0/low/medium/high)
slam_sc=$(sum_sc_tags "$SLAM_SAM")
check_exact "SLAM SC total (T->C)" "$slam_sc" "590"

# NC total (noise)
slam_nc=$(grep -v '^@' "$SLAM_SAM" | grep -oE 'NC:i:[0-9]+' | sed 's/NC:i://' | awk '{s+=$1} END{print s+0}')
check_exact "SLAM NC total (noise)" "$slam_nc" "101"

# CSV export
slam_csv_rows=$(count_csv_rows "$SLAM_CSV")
check_exact "SLAM CSV rows" "$slam_csv_rows" "40"

# CSV has secondary_editing_count column (21 columns)
slam_csv_cols=$(count_csv_cols "$SLAM_CSV")
check_exact "SLAM CSV columns" "$slam_csv_cols" "21"

# Quality report exists
if [ -f "$SLAM_OUT/10_csv/slam_slam_RPI_5_quality_report.txt" ]; then
    pass "SLAM quality report exists"
else
    fail "SLAM quality report missing"
fi

# --repair-indel-pairs reaches step 09 through the dispatcher. The synthetic
# reads carry no insertion + deletion pair, so the counts must not move; the
# repair itself is tested in tests/python/test_indel_pairs.py.
SLAM_RI_OUT="$OUTPUT_DIR/pipeline_SLAM_repair"
mkdir -p "$SLAM_RI_OUT"
"$PIPELINE_DIR/L3Rseq" run \
    --input "$SLAM_DATA" \
    --outdir "$SLAM_RI_OUT" \
    --ref "$REF" \
    --method longread-umi \
    --pattern CT \
    --count-pattern TC \
    --repair-indel-pairs \
    --start-at 9 --stop-at 10 \
    --threads 4 > "$OUTPUT_DIR/test4c.log" 2>&1
SLAM_RI_DIR="$SLAM_RI_OUT/09_correct/slam/slam_RPI_5"
if [ -f "$SLAM_RI_DIR/slam_RPI_5_indel_repair.tsv" ]; then
    pass "SLAM --repair-indel-pairs: repair table written"
else
    fail "SLAM --repair-indel-pairs: repair table missing"
fi
if [ ! -e "$SLAM_OUT/09_correct/slam/slam_RPI_5/slam_RPI_5_indel_repair.tsv" ]; then
    pass "SLAM without the option: no repair table"
else
    fail "SLAM without the option: repair table present"
fi
if diff -q <(grep -v '^@' "$SLAM_SAM") <(grep -v '^@' "$SLAM_RI_DIR/slam_RPI_5_corrected.sam") >/dev/null; then
    pass "SLAM --repair-indel-pairs: reads without indel pairs unchanged"
else
    fail "SLAM --repair-indel-pairs: reads differ from the run without the option"
fi

# --keep-chimeric reaches step 09 through the dispatcher. Step 09 says what the
# option does with the databases at hand: reads are kept (cDNA database
# present), or nothing can be marked (no cDNA database, as in CI). What it
# does to a read is tested in tests/python/test_tail_correct.py.
SLAM_KC_OUT="$OUTPUT_DIR/pipeline_SLAM_keepchim"
mkdir -p "$SLAM_KC_OUT"
"$PIPELINE_DIR/L3Rseq" run \
    --input "$SLAM_DATA" \
    --outdir "$SLAM_KC_OUT" \
    --ref "$REF" \
    --method longread-umi \
    --pattern CT \
    --count-pattern TC \
    --keep-chimeric \
    --start-at 9 --stop-at 10 \
    --threads 4 > "$OUTPUT_DIR/test4d.log" 2>&1
if grep -qE "Chimeric reads are KEPT|--keep-chimeric without a cDNA database" "$OUTPUT_DIR/test4d.log" \
    && [ -s "$SLAM_KC_OUT/09_correct/slam/slam_RPI_5/slam_RPI_5_corrected.sam" ]; then
    pass "SLAM --keep-chimeric: option reaches step 09"
else
    fail "SLAM --keep-chimeric: step 09 did not report the option"
fi

unset L3RSEQ_UNCHECKED_INPUT
echo "  ⏱ Test 3: $(( SECONDS - T_START ))s"
echo ""
fi  # should_run 3

# ---------------------------------------------------------------------------
# Test 5: Intron splicing support (--introns flag)
# ---------------------------------------------------------------------------

if should_run 4; then
T_START=$SECONDS
export L3RSEQ_UNCHECKED_INPUT=1   # alignments of a generator: no records
echo "[TEST 4] Splicing annotation + discovery"
echo ""

SPLICE_DIR="$DATA_DIR/splice_test"

# Run step 09 with --introns
mkdir -p "$OUTPUT_DIR/pipeline_splice"
cat > "$OUTPUT_DIR/pipeline_splice/description.txt" <<'EOF'
Splice annotation — intron splicing detection with SJ tags

Reads with known introns annotated with SJ tags (S=spliced, R=retained, –=not spanned). Use "Group by SJ" to separate spliced, retained, and unspanned reads.

Command:
L3Rseq run --pattern CT --introns introns.bed --start-at 9 --stop-at 10
EOF

"$PIPELINE_DIR/L3Rseq" run \
    --input "$SPLICE_DIR" \
    --outdir "$OUTPUT_DIR/pipeline_splice" \
    --ref "$PIPELINE_DIR/resources/references/test_gene_with_intron.fasta" \
    --method longread-umi \
    --pattern CT \
    --introns "$SPLICE_DIR/introns.bed" \
    --start-at 9 --stop-at 10 \
    --threads 4 > "$OUTPUT_DIR/test5.log" 2>&1

SPLICE_SAM="$OUTPUT_DIR/pipeline_splice/09_correct/barcode_splice/barcode_splice_RPI_1/barcode_splice_RPI_1_corrected.sam"

# SJ tags should be present on all reads
sj_count=$(grep -v '^@' "$SPLICE_SAM" | grep -c 'SJ:Z:') || sj_count=0
total_reads=$(count_sam_reads "$SPLICE_SAM")
check_exact "SJ tag present on all reads" "$sj_count" "$total_reads"

# Count splice patterns
spliced=$(grep -v '^@' "$SPLICE_SAM" | grep -c 'SJ:Z:S') || spliced=0
unspliced=$(grep -v '^@' "$SPLICE_SAM" | grep -c 'SJ:Z:R') || unspliced=0
unknown=$(grep -v '^@' "$SPLICE_SAM" | grep -c 'SJ:Z:-') || unknown=0

check_exact "Spliced reads (SJ:Z:S)" "$spliced" "15"
check_exact "Unspliced reads (SJ:Z:R)" "$unspliced" "10"
check_exact "Unknown reads (SJ:Z:-)" "$unknown" "5"

# EC tags should reflect C-to-T editing at 8 exon sites (~70% rate)
splice_ec=$(grep -v '^@' "$SPLICE_SAM" | grep -oP 'EC:i:\K[0-9]+' | awk '{s+=$1} END{print s+0}')
check_range "Splice EC total (C->T)" "$splice_ec" "162" "0.10"

# NC tags (background noise) should be present
splice_nc_count=$(grep -v '^@' "$SPLICE_SAM" | grep -c 'NC:i:') || splice_nc_count=0
check_exact "Splice NC tag present" "$splice_nc_count" "$total_reads"

# CSV should have splice columns
SPLICE_CSV="$OUTPUT_DIR/pipeline_splice/10_csv/barcode_splice_barcode_splice_RPI_1.csv"
if head -1 "$SPLICE_CSV" | grep -q 'splice_pattern'; then
    pass "CSV has splice_pattern column"
else
    fail "CSV missing splice_pattern column"
fi
# Their names say what they are: spliced_read_1, unspliced_read_16, short_read_26, ...
check_exact "CSV: how many reads with which name, pattern, introns spliced and introns retained" \
    "$(csv_columns "$SPLICE_CSV" QNAME splice_pattern introns_spliced introns_retained | sed 's/_read_[^ ]*//' | LC_ALL=C sort | uniq -c | xargs)" \
    "5 short - 0 0 15 spliced S 1 0 10 unspliced R 0 1"

# Discovery should find the intron
"$PIPELINE_DIR/L3Rseq" discover-introns \
    --input "$SPLICE_DIR/07_map" \
    --outdir "$OUTPUT_DIR/discover_splice" > "$OUTPUT_DIR/test5_discover.log" 2>&1

DISCOVER_BED="$OUTPUT_DIR/discover_splice/barcode_splice_barcode_splice_RPI_1_candidate_introns.bed"
if [ -f "$DISCOVER_BED" ] && [ -s "$DISCOVER_BED" ]; then
    # Check the discovered intron is at position 300-500
    disc_start=$(head -1 "$DISCOVER_BED" | cut -f2)
    disc_end=$(head -1 "$DISCOVER_BED" | cut -f3)
    if [ "$disc_start" = "300" ] && [ "$disc_end" = "500" ]; then
        pass "Discovery found intron at 300-500"
    else
        fail "Discovery found wrong position: $disc_start-$disc_end (expected 300-500)"
    fi
else
    fail "Discovery BED file missing or empty"
fi
unset L3RSEQ_UNCHECKED_INPUT
echo "  ⏱ Test 4: $(( SECONDS - T_START ))s"
echo ""
fi  # should_run 4

# ---------------------------------------------------------------------------
# Test 6: BLAST + Walk Correction
# ---------------------------------------------------------------------------

if should_run 5; then
T_START=$SECONDS
export L3RSEQ_UNCHECKED_INPUT=1   # alignments of a generator: no records
echo "========================================"
echo "[TEST 5] BLAST + walk correction"
echo "========================================"
echo ""

BLAST_DATA="$DATA_DIR/blast_test"

MOCK_BLAST_DIR="$PIPELINE_DIR/resources/blast"

# Run steps 09-10 with mock BLAST databases
mkdir -p "$OUTPUT_DIR/pipeline_blast"
cat > "$OUTPUT_DIR/pipeline_blast/description.txt" <<'EOF'
BLAST + walk correction — soft-clip classification and translocation detection

Validates soft-clip extension via BLAST alignment, chimeric read removal, poly-A detection, and translocation tagging (TL:i:1). Try "Group by TL" to separate translocations (TL=1) from normal reads (TL=0), and "Sort by DS" to order by double-sorter priority.

Command:
L3Rseq run --pattern CT --blast-db mock_chrm_db --blast-db2 mock_cdna_db --start-at 9 --stop-at 10
EOF

"$PIPELINE_DIR/L3Rseq" run \
    --input "$BLAST_DATA" \
    --outdir "$OUTPUT_DIR/pipeline_blast" \
    --ref "$REF" \
    --pattern CT \
    --blast-db "$MOCK_BLAST_DIR/mock_chrm/mock_chrm_db" \
    --blast-db2 "$MOCK_BLAST_DIR/mock_cdna/mock_cdna_db" \
    --start-at 9 --stop-at 10 \
    --threads 4 > "$OUTPUT_DIR/test6.log" 2>&1

BLAST_SAM="$OUTPUT_DIR/pipeline_blast/09_correct/barcode_blast/barcode_blast_RPI_1/barcode_blast_RPI_1_corrected.sam"
CHIM_SAM="$OUTPUT_DIR/pipeline_blast/09_correct/barcode_blast/barcode_blast_RPI_1/barcode_blast_RPI_1_chimeric_rightclip.sam"
BLAST_ODIR="$OUTPUT_DIR/pipeline_blast/09_correct/barcode_blast/barcode_blast_RPI_1"
BLAST_CSV="$OUTPUT_DIR/pipeline_blast/10_csv/barcode_blast_barcode_blast_RPI_1.csv"

# Read expected CIGARs from generator output
EXPECTED_CIGARS="$BLAST_DATA/expected_cigars.txt"

# --- Walk correction assertions ---
while IFS=$'\t' read -r qname orig expected; do
    short_name="${qname%%;*}"
    got=$(grep "$qname" "$BLAST_SAM" | cut -f6)
    if [ "$got" = "$expected" ]; then
        pass "$short_name CIGAR corrected: $orig → $got"
    else
        fail "$short_name CIGAR wrong: expected $expected, got $got (was $orig)"
    fi
done < "$EXPECTED_CIGARS"

# --- ChrM translocation assertions (4 reads: 2 cox1 + 2 nad1) ---
for r in chrm_cox1_head chrm_cox1_tail chrm_nad1_head chrm_nad1_mid; do
    if grep "$r" "$BLAST_SAM" | grep -q 'TL:i:1'; then
        pass "$r has TL:i:1 (translocation)"
    else
        fail "$r missing TL:i:1"
    fi
done

# --- Chimeric filtering assertions (4 reads: 2 rRNA + 1 28S + 1 Rubisco) ---
for r in chimeric_18S_head chimeric_18S_mid chimeric_28S chimeric_Rubisco; do
    if grep -q "$r" "$CHIM_SAM" && ! grep -q "$r" "$BLAST_SAM"; then
        pass "$r in chimeric_rightclip.sam (not in corrected)"
    else
        fail "$r classification wrong"
    fi
done

chimeric_count=$(grep -cv '^@' "$CHIM_SAM" || true)
check_exact "Chimeric read count" "$chimeric_count" "4"

# --- Poly-A retention assertions (4 reads) ---
for r in polya_150 polya_80 polya_60 polya_100; do
    if grep "$r" "$BLAST_SAM" | grep -q 'TL:i:0'; then
        pass "$r retained in corrected (poly-A, TL:i:0)"
    else
        fail "$r not retained or wrong TL tag"
    fi
done

# --- Unidentified clip retention assertions (4 reads) ---
for r in unid_clip_70 unid_clip_90 unid_clip_55 unid_clip_110; do
    if grep -q "$r" "$BLAST_SAM"; then
        pass "$r retained in corrected (unidentified clip)"
    else
        fail "$r missing from corrected"
    fi
done

# --- The same reads in the CSV ---
# (behind the alignment of each: the edited sites that it now covers)
check_exact "CSV: the corrected reads, their alignments and numbers of edited sites" \
    "$(csv_columns "$BLAST_CSV" QNAME CIGAR editing_count | grep '^walk_' | LC_ALL=C sort | xargs)" \
    "$(cut -f 1,3 "$EXPECTED_CIGARS" | paste - <(printf '%s\n' 2 6 9 13 4 4 11 4) | tr '\t' ' ' | LC_ALL=C sort | xargs)"
check_exact "CSV: the translocations" \
    "$(csv_columns "$BLAST_CSV" QNAME translocation | awk '$2 == 1 {print $1}' | LC_ALL=C sort | xargs)" \
    "chrm_cox1_head;ubs=8 chrm_cox1_tail;ubs=8 chrm_nad1_head;ubs=8 chrm_nad1_mid;ubs=8"

# --- Count and file assertions ---
corrected_count=$(grep -cv '^@' "$BLAST_SAM" || true)
check_exact "Corrected read count" "$corrected_count" "28"

csv_rows=$(tail -n+2 "$BLAST_CSV" | wc -l | tr -d ' ')
check_exact "CSV row count" "$csv_rows" "28"

if [ -s "$BLAST_ODIR/barcode_blast_RPI_1_blast_rightclip_queries.fa" ]; then
    pass "BLAST query FASTA exists and non-empty"
else
    fail "BLAST query FASTA missing or empty"
fi

control_count=$(grep -c 'control_' "$BLAST_SAM" || true)
check_exact "Control reads in corrected" "$control_count" "8"

unset L3RSEQ_UNCHECKED_INPUT
echo "  ⏱ Test 5: $(( SECONDS - T_START ))s"
echo ""
fi  # should_run 5

# ---------------------------------------------------------------------------
# Test 10: Known molecules (steps 01-12, both launchers)
# ---------------------------------------------------------------------------
# About 640 made-up molecules with the genes, edited sites and read errors of a real library go through
# the whole pipeline, with four sets of settings. Every molecule must come back as it was put in, or must
# be gone. tests/known_molecules/library.py makes them, check.py compares them.

if should_run 10; then
T_START=$SECONDS
echo "[TEST 10] Known molecules"
echo ""
run_script "Known molecules" /opt/miniforge/envs/l3rseq_py/bin/python \
    "$SCRIPT_DIR/known_molecules/run.py" "$OUTPUT_DIR/known_molecules"
echo "  ⏱ Test 10: $(( SECONDS - T_START ))s"
echo ""
fi  # should_run 10

# ---------------------------------------------------------------------------
# Test 11: Every setting of the config file reaches its step (both launchers)
# ---------------------------------------------------------------------------

if should_run 11; then
T_START=$SECONDS
echo "[TEST 11] Settings"
echo ""
run_script "Settings" /opt/miniforge/envs/l3rseq_py/bin/python \
    "$SCRIPT_DIR/test_settings.py" "$OUTPUT_DIR/settings"
echo "  ⏱ Test 11: $(( SECONDS - T_START ))s"
echo ""
fi  # should_run 11

# ---------------------------------------------------------------------------
# Test 6: IGV viewer API
# ---------------------------------------------------------------------------

if should_run 6; then
T_START=$SECONDS
echo "[TEST 6] IGV viewer API"
echo ""

# Start viewer on test output, wait for it to be ready
"$PIPELINE_DIR/L3Rseq" viewer --stop 2>/dev/null
"$PIPELINE_DIR/L3Rseq" viewer --dir "$OUTPUT_DIR" > /dev/null 2>&1
VIEWER_UP=0
for _i in 1 2 3 4 5; do
    if curl -sf http://localhost:8080/ > /dev/null 2>&1; then
        VIEWER_UP=1; break
    fi
    sleep 1
done

if [ "$VIEWER_UP" -eq 0 ]; then
    fail "Viewer failed to start"
else
    pass "Viewer started on port 8080"

    # /api/datasets — check dataset count and known names
    _ds_json=$(curl -sf http://localhost:8080/api/datasets 2>/dev/null || true)
    if [ -n "$_ds_json" ]; then
        _ds_count=$(echo "$_ds_json" | python3 -c "import json,sys; print(len(json.load(sys.stdin)['datasets']))" 2>/dev/null)
        _min_ds=$( [ "$QUICK" -eq 1 ] && echo 5 || echo 6 )
        if [ "$_ds_count" -ge "$_min_ds" ]; then
            pass "API /datasets: $_ds_count datasets (expected >=$_min_ds)"
        else
            fail "API /datasets: $_ds_count datasets (expected >=$_min_ds)"
        fi
        # Check key datasets exist (pipeline_dual only in full mode)
        _ds_names="pipeline pipeline_blast pipeline_SLAM pipeline_splice demo"
        [ "$QUICK" -eq 0 ] && _ds_names="$_ds_names pipeline_dual"
        for _ds_name in $_ds_names; do
            if echo "$_ds_json" | python3 -c "import json,sys; ds=json.load(sys.stdin)['datasets']; sys.exit(0 if any('$_ds_name' in d for d in ds) else 1)" 2>/dev/null; then
                pass "API /datasets: '$_ds_name' found"
            else
                fail "API /datasets: '$_ds_name' missing"
            fi
        done
        # Check descriptions present
        _desc_count=$(echo "$_ds_json" | python3 -c "import json,sys; print(sum(1 for d in json.load(sys.stdin).get('datasetInfo',[]) if d.get('description')))" 2>/dev/null)
        if [ "$_desc_count" -ge "$_min_ds" ]; then
            pass "API /datasets: $_desc_count descriptions (expected >=$_min_ds)"
        else
            fail "API /datasets: only $_desc_count descriptions (expected >=$_min_ds)"
        fi
    else
        fail "API /datasets: no response"
    fi

    # /api/tracks — check pipeline tracks
    _tracks_json=$(curl -sf "http://localhost:8080/api/tracks?name=$(echo "$_ds_json" | python3 -c "import json,sys; ds=json.load(sys.stdin)['datasets']; print(next(d for d in ds if 'pipeline' == d.split('/')[-1]))" 2>/dev/null)" 2>/dev/null || true)
    if [ -n "$_tracks_json" ]; then
        _track_count=$(echo "$_tracks_json" | python3 -c "import json,sys; print(len(json.load(sys.stdin)['tracks']))" 2>/dev/null)
        check_exact "API /tracks: pipeline track count" "$_track_count" "4"
    else
        fail "API /tracks: no response"
    fi

    # /api/pileup — check pileup has tag summaries (was silently broken before refactor)
    _pileup_ds=$(echo "$_ds_json" | python3 -c "import json,sys; ds=json.load(sys.stdin)['datasets']; print(next(d for d in ds if 'pipeline' == d.split('/')[-1]))" 2>/dev/null)
    _pileup=$(curl -sf "http://localhost:8080/api/pileup?name=$_pileup_ds" 2>/dev/null || true)
    if [ -n "$_pileup" ]; then
        _ec_lines=$(echo "$_pileup" | grep -c '  EC: total=' || true)
        if [ "$_ec_lines" -ge 2 ]; then
            pass "API /pileup: $_ec_lines tracks with EC summary"
        else
            fail "API /pileup: only $_ec_lines EC summaries (expected >=2)"
        fi
        _cigar_lines=$(echo "$_pileup" | grep -c '  CIGARs:' || true)
        check_exact "API /pileup: CIGAR summaries" "$_cigar_lines" "4"
    else
        fail "API /pileup: no response"
    fi

    # --- Requests the viewer must refuse (v1.2.1 ran or crashed on them) ---
    _vcode() { curl -s -o /dev/null -m 20 -w '%{http_code}' "$@"; }
    _v="http://localhost:8080"
    # A region is pasted into no command line any more; shell syntax in it
    # must be rejected, and nothing may run.
    _v_mark="$OUTPUT_DIR/viewer_injection_marker"
    rm -f "$_v_mark"
    check_exact "Viewer: region with a shell command is rejected" \
        "$(_vcode -G "$_v/api/pileup" --data-urlencode "name=$_pileup_ds" --data-urlencode "region=test_gene:1-100; touch $_v_mark #")" "400"
    check_exact "Viewer: region with \$(...) is rejected" \
        "$(_vcode -G "$_v/api/pileup" --data-urlencode "name=$_pileup_ds" --data-urlencode "region=\$(touch $_v_mark)")" "400"
    check_exact "Viewer: region starting with '-' (a samtools option) is rejected" \
        "$(_vcode -G "$_v/api/pileup" --data-urlencode "name=$_pileup_ds" --data-urlencode "region=-o$_v_mark")" "400"
    if [ -e "$_v_mark" ]; then
        fail "Viewer: a command from the region parameter was executed"
        rm -f "$_v_mark"
    else
        pass "Viewer: nothing from the region parameter was executed"
    fi
    check_exact "Viewer: a valid region still works" \
        "$(_vcode -G "$_v/api/pileup" --data-urlencode "name=$_pileup_ds" --data-urlencode "region=test_gene:1-200")" "200"
    # Each of these stopped the v1.2.1 server.
    check_exact "Viewer: malformed URL gives 400" "$(_vcode "$_v/%")" "400"
    check_exact "Viewer: a folder is not a file (404)" "$(_vcode "$_v/js/")" "404"
    check_exact "Viewer: dataset name __proto__ gives 404" "$(_vcode "$_v/api/tracks?name=__proto__")" "404"
    check_exact "Viewer: still running after the bad requests" "$(_vcode "$_v/healthz")" "200"
    # Only alignment files are served from the workspace.
    check_exact "Viewer: /data/ does not serve other workspace files" "$(_vcode "$_v/data/L3Rseq")" "404"
    check_exact "Viewer: /data/ does not serve .git" "$(_vcode "$_v/data/.git/config")" "404"
    check_exact "Viewer: gene name cannot leave the coverage folder" \
        "$(_vcode -G "$_v/api/gene-coverage" --data-urlencode "name=$_pileup_ds" --data-urlencode "sample=x" --data-urlencode "gene=/../../../../etc/x")" "400"
    if curl -s -D - -o /dev/null -H 'Origin: http://example.org' "$_v/healthz" | grep -qi '^access-control-allow-origin'; then
        fail "Viewer: answers are readable from other web sites (CORS header sent)"
    else
        pass "Viewer: no cross-origin access for other web sites"
    fi
    if command -v ss >/dev/null 2>&1; then
        check_exact "Viewer: listens on the loopback address only" \
            "$(ss -ltn 2>/dev/null | awk '$4 ~ /:8080$/ {print $4}' | sort -u | tr '\n' ' ')" "127.0.0.1:8080 "
    fi

    # IGV.js patches — verify tag value 0 fixes survived
    _igv_path="$PIPELINE_DIR/igv_viewer/node_modules/igv/dist/igv.min.js"
    if grep -q 'e.tags()\[n\]??"' "$_igv_path" 2>/dev/null; then
        pass "IGV.js patch: tag value 0 in getTag"
    else
        fail "IGV.js patch: tag value 0 in getTag missing"
    fi
    if grep -q 'Tp(r,n,i)??"' "$_igv_path" 2>/dev/null; then
        pass "IGV.js patch: tag value 0 in group key"
    else
        fail "IGV.js patch: tag value 0 in group key missing"
    fi
    if grep -q 'this.groupBy&&n!==""){i.save()' "$_igv_path" 2>/dev/null; then
        pass "IGV.js patch: group label for value 0"
    else
        fail "IGV.js patch: group label for value 0 missing"
    fi

    "$PIPELINE_DIR/L3Rseq" viewer --stop 2>/dev/null
fi
echo "  ⏱ Test 6: $(( SECONDS - T_START ))s"
echo ""
fi  # should_run 6

# ---------------------------------------------------------------------------
# Test 9: Shell function unit tests (CIGAR, splice, BLAST)
# ---------------------------------------------------------------------------

if should_run 9; then
T_START=$SECONDS
echo "[TEST 9] Shell function unit tests"
echo ""

run_script "Shell functions" bash "$SCRIPT_DIR/test_shell_functions.sh"

# Python unit tests that import the tool scripts, so they need the tools' own
# conda envs (the pytest suite in tests/python/ runs in l3rseq_py). They skip
# themselves when the import fails, which must not pass here.
for _ut in "UMIC-seq:test_umic_seq.py" "analysis:test_plot_umi_bins.py"; do
    _ut_env="${_ut%%:*}"; _ut_file="${_ut#*:}"
    conda activate "$_ut_env"
    if _ut_out=$(cd "$SCRIPT_DIR" && python -B -m unittest "$_ut_file" 2>&1) && [[ "$_ut_out" != *skipped=* ]]; then
        pass "Unit tests $_ut_file ($_ut_env env): $(echo "$_ut_out" | grep -oE 'Ran [0-9]+ tests' | head -1)"
    else
        fail "Unit tests $_ut_file ($_ut_env env) failed"
        echo "$_ut_out" | tail -5
    fi
    conda deactivate
done
echo "  ⏱ Test 9: $(( SECONDS - T_START ))s"
echo ""
fi  # should_run 9

# ---------------------------------------------------------------------------
# Test 7: Plot generation (analysis conda env + plot_umi_bins.py)
# ---------------------------------------------------------------------------

if should_run 7; then
T_START=$SECONDS
echo "[TEST 7] Plot generation (analysis env)"
echo ""

# Check analysis env exists and has matplotlib/numpy
if conda run -n analysis python -c "import matplotlib; import numpy" 2>/dev/null; then
    pass "analysis env: matplotlib + numpy importable"
else
    fail "analysis env: matplotlib or numpy missing"
fi

# Generate plots for CT pipeline
PLOT_DIR="$OUTPUT_DIR/pipeline_CT/figures"
rm -rf "$PLOT_DIR"
if conda run -n analysis python3 "$PIPELINE_DIR/scripts/plot_umi_bins.py" \
    "$OUTPUT_DIR/pipeline_CT" --quality --pattern CT > "$OUTPUT_DIR/test7_ct.log" 2>&1; then
    pass "plot_umi_bins.py --pattern CT ran successfully"
else
    fail "plot_umi_bins.py --pattern CT failed (see test7_ct.log)"
fi

# Check PNGs were created (4 samples)
_plot_count=$(find "$PLOT_DIR" -name '*.png' 2>/dev/null | wc -l)
check_exact "CT plot PNGs generated" "$_plot_count" "4"

# Check plots have non-trivial size (>10KB = real content, not empty/error)
_small_plots=0
for _png in "$PLOT_DIR"/*.png; do
    [ -f "$_png" ] || continue
    _size=$(wc -c < "$_png")
    if [ "$_size" -lt 10000 ]; then
        _small_plots=$((_small_plots + 1))
    fi
done
check_exact "CT plots with valid size (>10KB)" "$_small_plots" "0"

# Generate plots for CT,AG pipeline
if [ -d "$OUTPUT_DIR/pipeline_CTAG/10_csv" ]; then
    PLOT_CTAG_DIR="$OUTPUT_DIR/pipeline_CTAG/figures"
    rm -rf "$PLOT_CTAG_DIR"
    if conda run -n analysis python3 "$PIPELINE_DIR/scripts/plot_umi_bins.py" \
        "$OUTPUT_DIR/pipeline_CTAG" --quality --pattern CT,AG > "$OUTPUT_DIR/test7_ctag.log" 2>&1; then
        pass "plot_umi_bins.py --pattern CT,AG ran successfully"
    else
        fail "plot_umi_bins.py --pattern CT,AG failed (see test7_ctag.log)"
    fi
    _plot_ctag_count=$(find "$PLOT_CTAG_DIR" -name '*.png' 2>/dev/null | wc -l)
    check_exact "CT,AG plot PNGs generated" "$_plot_ctag_count" "4"
fi

echo "  ⏱ Test 7: $(( SECONDS - T_START ))s"
echo ""
fi

# ---------------------------------------------------------------------------
# Test 8: Gene-level read counting (regions + count subcommands)
# ---------------------------------------------------------------------------

if should_run 8; then
T_START=$SECONDS
echo "[TEST 8] Gene-level read counting"
echo ""

# The table of `L3Rseq regions` from each kind of input
run_script "regions" bash "$SCRIPT_DIR/test_regions.sh"

# 8a. Regions from coordinates
REGIONS_OUT="$OUTPUT_DIR/test_regions_coords.tsv"
rm -f "$REGIONS_OUT"
if "$PIPELINE_DIR/L3Rseq" regions \
    --coordinates "test_gene:test_gene:1-1300" \
    --output "$REGIONS_OUT" > "$OUTPUT_DIR/test8_regions.log" 2>&1; then
    pass "regions --coordinates ran successfully"
else
    fail "regions --coordinates failed (see test8_regions.log)"
fi

# Verify regions TSV format
if [ -f "$REGIONS_OUT" ]; then
    _region_lines=$(grep -cv '^#' "$REGIONS_OUT" 2>/dev/null || echo 0)
    check_exact "regions output has 1 gene" "$_region_lines" "1"
    _region_cols=$(head -2 "$REGIONS_OUT" | tail -1 | awk -F'\t' '{print NF}')
    check_exact "regions output has 6 columns" "$_region_cols" "6"
else
    fail "regions output file not created"
fi

# 8b. Regions from BED
REGIONS_BED_OUT="$OUTPUT_DIR/test_regions_bed.tsv"
rm -f "$REGIONS_BED_OUT"
if "$PIPELINE_DIR/L3Rseq" regions \
    --bed "$DATA_DIR/test_regions.bed" \
    --output "$REGIONS_BED_OUT" > "$OUTPUT_DIR/test8_bed.log" 2>&1; then
    pass "regions --bed ran successfully"
else
    fail "regions --bed failed (see test8_bed.log)"
fi

# 8c. Count subcommand with TSV regions
# Use --min-frac 0.3: synthetic consensus reads are ~500-800bp fragments of
# the 1300bp test_gene, so they don't span 95% of the region.
COUNT_DIR="$OUTPUT_DIR/pipeline_CT/11_count"
rm -rf "$COUNT_DIR"
if "$PIPELINE_DIR/L3Rseq" count \
    --input "$OUTPUT_DIR/pipeline_CT" \
    --outdir "$OUTPUT_DIR/pipeline_CT" \
    --regions "$DATA_DIR/test_regions.tsv" \
    --min-frac 0.3 \
    > "$OUTPUT_DIR/test8_count.log" 2>&1; then
    pass "count subcommand ran successfully"
else
    fail "count subcommand failed (see test8_count.log)"
fi

# Verify output files
if [ -d "$COUNT_DIR" ]; then
    pass "11_count/ directory created"
else
    fail "11_count/ directory not created"
fi

# Per-sample count files
_sample_files=$(find "$COUNT_DIR" -maxdepth 1 -name "*_gene_counts.tsv" 2>/dev/null | wc -l)
check_exact "per-sample count TSVs" "$_sample_files" "4"

# Merged counts
if [ -f "$COUNT_DIR/gene_counts_all.tsv" ]; then
    pass "gene_counts_all.tsv exists"
    _merged_rows=$(tail -n +2 "$COUNT_DIR/gene_counts_all.tsv" 2>/dev/null | wc -l | tr -d ' ')
    if [ "$_merged_rows" -gt 0 ]; then
        pass "gene_counts_all.tsv has data rows ($_merged_rows)"
    else
        fail "gene_counts_all.tsv is empty"
    fi
else
    fail "gene_counts_all.tsv not created"
fi

# Isoform discovery
if [ -f "$COUNT_DIR/isoform_discovery.tsv" ]; then
    pass "isoform_discovery.tsv exists"
else
    fail "isoform_discovery.tsv not created"
fi

# Coverage files
_cov_files=$(find "$COUNT_DIR/coverage" -name "*.depth.tsv" 2>/dev/null | wc -l)
check_exact "coverage depth files" "$_cov_files" "4"

# Verify counts are reasonable: total across all samples should match flagstat
# (each primary.sort.bam has only mapped primary reads)
conda activate NanoporeMap 2>/dev/null
_total_flagstat=0
for _bam in "$OUTPUT_DIR/pipeline_CT/07_map"/*/*/*.sort.bam; do
    [[ "$_bam" == *primary.sort.bam ]] || continue
    _mapped=$(samtools view -c -F 0x904 "$_bam" 2>/dev/null || echo 0)
    _total_flagstat=$((_total_flagstat + _mapped))
done
conda deactivate 2>/dev/null

_total_counted=$(awk -F'\t' 'NR>1 { sum += $5 } END { print sum+0 }' "$COUNT_DIR/gene_counts_all.tsv" 2>/dev/null || echo 0)
# With --min-frac 0.3, most reads should be counted. Allow 20% tolerance
# since some very short reads may not reach the 30% overlap threshold.
if [ "$_total_flagstat" -gt 0 ]; then
    check_range "total counted reads vs flagstat" "$_total_counted" "$_total_flagstat" "0.20"
fi

# 8d. BED format equivalence: convert BED → TSV via regions, then count
COUNT_BED_DIR="$OUTPUT_DIR/pipeline_CT_bed/11_count"
rm -rf "$OUTPUT_DIR/pipeline_CT_bed"
mkdir -p "$OUTPUT_DIR/pipeline_CT_bed"
ln -sf "$OUTPUT_DIR/pipeline_CT/07_map" "$OUTPUT_DIR/pipeline_CT_bed/07_map"
# Convert BED to regions TSV
if "$PIPELINE_DIR/L3Rseq" regions \
    --bed "$DATA_DIR/test_regions.bed" \
    --output "$OUTPUT_DIR/pipeline_CT_bed/regions_from_bed.tsv" \
    > "$OUTPUT_DIR/test8_bed_regions.log" 2>&1 && \
   "$PIPELINE_DIR/L3Rseq" count \
    --input "$OUTPUT_DIR/pipeline_CT_bed" \
    --outdir "$OUTPUT_DIR/pipeline_CT_bed" \
    --regions "$OUTPUT_DIR/pipeline_CT_bed/regions_from_bed.tsv" \
    --min-frac 0.3 \
    > "$OUTPUT_DIR/test8_bed_count.log" 2>&1; then
    _bed_total=$(awk -F'\t' 'NR>1 { sum += $5 } END { print sum+0 }' "$COUNT_BED_DIR/gene_counts_all.tsv" 2>/dev/null || echo 0)
    check_exact "BED count matches TSV count" "$_bed_total" "$_total_counted"
else
    fail "count with BED-derived regions failed (see test8_bed_count.log)"
fi

# 8e. Normalization (gene as its own housekeeping → ratio = 1.0)
rm -rf "$COUNT_DIR"
if "$PIPELINE_DIR/L3Rseq" count \
    --input "$OUTPUT_DIR/pipeline_CT" \
    --outdir "$OUTPUT_DIR/pipeline_CT" \
    --regions "$DATA_DIR/test_regions.tsv" \
    --housekeeping test_gene \
    --min-frac 0.3 \
    > "$OUTPUT_DIR/test8_norm.log" 2>&1; then
    pass "count with --housekeeping ran successfully"
else
    fail "count with --housekeeping failed (see test8_norm.log)"
fi

if [ -f "$COUNT_DIR/gene_counts_normalized.tsv" ]; then
    pass "gene_counts_normalized.tsv exists"
    # Gene-total ratio should be 1.000 (gene is its own housekeeping)
    _ratios=$(awk -F'\t' '$3 == "gene_total" { print $8 }' "$COUNT_DIR/gene_counts_normalized.tsv" 2>/dev/null)
    _all_one=1
    for _r in $_ratios; do
        if [ "$_r" != "1.000" ]; then _all_one=0; break; fi
    done
    if [ "$_all_one" -eq 1 ]; then
        pass "self-normalization ratios = 1.000"
    else
        fail "self-normalization ratios != 1.000 (got: $_ratios)"
    fi
else
    fail "gene_counts_normalized.tsv not created"
fi

# 8f. Splice-aware counting: intron region should exclude spliced reads
if [ -d "$OUTPUT_DIR/pipeline_splice/09_correct" ]; then
    SPLICE_COUNT_DIR="$OUTPUT_DIR/pipeline_splice/11_count"
    rm -rf "$SPLICE_COUNT_DIR"
    if "$PIPELINE_DIR/L3Rseq" count \
        --input "$OUTPUT_DIR/pipeline_splice" \
        --outdir "$OUTPUT_DIR/pipeline_splice" \
        --regions "$DATA_DIR/splice_regions.tsv" \
        --min-frac 0.50 \
        > "$OUTPUT_DIR/test8_splice.log" 2>&1; then
        pass "splice-aware count ran successfully"
    else
        fail "splice-aware count failed (see test8_splice.log)"
    fi
    if [ -f "$SPLICE_COUNT_DIR/gene_counts_all.tsv" ]; then
        _exon1=$(awk -F'\t' '$1=="exon1" { sum+=$3 } END { print sum+0 }' "$SPLICE_COUNT_DIR/gene_counts_all.tsv")
        _intron=$(awk -F'\t' '$1=="intron" { sum+=$3 } END { print sum+0 }' "$SPLICE_COUNT_DIR/gene_counts_all.tsv")
        if [ "$_intron" -lt "$_exon1" ]; then
            pass "splice counting: intron($_intron) < exon1($_exon1)"
        else
            fail "splice counting: intron($_intron) should be < exon1($_exon1)"
        fi
        # 15 spliced and 10 unspliced reads, and 2 of the 5 short ones cover half of exon 1
        check_exact "splice counting: region, total, pattern, reads with this pattern" \
            "$(awk -F'\t' 'NR>1 {print $1, $3, $4, $5}' "$SPLICE_COUNT_DIR/gene_counts_all.tsv" | LC_ALL=C sort | xargs)" \
            "exon1 27 301:200 15 exon1 27 none 12 exon2 25 301:200 15 exon2 25 none 10 intron 10 none 10"
    else
        fail "splice-aware count: no gene_counts_all.tsv"
    fi
else
    warn "splice-aware counting is not tested: it needs the results of test 4 (run all tests)"
fi

echo "  ⏱ Test 8: $(( SECONDS - T_START ))s"
echo ""
fi

# ---------------------------------------------------------------------------
# Dispatcher argument tests (always fast, no data processing)
# ---------------------------------------------------------------------------

if should_run dispatcher; then
T_START=$SECONDS
run_script "Dispatcher tests" bash "$SCRIPT_DIR/test_dispatcher.sh"
echo "  ⏱ Dispatcher: $(( SECONDS - T_START ))s"
echo ""
fi  # should_run dispatcher

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------

SUITE_ELAPSED=$(( SECONDS - SUITE_START ))
echo "========================================"
echo "Results: $PASS passed, $FAIL failed, $WARN warnings"
echo "Total time: ${SUITE_ELAPSED}s"
echo "========================================"

if [ "$FAIL" -gt 0 ] || [ "$PASS" -eq 0 ]; then
    echo "Some tests FAILED, or none ran. Check $OUTPUT_DIR/test*.log for details."
    exit 1
fi

echo "All tests passed."

# ---------------------------------------------------------------------------
# Optional: start IGV viewer after tests
# ---------------------------------------------------------------------------

if [ "$START_VIEWER" -eq 1 ]; then
    echo ""
    echo "Starting IGV viewer..."
    "$PIPELINE_DIR/L3Rseq" viewer --stop 2>/dev/null
    "$PIPELINE_DIR/L3Rseq" viewer --dir "$OUTPUT_DIR"
fi
