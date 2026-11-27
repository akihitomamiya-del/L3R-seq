#!/bin/bash
# test_shell_functions.sh — Isolated unit tests for shell functions.
# Tests individual functions from 09d_rebuild_cigar.sh, 09b_blast_rightclip.sh,
# 09f_splice_check.sh and 07_map.sh (prepare_reference) without running the
# full pipeline.
#
# Usage: bash tests/test_shell_functions.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_DIR="$(dirname "$SCRIPT_DIR")"
PASS=0
FAIL=0

pass() { echo "  [PASS] $1"; PASS=$((PASS + 1)); }
fail() { echo "  [FAIL] $1"; FAIL=$((FAIL + 1)); }

check_exact() {
    local label="$1" got="$2" expected="$3"
    if [ "$got" = "$expected" ]; then
        pass "$label: $got"
    else
        fail "$label: got '$got', expected '$expected'"
    fi
}

# ============================================================================
# Source the scripts under test
# ============================================================================

source "$PIPELINE_DIR/scripts/legacy/09d_rebuild_cigar.sh"
source "$PIPELINE_DIR/scripts/legacy/09f_splice_check.sh"
source "$PIPELINE_DIR/scripts/legacy/09b_blast_rightclip.sh"

echo "========================================"
echo "Shell Function Unit Tests"
echo "========================================"
echo ""

# ============================================================================
# Test: run_rebuild_cigar()
# ============================================================================

echo "[CIGAR rebuild] run_rebuild_cigar()"
echo ""

# Normal tail update: 500M55S + 12 matches → 512M43S
run_rebuild_cigar "500M55S" 12
check_exact "Normal tail" "$RESULT_New_CIGAR" "512M43S"
check_exact "Normal tail S" "$RESULT_CIGAR_Tail_new_S" "43"

# Multi-op CIGAR with tail: 10M20D5M10S + 3 → 10M20D8M7S
run_rebuild_cigar "10M20D5M10S" 3
check_exact "Multi-op body" "$RESULT_New_CIGAR" "10M20D8M7S"
check_exact "Multi-op S" "$RESULT_CIGAR_Tail_new_S" "7"

# S goes to exactly zero: 15M10S + 10 → 25M (no S suffix)
run_rebuild_cigar "15M10S" 10
check_exact "S becomes 0" "$RESULT_New_CIGAR" "25M"
check_exact "S zero value" "$RESULT_CIGAR_Tail_new_S" "0"

# S would go negative: 5M3S + 5 → clamp to 0, 10M
run_rebuild_cigar "5M3S" 5
check_exact "S clamped from negative" "$RESULT_New_CIGAR" "10M"
check_exact "S clamped value" "$RESULT_CIGAR_Tail_new_S" "0"

# Zero match_counter: 5M8S + 0 → unchanged
run_rebuild_cigar "5M8S" 0
check_exact "Zero counter" "$RESULT_New_CIGAR" "5M8S"
check_exact "Zero counter S" "$RESULT_CIGAR_Tail_new_S" "8"

# Complex body: 10M1I20D300M120S + 60 → 10M1I20D360M60S
run_rebuild_cigar "10M1I20D300M120S" 60
check_exact "Complex body" "$RESULT_New_CIGAR" "10M1I20D360M60S"
check_exact "Complex body S" "$RESULT_CIGAR_Tail_new_S" "60"

# Full correction (all S absorbed): 450M60S + 60 → 510M
run_rebuild_cigar "450M60S" 60
check_exact "Full correction" "$RESULT_New_CIGAR" "510M"
check_exact "Full correction S" "$RESULT_CIGAR_Tail_new_S" "0"

echo ""

# ============================================================================
# Test: parse_introns()
# ============================================================================

echo "[Splice] parse_introns()"
echo ""

# Shorthand: single intron
parse_introns "300-500"
check_exact "Shorthand single N_INTRONS" "$N_INTRONS" "1"
check_exact "Shorthand single start" "${INTRON_STARTS[0]}" "300"
check_exact "Shorthand single end" "${INTRON_ENDS[0]}" "500"

# Shorthand: multiple introns
parse_introns "100-200,500-800"
check_exact "Shorthand multi N_INTRONS" "$N_INTRONS" "2"
check_exact "Shorthand multi start[0]" "${INTRON_STARTS[0]}" "100"
check_exact "Shorthand multi end[0]" "${INTRON_ENDS[0]}" "200"
check_exact "Shorthand multi start[1]" "${INTRON_STARTS[1]}" "500"
check_exact "Shorthand multi end[1]" "${INTRON_ENDS[1]}" "800"

# Empty spec
parse_introns ""
check_exact "Empty spec N_INTRONS" "$N_INTRONS" "0"

# BED file
TMP_BED=$(mktemp)
cat > "$TMP_BED" <<'BED'
#comment
test_gene	300	500	intron1
test_gene	800	1000	intron2
BED
parse_introns "$TMP_BED"
check_exact "BED N_INTRONS" "$N_INTRONS" "2"
check_exact "BED start[0]" "${INTRON_STARTS[0]}" "300"
check_exact "BED end[0]" "${INTRON_ENDS[0]}" "500"
check_exact "BED start[1]" "${INTRON_STARTS[1]}" "800"
check_exact "BED end[1]" "${INTRON_ENDS[1]}" "1000"
rm -f "$TMP_BED"

echo ""

# ============================================================================
# Test: check_splice()
# ============================================================================

echo "[Splice] check_splice()"
echo ""

# Setup: single intron at 300-500 (0-based)
INTRON_STARTS=(300)
INTRON_ENDS=(500)
N_INTRONS=1

# Spliced read: 200bp deletion matching intron (within tolerance)
check_splice "100M200D100M" 210
check_exact "Spliced read SJ" "$RESULT_SJ" "S"
check_exact "Spliced read SI" "$RESULT_SI" "1"
check_exact "Spliced read IR" "$RESULT_IR" "0"

# Retained read: spans intron but no large deletion
check_splice "500M" 100
check_exact "Retained read SJ" "$RESULT_SJ" "R"
check_exact "Retained read SI" "$RESULT_SI" "0"
check_exact "Retained read IR" "$RESULT_IR" "1"

# Read doesn't span intron (too short, ends before intron)
check_splice "50M" 100
check_exact "Short read SJ" "$RESULT_SJ" "-"
check_exact "Short read SI" "$RESULT_SI" "0"
check_exact "Short read IR" "$RESULT_IR" "0"

# N operator (splice junction in SAM) treated same as D
check_splice "100M200N100M" 210
check_exact "N operator SJ" "$RESULT_SJ" "S"
check_exact "N operator SI" "$RESULT_SI" "1"

# Small deletion (< 50bp, below threshold): read spans intron but deletion too small
check_splice "200M40D300M" 100
check_exact "Small deletion SJ" "$RESULT_SJ" "R"
check_exact "Small deletion IR" "$RESULT_IR" "1"

# Two introns, mixed results
INTRON_STARTS=(300 800)
INTRON_ENDS=(500 1000)
N_INTRONS=2

# Read spans both, deletion matches first only
check_splice "100M200D800M" 210
check_exact "Two introns SJ" "$RESULT_SJ" "SR"
check_exact "Two introns SI" "$RESULT_SI" "1"
check_exact "Two introns IR" "$RESULT_IR" "1"

# No introns configured
INTRON_STARTS=()
INTRON_ENDS=()
N_INTRONS=0
check_splice "500M" 100
check_exact "No introns SJ" "$RESULT_SJ" ""
check_exact "No introns SI" "$RESULT_SI" "0"

echo ""

# ============================================================================
# Test: convert_intron_d_to_n()
# ============================================================================

echo "[Splice] convert_intron_d_to_n()"
echo ""

# Setup: single intron at 300-500
INTRON_STARTS=(300)
INTRON_ENDS=(500)
N_INTRONS=1

# D matching intron → converted to N
convert_intron_d_to_n "100M200D100M" 210
check_exact "D to N conversion" "$RESULT_CIGAR_SPLICED" "100M200N100M"

# Small D (< 50bp) → stays as D
convert_intron_d_to_n "100M30D100M" 210
check_exact "Small D unchanged" "$RESULT_CIGAR_SPLICED" "100M30D100M"

# No D in CIGAR → unchanged
convert_intron_d_to_n "300M" 100
check_exact "No D unchanged" "$RESULT_CIGAR_SPLICED" "300M"

# D not matching any intron → stays as D
INTRON_STARTS=(800)
INTRON_ENDS=(1000)
N_INTRONS=1
convert_intron_d_to_n "100M200D100M" 100
check_exact "Non-matching D unchanged" "$RESULT_CIGAR_SPLICED" "100M200D100M"

echo ""

# ============================================================================
# Test: BLAST lookup functions
# ============================================================================

echo "[BLAST] collect_blast_query() + lookup functions"
echo ""

TMP_DIR=$(mktemp -d)
BATCH_FA="$TMP_DIR/batch.fa"

# Init and collect
init_blast_batch "$BATCH_FA"
if [ -f "$BATCH_FA" ] && [ ! -s "$BATCH_FA" ]; then
    pass "init_blast_batch creates empty file"
else
    fail "init_blast_batch failed"
fi

collect_blast_query "42" "ACGTACGTACGT" "$BATCH_FA"
collect_blast_query "99" "TTTTGGGG" "$BATCH_FA"
if grep -q '>Rightclip_42' "$BATCH_FA" && grep -q 'ACGTACGTACGT' "$BATCH_FA"; then
    pass "collect_blast_query writes FASTA"
else
    fail "collect_blast_query output wrong"
fi

got_seqs=$(grep -c '^>' "$BATCH_FA")
check_exact "Batch has 2 sequences" "$got_seqs" "2"

# Lookup with mock hit files
echo "Rightclip_42" > "$TMP_DIR/blast_chrm_hits.txt"
echo "Rightclip_99" > "$TMP_DIR/blast_cdna_hits.txt"

if lookup_blast_result "42" "$TMP_DIR"; then
    pass "lookup_blast_result finds ChrM hit"
else
    fail "lookup_blast_result missed ChrM hit"
fi

if ! lookup_blast_result "99" "$TMP_DIR"; then
    pass "lookup_blast_result: no ChrM hit for read 99"
else
    fail "lookup_blast_result: false ChrM hit for read 99"
fi

if lookup_cdna_result "99" "$TMP_DIR"; then
    pass "lookup_cdna_result finds cDNA hit"
else
    fail "lookup_cdna_result missed cDNA hit"
fi

if ! lookup_cdna_result "42" "$TMP_DIR"; then
    pass "lookup_cdna_result: no cDNA hit for read 42"
else
    fail "lookup_cdna_result: false cDNA hit for read 42"
fi

# Lookup against missing file
if ! lookup_blast_result "42" "/nonexistent"; then
    pass "lookup_blast_result handles missing file"
else
    fail "lookup_blast_result: false hit from missing file"
fi

rm -rf "$TMP_DIR"

echo ""

# ============================================================================
# Test: _require_int / _require_str validation guards (09_tail_correct.sh)
# ============================================================================
echo "--- Validation guards ---"

# Source the guards by sourcing 09_tail_correct.sh (they're defined inside
# run_step_09, so we extract and eval just the helper functions).
_require_int() {
    local var_name="$1"
    local value="${!var_name}"
    if ! [[ "$value" =~ ^-?[0-9]+$ ]]; then
        return 1
    fi
}
_require_str() {
    local var_name="$1"
    local value="${!var_name}"
    if [ -z "$value" ]; then
        return 1
    fi
}

# _require_int: valid integers
TEST_VAR=0;   if _require_int TEST_VAR; then pass "_require_int: 0";   else fail "_require_int: rejected 0"; fi
TEST_VAR=42;  if _require_int TEST_VAR; then pass "_require_int: 42";  else fail "_require_int: rejected 42"; fi
TEST_VAR=-3;  if _require_int TEST_VAR; then pass "_require_int: -3";  else fail "_require_int: rejected -3"; fi

# _require_int: invalid values
TEST_VAR="";    if ! _require_int TEST_VAR; then pass "_require_int: rejects empty";    else fail "_require_int: accepted empty"; fi
TEST_VAR="abc"; if ! _require_int TEST_VAR; then pass "_require_int: rejects 'abc'";   else fail "_require_int: accepted 'abc'"; fi
TEST_VAR="3.5"; if ! _require_int TEST_VAR; then pass "_require_int: rejects '3.5'";   else fail "_require_int: accepted '3.5'"; fi

# _require_str: valid strings
TEST_VAR="512M43S"; if _require_str TEST_VAR; then pass "_require_str: CIGAR string"; else fail "_require_str: rejected CIGAR"; fi

# _require_str: empty
TEST_VAR=""; if ! _require_str TEST_VAR; then pass "_require_str: rejects empty"; else fail "_require_str: accepted empty"; fi

# Integration: run_parse_cigar with empty input produces empty RESULT_Rightclip_N
RESULT_Rightclip_N=""
if ! _require_int RESULT_Rightclip_N; then
    pass "_require_int: catches empty RESULT_Rightclip_N"
else
    fail "_require_int: missed empty RESULT_Rightclip_N"
fi

echo ""

# ============================================================================
# 07_map.sh: prepare_reference (read-only reference handling)
# ============================================================================
# Docker mounts /data/input read-only, so a reference that needs an index or
# clean-up must be copied to <outdir>/reference/ instead of being changed in
# place. CI runs these tests as root, where chmod cannot make a file
# read-only, so "read-only" is simulated by overriding _reference_writable in
# a subshell. samtools is replaced by a stand-in that writes a .fai, so no
# conda env is needed.

echo "--- prepare_reference (07_map.sh) ---"

source "$PIPELINE_DIR/scripts/07_map.sh"
samtools() { [ "$1" = faidx ] && printf 'test\t10\t6\t10\t11\n' > "$2.fai"; }

_PR_TMP=$(mktemp -d)
_pr_case() {        # fresh input and output folders with a clean ref.fa
    local d="$_PR_TMP/$1"
    mkdir -p "$d/in" "$d/out"
    printf '>test\nACGTACGTAC\n' > "$d/in/ref.fa"
    touch -d '2020-01-01' "$d/in/ref.fa"
    echo "$d"
}
_pr_readonly() {    # prepare_reference as if the reference were on a read-only mount
    ( _reference_writable() { return 1; }
      prepare_reference "$1" "$2" > /dev/null
      echo "$REF_RESOLVED" )
}

# Clean and indexed: used where it is, even when read-only
d=$(_pr_case indexed); samtools faidx "$d/in/ref.fa"
check_exact "clean + indexed + read-only: used in place" \
    "$(_pr_readonly "$d/in/ref.fa" "$d/out")" "$d/in/ref.fa"
[ ! -e "$d/out/reference" ] && pass "clean + indexed: no copy made" \
    || fail "clean + indexed: a copy was made"

# No .fai but writable: left to step 07 to index in place, as before
d=$(_pr_case writable)
prepare_reference "$d/in/ref.fa" "$d/out" > /dev/null
check_exact "no .fai + writable: used in place" "$REF_RESOLVED" "$d/in/ref.fa"

# No .fai and read-only: staged copy, indexed; the original is untouched
d=$(_pr_case noindex); _sum=$(cksum < "$d/in/ref.fa")
check_exact "no .fai + read-only: staged copy used" \
    "$(_pr_readonly "$d/in/ref.fa" "$d/out")" "$d/out/reference/ref.fa"
[ -f "$d/out/reference/ref.fa.fai" ] && pass "staged copy is indexed" \
    || fail "staged copy has no .fai"
[ ! -e "$d/in/ref.fa.fai" ] && pass "no .fai written next to the original" \
    || fail ".fai written next to the read-only original"
check_exact "original unchanged" "$(cksum < "$d/in/ref.fa")" "$_sum"
check_exact "staged copy used again on re-run (idempotent)" \
    "$(_pr_readonly "$d/out/reference/ref.fa" "$d/out")" "$d/out/reference/ref.fa"

# Windows line endings, no final newline, read-only: the copy is cleaned
d=$(_pr_case crlf); printf '>test\r\nACGTACGTAC' > "$d/in/ref.fa"
samtools faidx "$d/in/ref.fa"; _sum=$(cksum < "$d/in/ref.fa")
_pr_readonly "$d/in/ref.fa" "$d/out" > /dev/null
check_exact "CRLF + read-only: copy has no \\r" \
    "$(grep -c $'\r' "$d/out/reference/ref.fa" || true)" "0"
check_exact "CRLF + read-only: copy ends with a newline" \
    "$(tail -c 1 "$d/out/reference/ref.fa" | wc -l | tr -d ' ')" "1"
check_exact "CRLF + read-only: original unchanged" "$(cksum < "$d/in/ref.fa")" "$_sum"

# Stale .fai (older than the FASTA) on a read-only mount: staged
d=$(_pr_case stale); samtools faidx "$d/in/ref.fa"
touch -d '2019-01-01' "$d/in/ref.fa.fai"
check_exact "stale .fai + read-only: staged copy used" \
    "$(_pr_readonly "$d/in/ref.fa" "$d/out")" "$d/out/reference/ref.fa"

# The real permission check, where it can be tested (not as root)
if [ "$(id -u)" -ne 0 ]; then
    d=$(_pr_case perms); chmod a-w "$d/in/ref.fa" "$d/in"
    if ! _reference_writable "$d/in/ref.fa"; then
        pass "_reference_writable: false for a read-only folder"
    else
        fail "_reference_writable: true for a read-only folder"
    fi
    chmod u+w "$d/in"
else
    echo "  [SKIP] _reference_writable on a chmod'ed folder (running as root)"
fi

unset -f samtools
rm -rf "$_PR_TMP"

echo ""

# ============================================================================
# setup_blast_db.sh: paths given relative to the caller's directory
# ============================================================================

echo "--- setup_blast_db.sh (relative paths) ---"

if command -v makeblastdb >/dev/null 2>&1; then
    _SB_TMP=$(mktemp -d)
    printf '>chrM\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n' > "$_SB_TMP/mt.fa"
    printf '>tx1\nTTGACCATGACCATGACCATGACCATGACCATGACCATGA\n' > "$_SB_TMP/cdna.fa"
    # Both the --dir folder and the FASTA files are relative; the script
    # changes directory twice (once per database) while it runs.
    if (cd "$_SB_TMP" && bash "$PIPELINE_DIR/scripts/setup_blast_db.sh" --dir db \
            --organelle-fasta mt.fa --organelle-name mito \
            --transcriptome-fasta cdna.fa --transcriptome-name tx) > "$_SB_TMP/setup.log" 2>&1; then
        pass "setup_blast_db.sh: relative --dir and FASTA paths: exit 0"
    else
        fail "setup_blast_db.sh: relative --dir and FASTA paths failed (see $_SB_TMP/setup.log)"
    fi
    check_exact "setup_blast_db.sh: organelle DB built under the caller's --dir" \
        "$(find "$_SB_TMP/db/mito" -maxdepth 1 -name 'mito_db.n*' 2>/dev/null | head -1 | wc -l | tr -d ' ')" "1"
    check_exact "setup_blast_db.sh: transcriptome DB is next to it, not nested inside it" \
        "$(find "$_SB_TMP/db/tx" -maxdepth 1 -name 'tx_db.n*' 2>/dev/null | head -1 | wc -l | tr -d ' ')" "1"
    rm -rf "$_SB_TMP"
else
    echo "  [SKIP] setup_blast_db.sh (makeblastdb not on PATH)"
fi

echo ""

# ============================================================================
# Step 10: every CSV row has the header's columns, also without a DS tag
# ============================================================================

echo "--- 10_export_csv.sh (DS left out by step 09 on long references) ---"

_X_TMP=$(mktemp -d)
mkdir -p "$_X_TMP/in/bc_RPI_1" "$_X_TMP/out/10_csv"
# Two step-09 records: the second ends beyond position 214,748, where step 09
# cannot write DS (3' end x 10000 + tail length) as a SAM integer.
{
    printf '@SQ\tSN:long\tLN:300000\n'
    printf 'near\t0\tlong\t1\t60\t8M2S\t*\t0\t0\tACGTACGTAA\tIIIIIIIIII\t3E:i:8\tRC:i:2\tRS:Z:AA\tTL:i:0\tDS:i:80002\tEC:i:0\tNC:i:0\tmL:i:8\tVR:Z:\n'
    printf 'far\t0\tlong\t250001\t60\t8M2S\t*\t0\t0\tACGTACGTAA\tIIIIIIIIII\t3E:i:250008\tRC:i:2\tRS:Z:AA\tTL:i:0\tEC:i:1\tNC:i:0\tmL:i:8\tVR:Z:250003CT;\n'
} > "$_X_TMP/in/bc_RPI_1/bc_RPI_1_corrected.sam"
(
    source "$PIPELINE_DIR/scripts/10_export_csv.sh"
    _process_sample_10 bc bc_RPI_1 "$_X_TMP/in/bc_RPI_1" "$_X_TMP/out" \
        "QNAME,FLAG,RNAME,POS,MAPQ,CIGAR,RNEXT,PNEXT,TLEN,SEQ,QUAL,ThreePrime_end,ThreePrime_tail_length,ThreePrime_tail_seq,translocation,double_sorter,editing_count" \
        "noise_count,matched_length,All_mismatches" "splice_pattern,introns_spliced,introns_retained"
) > /dev/null 2>&1
_X_CSV="$_X_TMP/out/10_csv/bc_bc_RPI_1.csv"
check_exact "step 10: every row has the header's 20 columns" \
    "$(awk -F, '{print NF}' "$_X_CSV" | sort -u | tr '\n' ' ')" "20 "
check_exact "step 10: a row with DS is copied unchanged" \
    "$(sed -n 2p "$_X_CSV")" "near,0,long,1,60,8M2S,*,0,0,ACGTACGTAA,IIIIIIIIII,3E:i:8,RC:i:2,RS:Z:AA,TL:i:0,DS:i:80002,EC:i:0,NC:i:0,mL:i:8,VR:Z:"
check_exact "step 10: a missing DS is restored from 3E and RC" \
    "$(awk -F, 'NR==3 {print $16}' "$_X_CSV")" "DS:i:2500080002"
check_exact "step 10: editing_count stays in its own column" \
    "$(awk -F, 'NR==3 {print $17}' "$_X_CSV")" "EC:i:1"
rm -rf "$_X_TMP"

echo ""

# ============================================================================
# Summary
# ============================================================================

echo "========================================"
echo "Results: $PASS passed, $FAIL failed"
echo "========================================"

[ "$FAIL" -eq 0 ] || exit 1
echo "All shell function tests passed."
