#!/bin/bash
# test_shell_functions.sh — Isolated unit tests for shell functions, without
# running the full pipeline: 07_map.sh (prepare_reference), setup_blast_db.sh
# (relative paths), 10_export_csv.sh (CSV columns) and 08_variants.sh (LoFreq
# messages).
# The CIGAR, splice and BLAST helpers of step 09 are Python now and are tested
# by tests/python/ (test_cigar, test_splice, test_blast, test_walk,
# test_variants, test_tail_correct*).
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

echo "========================================"
echo "Shell Function Unit Tests"
echo "========================================"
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

# The real permission check. Root can write everywhere, so root asks as the user "nobody".
d=$(_pr_case perms); chmod a+x "$_PR_TMP" "$d"; chmod a+rw "$d/in/ref.fa"; chmod a+rwx "$d/in"
as_user=(); [ "$(id -u)" -ne 0 ] || as_user=(setpriv --reuid=65534 --regid=65534 --clear-groups)
_writable() {
    "${as_user[@]}" bash -c 'source "$1"; _reference_writable "$2" && echo yes || echo no' _ \
        "$PIPELINE_DIR/scripts/07_map.sh" "$d/in/ref.fa"
}
check_exact "_reference_writable: in a folder open to all" "$(_writable)" "yes"
chmod a-w "$d/in/ref.fa" "$d/in"
check_exact "_reference_writable: in a read-only folder" "$(_writable)" "no"
chmod u+w "$d/in"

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
mkdir -p "$_X_TMP/in/bc/bc_RPI_1"
# Two step-09 records: the second ends beyond position 214,748, where step 09
# cannot write DS (3' end x 10000 + tail length) as a SAM integer.
{
    printf '@SQ\tSN:long\tLN:300000\n'
    printf 'near\t0\tlong\t1\t60\t8M2S\t*\t0\t0\tACGTACGTAA\tIIIIIIIIII\t3E:i:8\tRC:i:2\tRS:Z:AA\tTL:i:0\tDS:i:80002\tEC:i:0\tNC:i:0\tmL:i:8\tVR:Z:\n'
    printf 'far\t0\tlong\t250001\t60\t8M2S\t*\t0\t0\tACGTACGTAA\tIIIIIIIIII\t3E:i:250008\tRC:i:2\tRS:Z:AA\tTL:i:0\tEC:i:1\tNC:i:0\tmL:i:8\tVR:Z:250003CT;\n'
} > "$_X_TMP/in/bc/bc_RPI_1/bc_RPI_1_corrected.sam"
(
    export L3RSEQ_UNCHECKED_INPUT=1   # no record of step 09
    source "$PIPELINE_DIR/scripts/10_export_csv.sh"
    run_step_10 "$_X_TMP/in" "$_X_TMP/out"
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
# lib.sh iterate_samples: a failed sample is recorded, not dropped
# ============================================================================

echo "--- lib.sh iterate_samples (failed samples) ---"

_i_units="bc1/bc1_RPI_1 bc1/bc1_RPI_2 bc2/bc2_RPI_1"   # as begin_step sets them
# The callback fails in its first command for bc1_RPI_2 and must stop there.
# (Plain assignments between `set +e` and `set -e`: on the left of `&&` or
# `||` the subshell itself would run with `set -e` ignored.)
set +e
_i_out=$(
    set -euo pipefail
    source "$PIPELINE_DIR/scripts/lib.sh"
    _cb() {
        [ "$2" != "bc1_RPI_2" ]
        echo "done:$2"
    }
    _cb_on_failure() { echo "cleanup:$2"; }
    L3R_UNITS=($_i_units)
    iterate_samples in _cb
    echo "failed:${L3R_FAILED_SAMPLES[*]}"
    report_failed_samples 07 2>/dev/null
    echo "not reached"
)
_i_rc=$?
set -e
check_exact "iterate_samples: the callback stops at its failed command; others run" \
    "$(echo "$_i_out" | grep '^done:' | tr '\n' ' ')" "done:bc1_RPI_1 done:bc2_RPI_1 "
check_exact "iterate_samples: the failure hook runs for the failed sample only" \
    "$(echo "$_i_out" | grep '^cleanup:' | tr '\n' ' ')" "cleanup:bc1_RPI_2 "
check_exact "iterate_samples: failed samples are listed" \
    "$(echo "$_i_out" | grep '^failed:')" "failed:bc1/bc1_RPI_2"
check_exact "report_failed_samples: ends the step with status 1" \
    "$_i_rc $(echo "$_i_out" | grep -c 'not reached' || true)" "1 0"
# No failure: status 0, and a skipped sample (return 0) is not a failure.
set +e
_i_out=$(
    set -euo pipefail
    source "$PIPELINE_DIR/scripts/lib.sh"
    _cb() { [ "$2" = "bc1_RPI_2" ] && return 0; echo "done:$2"; }
    L3R_UNITS=($_i_units)
    iterate_samples in _cb
    report_failed_samples 07
    echo "reached"
)
_i_rc=$?
set -e
check_exact "iterate_samples: no failure, status 0" "$_i_rc $(echo "$_i_out" | grep -c 'reached' || true)" "0 1"
# Inside `||` bash ignores `set -e` in the callback, so failures could not be
# seen: iterate_samples refuses to run there.
_i_out=$(
    set -euo pipefail
    source "$PIPELINE_DIR/scripts/lib.sh"
    _cb() { false; echo "done:$2"; }
    L3R_UNITS=($_i_units)
    iterate_samples in _cb 2>/dev/null || echo "refused:$?"
)
check_exact "iterate_samples: refuses to run inside ||" "$_i_out" "refused:2"

echo ""

# ============================================================================
# 08_variants.sh: LoFreq messages must not be held in a shell variable
# ============================================================================
# Consensus reads have no base qualities, so LoFreq prints one "Base quality
# above allowed maximum" warning per base: gigabytes for a sample of about
# 25,000 molecules. v1.2.3 and v1.2.4 captured these messages in a variable,
# and bash stops for good once such a text passes 2 GB (the step never ended).
# lofreq and bcftools are replaced by stand-ins, so no conda env is needed;
# the stand-in lofreq writes FAKE_LOFREQ_LINES warnings (87 bytes each) to
# stderr.

echo "--- LoFreq messages (08_variants.sh) ---"

_L_TMP=$(mktemp -d)
mkdir -p "$_L_TMP/bin" "$_L_TMP/in/bc1/bc1_RPI_1"
: > "$_L_TMP/in/bc1/bc1_RPI_1/bc1_RPI_1_primary.sort.bam"
printf '>ref\nACGT\n' > "$_L_TMP/ref.fa"
cat > "$_L_TMP/bin/lofreq" <<'FAKE'
#!/bin/bash
out=""
while [ $# -gt 0 ]; do [ "$1" = "-o" ] && out="$2"; shift; done
yes 'WARNING(lofreq_call.c|mpileup): Base quality above allowed maximum detected (255 > 93)' \
    | head -n "${FAKE_LOFREQ_LINES:-0}" >&2
echo "the last message of lofreq" >&2
printf '##fileformat=VCFv4.0\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nref\t10\t.\tC\tT\t100\tPASS\tAF=0.5\n' > "$out"
exit "${FAKE_LOFREQ_RC:-0}"
FAKE
cat > "$_L_TMP/bin/bcftools" <<'FAKE'
#!/bin/bash
grep -v '^#' "${@: -1}"
FAKE
chmod +x "$_L_TMP/bin/lofreq" "$_L_TMP/bin/bcftools"

# _run08 LINES STATUS: one sample through run_step_08; sets _l_rc.
# With the v1.2.4 code the first call below never returns (status 124 here).
_run08() {
    rm -rf "$_L_TMP/out"
    set +e
    PATH="$_L_TMP/bin:$PATH" FAKE_LOFREQ_LINES="$1" FAKE_LOFREQ_RC="$2" \
        timeout "${L3R_TEST_STEP08_TIMEOUT:-300}" bash -c '
            set -euo pipefail
            export L3RSEQ_UNCHECKED_INPUT=1
            _summary_append() { :; }
            source "$1/scripts/08_variants.sh"
            run_step_08 "$2/in" "$2/out" "$2/ref.fa" 0.01 CT
        ' _ "$PIPELINE_DIR" "$_L_TMP" > "$_L_TMP/stdout" 2> "$_L_TMP/stderr"
    _l_rc=$?
    set -e
}
_l_dir="$_L_TMP/out/08_variants/bc1/bc1_RPI_1"

_run08 26000000 0
check_exact "step 08: 2.3 GB of LoFreq warnings, the sample finishes" \
    "$_l_rc $(cat "$_l_dir/observed_variants.txt" 2>/dev/null || true)" "0 10CT"
check_exact "step 08: no message shown and no message file left after success" \
    "$(wc -l < "$_L_TMP/stderr") $(find "$_l_dir" -name 'lofreq.stderr*' | wc -l)" "0 0"

_run08 10000 1
check_exact "step 08: a failing lofreq fails the sample" "$_l_rc" "1"
check_exact "step 08: its last message is shown, the quality warnings are not" \
    "$(grep -c 'lofreq: the last message of lofreq' "$_L_TMP/stderr" || true) $(grep -c 'Base quality' "$_L_TMP/stderr" || true)" "1 0"
check_exact "step 08: no message file left after a failure" \
    "$(find "$_l_dir" -name 'lofreq.stderr*' | wc -l)" "0"
rm -rf "$_L_TMP"

echo ""

# ============================================================================
# Summary
# ============================================================================

echo "========================================"
echo "Results: $PASS passed, $FAIL failed"
echo "========================================"

[ "$FAIL" -eq 0 ] || exit 1
echo "All shell function tests passed."
