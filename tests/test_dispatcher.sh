#!/bin/bash
# test_dispatcher.sh — Tests for L3Rseq dispatcher argument parsing.
# Validates help, version, subcommand routing, and error handling
# without running any actual data processing.
#
# Usage: bash tests/test_dispatcher.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
L3RSEQ="$SCRIPT_DIR/../L3Rseq"
PASS=0
FAIL=0

pass() { echo "  [PASS] $1"; PASS=$((PASS + 1)); }
fail() { echo "  [FAIL] $1"; FAIL=$((FAIL + 1)); }

echo "[Dispatcher Tests] Argument parsing and error handling"
echo ""

# ---------------------------------------------------------------------------
# Success cases: --help, --version
# ---------------------------------------------------------------------------
echo "--- Help & version ---"

if "$L3RSEQ" --help >/dev/null 2>&1; then
    pass "--help exits 0"
else
    fail "--help exits 0"
fi

if "$L3RSEQ" -h >/dev/null 2>&1; then
    pass "-h exits 0"
else
    fail "-h exits 0"
fi

_ver=$("$L3RSEQ" --version 2>&1)
if echo "$_ver" | grep -qE '^L3Rseq [0-9]+\.[0-9]+\.[0-9]+'; then
    pass "--version format: $_ver"
else
    fail "--version format: got '$_ver'"
fi

if "$L3RSEQ" -v 2>&1 | grep -qE '^L3Rseq [0-9]+'; then
    pass "-v shorthand works"
else
    fail "-v shorthand works"
fi

# ---------------------------------------------------------------------------
# Success cases: subcommand --help
# ---------------------------------------------------------------------------
echo ""
echo "--- Subcommand help ---"

for cmd in concat trim demux map variants correct export regions count run; do
    if "$L3RSEQ" "$cmd" --help >/dev/null 2>&1; then
        pass "$cmd --help exits 0"
    else
        fail "$cmd --help exits 0"
    fi
done

# ---------------------------------------------------------------------------
# Failure cases: unknown subcommand
# ---------------------------------------------------------------------------
echo ""
echo "--- Error handling ---"

_unknown_out=$("$L3RSEQ" unknown-cmd 2>&1 || true)
_unknown_rc=$("$L3RSEQ" unknown-cmd >/dev/null 2>&1 && echo 0 || echo 1)
if [ "$_unknown_rc" = "1" ]; then
    pass "unknown subcommand exits non-zero"
else
    fail "unknown subcommand exits non-zero"
fi

if echo "$_unknown_out" | grep -q 'Unknown subcommand'; then
    pass "unknown subcommand shows error message"
else
    fail "unknown subcommand shows error message (got: $_unknown_out)"
fi

# ---------------------------------------------------------------------------
# Failure cases: missing required arguments
# ---------------------------------------------------------------------------
echo ""
echo "--- Restart inputs ---"
_restart=$(mktemp -d)
mkdir -p "$_restart"/{a,b,out}
ln -s "$_restart/a" "$_restart/out/03_demux"
if "$L3RSEQ" run --input "$SCRIPT_DIR/data/demux" --outdir "$_restart/out" --start-at 4 --stop-at 4 >"$_restart/log" 2>&1 ||
    ! grep -q 'is there already and is not' "$_restart/log"; then
    fail "A different prior input link must prevent restart"
else
    pass "Rejects a conflicting input link"
fi
if "$L3RSEQ" run --input "$_restart/b" --outdir "$_restart/out" --start-at 3 --stop-at 3 \
    --rpi-fasta "$SCRIPT_DIR/../resources/rpi_barcodes/RPI_Barcode_20nt.fasta" >"$_restart/log" 2>&1 ||
    ! grep -q 'Refusing to write through the link' "$_restart/log"; then
    fail "Restart must protect linked data from writes"
else
    pass "Protects linked sources from writes on restart"
fi
rm -rf "$_restart"

echo "--- Missing arguments ---"

# run without --input/--outdir
if ! "$L3RSEQ" run --input /nonexistent --outdir "${TMPDIR:-/tmp}/l3rseq_test_$$" 2>/dev/null; then
    pass "run with missing input dir exits non-zero"
else
    fail "run with missing input dir exits non-zero"
    rm -rf "${TMPDIR:-/tmp}/l3rseq_test_$$"
fi

# concat without --input
if ! "$L3RSEQ" concat 2>/dev/null; then
    pass "concat without --input exits non-zero"
else
    fail "concat without --input exits non-zero"
fi

# map without --ref
if ! "$L3RSEQ" map --input "${TMPDIR:-/tmp}" --outdir "${TMPDIR:-/tmp}" 2>/dev/null; then
    pass "map without --ref exits non-zero"
else
    fail "map without --ref exits non-zero"
fi

# ---------------------------------------------------------------------------
# Failure cases: --ref requires a value
# ---------------------------------------------------------------------------
if ! "$L3RSEQ" run --ref 2>/dev/null; then
    pass "--ref without value exits non-zero"
else
    fail "--ref without value exits non-zero"
fi

# ---------------------------------------------------------------------------
# Failure cases: unknown option in subcommand
# ---------------------------------------------------------------------------
if ! "$L3RSEQ" concat --bogus-flag 2>/dev/null; then
    pass "unknown option in subcommand exits non-zero"
else
    fail "unknown option in subcommand exits non-zero"
fi

# ---------------------------------------------------------------------------
# run: inputs of later steps are checked before the first step starts
# ---------------------------------------------------------------------------
echo ""
echo "--- run: up-front checks ---"

_REPO="$SCRIPT_DIR/.."
_PF_TMP=$(mktemp -d)
mkdir -p "$_PF_TMP/in/barcode01"

# <label> <text expected in the error> <run arguments...>
# The run must fail with that message and must not have started (no output
# folder, so steps 1-2 did not run first as they did up to v1.2.1).
_pf_n=0
_pf_check() {
    local label="$1" want="$2"; shift 2
    _pf_n=$((_pf_n + 1))
    local out="$_PF_TMP/out_$_pf_n" msg rc=0
    msg=$("$L3RSEQ" run --input "$_PF_TMP/in" --outdir "$out" "$@" 2>&1) || rc=$?
    if [ "$rc" -eq 0 ]; then
        fail "$label: exit 0"
    elif ! grep -qF -- "$want" <<<"$msg"; then
        fail "$label: message was '$(head -1 <<<"$msg")'"
    elif [ -e "$out" ]; then
        fail "$label: the run had already started (output folder exists)"
    else
        pass "$label"
    fi
}

_RPI="$_REPO/resources/rpi_barcodes/RPI_Barcode_20nt.fasta"
_REF="$_REPO/resources/references/test_gene.fasta"
_pf_check "steps 1-10 without --rpi-fasta stop before step 1" \
    "--rpi-fasta is required for step 3" --ref "$_REF"
_pf_check "a missing --rpi-fasta file stops the run before step 1" \
    "--rpi-fasta file not found" --rpi-fasta "$_PF_TMP/none.fasta" --ref "$_REF"
_pf_check "steps 1-10 without --ref stop before step 1" \
    "--ref is required for step 7" --rpi-fasta "$_RPI"
_pf_check "a missing --ref file stops the run before step 1" \
    "--ref file not found" --rpi-fasta "$_RPI" --ref "$_PF_TMP/none.fa"
_pf_check "umic-seq without --probe stops before step 1" \
    "--probe is required for step 4" --rpi-fasta "$_RPI" --ref "$_REF" --method umic-seq
_pf_check "--prefilter without --ref is reported" \
    "--ref is required for --prefilter" --rpi-fasta "$_RPI" --prefilter --stop-at 4
_pf_check "--start-at must be a number" \
    "must be step numbers" --start-at four
_pf_check "--start-at after --stop-at is an error" \
    "is after --stop-at" --start-at 7 --stop-at 4
_pf_check "an intron that ends before it begins stops the run" \
    "has start >= end" --rpi-fasta "$_RPI" --ref "$_REF" --introns 500-300
_pf_check "introns that are no positions and no BED or GFF file stop the run" \
    "is not a valid format" --rpi-fasta "$_RPI" --ref "$_REF" --introns introns.xls
_pf_check "an unknown option stops the run" \
    "Unknown option: --patern" --rpi-fasta "$_RPI" --ref "$_REF" --patern CT
printf 'pattern: [CT\n' > "$_PF_TMP/broken.yaml"
_pf_check "a config file that cannot be read stops the run" \
    "broken.yaml could not be read" --config-file "$_PF_TMP/broken.yaml" --rpi-fasta "$_RPI" --ref "$_REF"

# Steps 1-2 need none of these files.
if "$L3RSEQ" run --input "$_PF_TMP/in" --outdir "$_PF_TMP/out_ok" --stop-at 2 >/dev/null 2>&1 \
    || [ -d "$_PF_TMP/out_ok" ]; then
    pass "steps 1-2 start without --rpi-fasta, --ref or --probe"
else
    fail "steps 1-2 were stopped by a check that only later steps need"
fi
rm -rf "$_PF_TMP"

if "$L3RSEQ" run --help 2>&1 | grep -q -- '--introns'; then
    pass "run --help lists --introns"
else
    fail "run --help lists --introns"
fi

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
echo ""
echo "========================================"
echo "Dispatcher tests: $PASS passed, $FAIL failed"
echo "========================================"

[ "$FAIL" -eq 0 ] || exit 1
