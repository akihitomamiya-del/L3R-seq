#!/bin/bash
# diff_step10.sh — step 10 of v1.2.3 (awk + Python text inside bash) against
# the Python module src/l3rseq/export_csv.py: the CSV and the quality report
# of every sample must be byte-identical.
#
# The old implementation is taken from git (tag v1.2.3), so this script keeps
# working after the old code has left the tree.
#
# Usage:
#   bash tests/benchmarks/diff_step10.sh                 # test fixtures
#   bash tests/benchmarks/diff_step10.sh <dir> [<dir>...]
#
# <dir> is a 09_correct folder (<dir>/<barcode>/<sample>/<sample>_corrected.sam)
# or a run folder that contains one. Without arguments every
# tests/output/*/09_correct is used (run `bash tests/run_tests.sh` first).
#
# Environment: JOBS (parallel samples, default 8), OLD_REF (git ref of the old
# implementation, default v1.2.3), KEEP=1 (keep the work folder).
#
# Exit status: 0 all identical, 1 a difference or a failed export, 2 usage.

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PY="/opt/miniforge/envs/l3rseq_py/bin/python"
[ -x "$PY" ] || PY="$(command -v python3)"
JOBS="${JOBS:-8}"
OLD_REF="${OLD_REF:-v1.2.3}"

dirs=("$@")
if [ ${#dirs[@]} -eq 0 ]; then
    for d in "$REPO_ROOT"/tests/output/*/09_correct; do
        [ -d "$d" ] && dirs+=("$d")
    done
fi
if [ ${#dirs[@]} -eq 0 ]; then
    echo "ERROR: no 09_correct folder given or found under tests/output/" >&2
    exit 2
fi

WORK="$(mktemp -d "${TMPDIR:-/tmp}/diff_step10.XXXXXX")"
if [ "${KEEP:-0}" != "1" ]; then
    trap 'rm -rf "$WORK"' EXIT
fi

# Old implementation, as released.
mkdir -p "$WORK/old_scripts"
git -C "$REPO_ROOT" show "$OLD_REF:scripts/10_export_csv.sh" > "$WORK/old_scripts/10_export_csv.sh"
git -C "$REPO_ROOT" show "$OLD_REF:scripts/lib.sh" > "$WORK/old_scripts/lib.sh"

# One line per sample: <index>\t<barcode>\t<sample>\t<sample dir>
: > "$WORK/samples.tsv"
n=0
for d in "${dirs[@]}"; do
    [ -d "$d/09_correct" ] && d="$d/09_correct"
    for sam in "$d"/*/*/*_corrected.sam; do
        [ -f "$sam" ] || continue
        sdir="$(dirname "$sam")"
        n=$((n + 1))
        printf '%s\t%s\t%s\t%s\n' "$n" "$(basename "$(dirname "$sdir")")" "$(basename "$sdir")" "$sdir" \
            >> "$WORK/samples.tsv"
    done
done
if [ "$n" -eq 0 ]; then
    echo "ERROR: no *_corrected.sam found in: ${dirs[*]}" >&2
    exit 2
fi

echo "=== step 10: $OLD_REF (bash) against src/l3rseq/export_csv.py ==="
echo "  samples: $n    jobs: $JOBS    work folder: $WORK"

one_sample() {
    local idx="$1" bname="$2" rpi="$3" sdir="$4"
    local out="$WORK/out/$idx"
    mkdir -p "$out/old/10_csv" "$out/new/10_csv"
    local status="same"

    # Old: its own python3 is the first one on PATH.
    if ! PATH="$(dirname "$PY"):$PATH" bash -c '
            set -euo pipefail
            source "$1/10_export_csv.sh"
            _process_sample_10 "$2" "$3" "$4" "$5" \
                "QNAME,FLAG,RNAME,POS,MAPQ,CIGAR,RNEXT,PNEXT,TLEN,SEQ,QUAL,ThreePrime_end,ThreePrime_tail_length,ThreePrime_tail_seq,translocation,double_sorter,editing_count" \
                "noise_count,matched_length,All_mismatches" \
                "splice_pattern,introns_spliced,introns_retained"
        ' _ "$WORK/old_scripts" "$bname" "$rpi" "$sdir" "$out/old" > "$out/old.log" 2>&1; then
        status="OLD-FAILED"
    elif grep -q 'Quality report generation failed' "$out/old.log"; then
        status="OLD-REPORT-FAILED"
    fi

    if ! PYTHONPATH="$REPO_ROOT/src" "$PY" -m l3rseq.export_csv \
            --sam "$sdir/${rpi}_corrected.sam" \
            --csv "$out/new/10_csv/${bname}_${rpi}.csv" \
            --report "$out/new/10_csv/${bname}_${rpi}_quality_report.txt" \
            --label "$bname / $rpi" > "$out/new.log" 2>&1; then
        [ "$status" = "same" ] && status="NEW-FAILED" || status="$status+NEW-FAILED"
    fi

    if [ "$status" = "same" ]; then
        cmp -s "$out/old/10_csv/${bname}_${rpi}.csv" "$out/new/10_csv/${bname}_${rpi}.csv" \
            || status="CSV-DIFFERS"
        cmp -s "$out/old/10_csv/${bname}_${rpi}_quality_report.txt" \
               "$out/new/10_csv/${bname}_${rpi}_quality_report.txt" \
            || { [ "$status" = "same" ] && status="REPORT-DIFFERS" || status="$status+REPORT-DIFFERS"; }
    fi

    if [ "$status" = "same" ]; then
        local rows
        rows=$(( $(wc -l < "$out/new/10_csv/${bname}_${rpi}.csv") - 1 ))
        printf 'same\t%s\t%s\n' "$rows" "$sdir"
        [ "${KEEP:-0}" = "1" ] || rm -rf "$out"
    else
        printf '%s\t-\t%s\t(%s)\n' "$status" "$sdir" "$out"
    fi
}
export -f one_sample
export WORK PY REPO_ROOT KEEP

# xargs returns 123 when a call fails; the result lines carry the verdict.
tr '\t' '\n' < "$WORK/samples.tsv" \
    | xargs -d '\n' -n 4 -P "$JOBS" bash -c 'one_sample "$@"' _ > "$WORK/results.tsv" || true

same=$(grep -c '^same' "$WORK/results.tsv" || true)
rows=$(awk -F'\t' '$1 == "same" { s += $2 } END { printf "%.0f", s }' "$WORK/results.tsv")
other=$(( n - same ))

echo "  identical: $same of $n samples ($rows CSV rows)"
if [ "$other" -ne 0 ]; then
    echo "  NOT identical: $other"
    grep -v '^same' "$WORK/results.tsv" | sed 's/^/    /' || true
    if [ "$(wc -l < "$WORK/results.tsv")" -ne "$n" ]; then
        echo "    ($(( n - $(wc -l < "$WORK/results.tsv") )) sample(s) gave no result line)"
    fi
    trap - EXIT
    echo "  work folder kept: $WORK"
    exit 1
fi
echo "PASS"
