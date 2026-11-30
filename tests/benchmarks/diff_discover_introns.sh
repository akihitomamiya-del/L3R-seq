#!/bin/bash
# diff_discover_introns.sh — `L3Rseq discover-introns` of v1.2.3 (Python text
# inside scripts/discover_introns.sh) against src/l3rseq/discover_introns.py:
# the BED files and the reports must be byte-identical.
#
# The old implementation is taken from git (tag v1.2.3).
#
# Usage:
#   bash tests/benchmarks/diff_discover_introns.sh <07_map dir> [<07_map dir>...]
#
# A run folder that contains 07_map/ is accepted too. Each folder is analysed
# with three settings of (min deletion length, min support %, tolerance):
# 50/5/10 (the defaults), 30/1/5 and 100/20/2.
#
# Environment: OLD_REF (default v1.2.3), KEEP=1 (keep the work folder).
# Exit status: 0 all identical, 1 a difference, 2 usage.

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PY="/opt/miniforge/envs/l3rseq_py/bin/python"
[ -x "$PY" ] || PY="$(command -v python3)"
OLD_REF="${OLD_REF:-v1.2.3}"

if [ $# -eq 0 ]; then
    echo "Usage: bash tests/benchmarks/diff_discover_introns.sh <07_map dir> [...]" >&2
    exit 2
fi

WORK="$(mktemp -d "${TMPDIR:-/tmp}/diff_discover.XXXXXX")"
if [ "${KEEP:-0}" != "1" ]; then
    trap 'rm -rf "$WORK"' EXIT
fi
mkdir -p "$WORK/old_scripts"
git -C "$REPO_ROOT" show "$OLD_REF:scripts/discover_introns.sh" > "$WORK/old_scripts/discover_introns.sh"
git -C "$REPO_ROOT" show "$OLD_REF:scripts/lib.sh" > "$WORK/old_scripts/lib.sh"

echo "=== discover-introns: $OLD_REF (bash) against src/l3rseq/discover_introns.py ==="

n_dirs=0
n_files=0
n_diff=0
t_old=0
t_new=0
for d in "$@"; do
    [ -d "$d/07_map" ] && d="$d/07_map"
    d="$(cd "$d" && pwd)"
    n_dirs=$((n_dirs + 1))
    for setting in "50 5 10" "30 1 5" "100 20 2"; do
        read -r min_del min_pct tol <<< "$setting"
        run="$WORK/$n_dirs/${min_del}_${min_pct}_${tol}"
        mkdir -p "$run/old" "$run/new"

        # Both write to the relative folder "out", because the report prints
        # the path of the BED file.
        t0=$(date +%s.%N)
        ( cd "$run/old" && PATH="$(dirname "$PY"):$PATH" bash -c '
              set -euo pipefail
              source "$1/discover_introns.sh"
              run_discover_introns "$2" out "$3" "$4" "$5"
          ' _ "$WORK/old_scripts" "$d" "$min_del" "$min_pct" "$tol" > log.txt 2>&1 ) \
            || echo "  old implementation failed: $d ($setting), see $run/old/log.txt"
        t1=$(date +%s.%N)
        ( cd "$run/new" && PATH="$(dirname "$PY"):$PATH" bash -c '
              set -euo pipefail
              source "$1/scripts/discover_introns.sh"
              run_discover_introns "$2" out "$3" "$4" "$5"
          ' _ "$REPO_ROOT" "$d" "$min_del" "$min_pct" "$tol" > log.txt 2>&1 ) \
            || echo "  new implementation failed: $d ($setting), see $run/new/log.txt"
        t2=$(date +%s.%N)
        t_old=$(awk -v a="$t_old" -v b="$t0" -v c="$t1" 'BEGIN { printf "%.3f", a + c - b }')
        t_new=$(awk -v a="$t_new" -v b="$t1" -v c="$t2" 'BEGIN { printf "%.3f", a + c - b }')

        files=$(cd "$run/old/out" 2>/dev/null && ls | wc -l || echo 0)
        n_files=$((n_files + files))
        if ! diff -rq "$run/old/out" "$run/new/out" > "$run/diff.txt" 2>&1 \
                || ! cmp -s "$run/old/log.txt" "$run/new/log.txt"; then
            n_diff=$((n_diff + 1))
            echo "  DIFFERENT: $d ($setting): $run"
        fi
    done
done

echo "  folders: $n_dirs    settings per folder: 3    files compared: $n_files"
echo "  time: old ${t_old}s, new ${t_new}s"
if [ "$n_diff" -ne 0 ]; then
    trap - EXIT
    echo "  NOT identical in $n_diff run(s); work folder kept: $WORK"
    exit 1
fi
echo "PASS"
