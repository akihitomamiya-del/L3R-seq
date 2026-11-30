#!/bin/bash
# diff_umi_consensus.sh — compare steps 04 and 05 of two run folders that were
# made from the same reads with the same settings, for example by two
# versions of the code. Every UMI bin and every consensus file must be
# byte-identical.
#
# Usage:
#   bash tests/benchmarks/diff_umi_consensus.sh [--common-only] <run A> <run B>
#
# Compared per sample (<run>/04_umi/<barcode>/<sample>/):
#   read_binning/    bins/, bins_small/, the UMI-to-read map, the three tables
#   UMIclusterfull/  the bins handed to step 05
#   umi_ref/         extracted UMIs and UMI references (not umi_trim.log: it
#                    holds the temporary paths of the run)
# and <run>/05_consensus/<barcode>/<sample>/consensus_*.fa. If a consensus
# file differs as a file, its records are compared as a sorted set as well.
# Since v1.2.4 the records are in the order of the bin numbers. Until v1.2.3
# the order followed the directory listing: for a sample of more than 10,000
# bins it differed between two runs of the same code, because GNU find lists
# such a folder by inode number.
#
# The bins are only there when step 04 kept them: Snakemake keeps them,
# `L3Rseq run` needs --keep-intermediates. By default a file that is in one
# run only is a difference. With --common-only such files are counted and
# otherwise ignored: use it to compare with a run whose bins were deleted
# (the tables, the UMI references and the consensus are still compared).
#
# Environment: JOBS (parallel samples, default 8).
# Exit status: 0 identical, 1 a difference, 2 usage.

set -euo pipefail

COMMON_ONLY=0
if [ "${1:-}" = "--common-only" ]; then
    COMMON_ONLY=1
    shift
fi
if [ $# -ne 2 ] || [ ! -d "$1/04_umi" ] || [ ! -d "$2/04_umi" ]; then
    echo "Usage: bash tests/benchmarks/diff_umi_consensus.sh [--common-only] <run A> <run B>" >&2
    echo "       (both need 04_umi/; 05_consensus/ is compared when present)" >&2
    exit 2
fi
A="$(cd "$1" && pwd)"
B="$(cd "$2" && pwd)"
JOBS="${JOBS:-8}"

WORK="$(mktemp -d "${TMPDIR:-/tmp}/diff_umi_cons.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT

# Samples of either run
{
    (cd "$A/04_umi" && ls -d */*/ 2>/dev/null) || true
    (cd "$B/04_umi" && ls -d */*/ 2>/dev/null) || true
} | sed 's|/$||' | sort -u > "$WORK/samples.txt"
n=$(wc -l < "$WORK/samples.txt")
if [ "$n" -eq 0 ]; then
    echo "ERROR: no sample folders under 04_umi/" >&2
    exit 2
fi

one_sample() {
    local s="$1" a="$A/04_umi/$1" b="$B/04_umi/$1"
    local verdict="same" note=""
    local out="$WORK/$(echo "$s" | tr '/' '_')"

    if [ ! -d "$a" ] || [ ! -d "$b" ]; then
        printf 'ONLY-IN-ONE\t%s\t0\t0\t0\n' "$s"
        return 0
    fi
    : > "$out.diff"
    local part one_side=0
    for part in read_binning UMIclusterfull umi_ref; do
        if [ -d "$a/$part" ] && [ -d "$b/$part" ]; then
            diff -rq -x umi_trim.log "$a/$part" "$b/$part" > "$out.part" 2>&1 || true
            if [ "$COMMON_ONLY" -eq 1 ]; then
                one_side=$(( one_side + $(grep -c '^Only in ' "$out.part" || true) ))
                grep -v '^Only in ' "$out.part" >> "$out.diff" || true
            else
                cat "$out.part" >> "$out.diff"
            fi
        elif [ -d "$a/$part" ] || [ -d "$b/$part" ]; then
            if [ "$COMMON_ONLY" -eq 1 ]; then
                one_side=$(( one_side + 1 ))
            else
                echo "Only in one run: $part" >> "$out.diff"
            fi
        fi
    done
    rm -f "$out.part"
    [ -s "$out.diff" ] && verdict="BINS-DIFFER"
    [ "$one_side" -gt 0 ] && note="one-side:$one_side"
    local bins reads
    bins=$(find "$a/UMIclusterfull" "$b/UMIclusterfull" -name '*bins.fastq' 2>/dev/null | wc -l)
    if [ -d "$a/UMIclusterfull" ] && [ -d "$b/UMIclusterfull" ]; then
        bins=$(( bins / 2 ))
    else
        bins=0
        note="${note:+$note,}no-bins-kept"
    fi

    # consensus
    local ca cb cons=0
    ca=$(find "$A/05_consensus/$s" -maxdepth 1 -name 'consensus_*.fa' 2>/dev/null | head -n 1)
    cb=$(find "$B/05_consensus/$s" -maxdepth 1 -name 'consensus_*.fa' 2>/dev/null | head -n 1)
    if [ -n "$ca" ] && [ -n "$cb" ]; then
        cons=$(grep -c '^>' "$ca" || true)
        if ! cmp -s "$ca" "$cb"; then
            if diff <(paste - - < "$ca" | sort) <(paste - - < "$cb" | sort) > /dev/null; then
                note="${note:+$note,}consensus-order"
            else
                [ "$verdict" = "same" ] && verdict="CONSENSUS-DIFFERS" || verdict="$verdict+CONSENSUS-DIFFERS"
            fi
        fi
    elif [ -n "$ca" ] || [ -n "$cb" ]; then
        [ "$verdict" = "same" ] && verdict="CONSENSUS-ONLY-IN-ONE" || verdict="$verdict+CONSENSUS-ONLY-IN-ONE"
    else
        note="${note:+$note,}no-consensus"
    fi
    reads=0
    if [ -f "$a/read_binning/umi_cluster_stats.tsv" ]; then
        reads=$(awk -F'\t' '$2 == "reads_in_kept_bins" {print $3}' "$a/read_binning/umi_cluster_stats.tsv")
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$verdict" "$s" "$bins" "${reads:-0}" "$cons" "$note"
    [ "$verdict" = "same" ] && rm -f "$out.diff"
    return 0
}
export -f one_sample
export A B WORK COMMON_ONLY

xargs -a "$WORK/samples.txt" -d '\n' -n 1 -P "$JOBS" bash -c 'one_sample "$1"' _ > "$WORK/results.tsv"

same=$(grep -c '^same' "$WORK/results.tsv" || true)
echo "=== steps 04-05: $A"
echo "           against $B"
awk -F'\t' '$1 == "same" { b += $3; r += $4; c += $5 }
    $6 ~ /no-bins-kept/ { nb++ }
    $6 ~ /one-side:/ { os++ }
    $6 ~ /consensus-order/ { co++ }
    $6 ~ /no-consensus/ { nc++ }
    END {
        printf "  identical samples: %d of %d\n", n_same, n
        printf "  in them: %d UMI bins compared, %d reads in bins, %d consensus sequences\n", b, r, c
        if (nb) printf "  samples whose bins are not in both runs (bins not compared): %d\n", nb
        if (os) printf "  samples with files or folders in one run only (ignored: --common-only): %d\n", os
        if (nc) printf "  samples without a consensus file on either side: %d\n", nc
        if (co) printf "  consensus files with the same records in another order: %d\n", co
    }' n_same="$same" n="$n" "$WORK/results.tsv"

if [ "$same" -ne "$n" ]; then
    echo "  NOT identical:"
    grep -v '^same' "$WORK/results.tsv" | cut -f1,2 | sed 's/^/    /'
    first=$(ls "$WORK"/*.diff 2>/dev/null | head -n 1 || true)
    if [ -n "$first" ]; then
        echo "  first differences ($(basename "$first" .diff)):"
        head -n 5 "$first" | sed 's/^/    /'
    fi
    exit 1
fi
echo "PASS"
