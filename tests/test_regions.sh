#!/bin/bash
# test_regions.sh — the table of `L3Rseq regions` from each kind of input.
# All expected values are written by hand.
#
# Usage: bash tests/test_regions.sh

set -uo pipefail

L3RSEQ="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/L3Rseq"
SAMTOOLS=/opt/miniforge/envs/longread_umi/bin/samtools
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
cd "$T" || exit 1
PASS=0
FAIL=0
pass() { echo "  [PASS] $1"; PASS=$((PASS + 1)); }
fail() { echo "  [FAIL] $1"; FAIL=$((FAIL + 1)); }

# Three genes on sequences with numbers as names. geneA has two transcripts with different coding
# parts, geneB is on the minus strand, geneC has no coding part.
tr ' ' '\t' > genes.gff <<'GFF'
10 x gene 101 900 . + . ID=g1;Name=geneA
10 x mRNA 101 900 . + . ID=g1.1;Parent=g1
10 x CDS 201 300 . + 0 Parent=g1.1
10 x CDS 401 500 . + 0 Parent=g1.1
10 x mRNA 101 900 . + . ID=g1.2;Parent=g1
10 x CDS 251 300 . + 0 Parent=g1.2
2 x gene 1001 2000 . - . ID=g2;Name=geneB
2 x mRNA 1001 2000 . - . ID=g2.1;Parent=g2
2 x CDS 1100 1900 . - 0 Parent=g2.1
9 x gene 50 500 . + . ID=g3;Name=geneC
GFF
printf '10\t100\t900\tgeneD\t0\t+\n' > genes.bed     # a BED file counts from 0

# The gene in which the middle of a read lies counts. r1 is in geneA only if its intron is part of its
# length, r2 only if its unaligned end is not. r3 is in geneB, r4 just behind geneC.
mkdir -p run/07_map/s linked
{
    printf '@SQ\tSN:%s\tLN:5000\n' 10 2 9
    while read -r name seq pos cigar length; do
        printf '%s\t0\t%s\t%s\t60\t%s\t*\t0\t0\t%*s\t*\n' "$name" "$seq" "$pos" "$cigar" "$length" '' | tr ' ' A
    done <<'READS'
r1 10 1 50M400N50M 100
r2 10 860 60M100S 160
r3 2 1500 50M 50
r4 9 501 50M 50
READS
} | "$SAMTOOLS" sort -o run/07_map/s/s_primary.sort.bam - 2> /dev/null
ln -s ../run/07_map linked/07_map       # as `L3Rseq run --start-at` makes it

# check <arguments of regions> -- <expected lines: name, sequence, first and last base, strand>
check() {
    local args=() got want
    while [ "$1" != -- ]; do args+=("$1"); shift; done; shift
    [[ "${args[*]}" == *--append* ]] || rm -f out.tsv    # the table of the command before must not pass
    if ! "$L3RSEQ" regions "${args[@]}" --output out.tsv > log 2>&1; then
        fail "regions ${args[*]}: $(tail -n 1 log)"
        return
    fi
    got=$(grep -c '^#gene_name' out.tsv; grep -v '^#' out.tsv | cut -f 1-5 | tr '\t' ' ' | LC_ALL=C sort)
    want=$(echo 1; printf '%s\n' "$@" | LC_ALL=C sort)      # 1: one header
    if [ "$got" = "$want" ]; then
        pass "regions ${args[*]}"
    else
        fail "regions ${args[*]}: headers and lines $(tr '\n' ';' <<<"$got")"
    fi
}

A="geneA 10 101 900 +"; B="geneB 2 1001 2000 -"; C="geneC 9 50 500 +"
check --gff genes.gff -- "$A" "$B" "$C"
check --bed genes.bed --append -- "$A" "$B" "$C" "geneD 10 101 900 +"
check --gff genes.gff --span cds -- "geneA 10 201 500 +" "geneB 2 1100 1900 -"
check --gff genes.gff --discover-from run -- "$A" "$B"
check --gff genes.gff --discover-from linked -- "$A" "$B"
check --gff genes.gff --discover-from run --min-reads 2 -- "$A"
check --coordinates "x:Chr1:5-90,y:Chr2:7-8" -- "x Chr1 5 90 ." "y Chr2 7 8 ."

echo "regions: $PASS passed, $FAIL failed"
[ "$FAIL" -eq 0 ]
