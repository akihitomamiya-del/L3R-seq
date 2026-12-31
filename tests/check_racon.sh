#!/usr/bin/env bash
# check_racon.sh <racon> [<version>] - does this racon polish like the original racon 1.5.0?
#
# It polishes the made-up reads in data/racon (generators/generate_racon_check.py) with
# three match scores. All that racon prints must be equal to expected.fa, which the
# original racon wrote, and it must end with status 0.
#
# With a version (1.5.0-bounded, the racon of the image) `racon --version` must say
# exactly that, and racon's log must show which search did the work (alignments.txt):
# the bounded one for match scores 8 and 16, except for reads with too many extra or
# missing bases, and spoa's own for 17, which is more than two gaps cost.
#
# Used by the Docker build, run_tests.sh and test_docker_image.sh. Takes a second.
set -uo pipefail
racon=$1 version=${2:-}
data=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/data/racon
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
stop() { echo "ERROR: $racon $1" >&2; exit 1; }

for match in 8 16 17; do
    "$racon" -m "$match" -x -6 -g -8 -e 1 --no-trimming \
        "$data/reads.fa" "$data/overlaps.paf" "$data/targets.fa" >> "$out/consensus.fa" 2> "$out/log" \
        || stop "ends with status $? (132: it was compiled for another processor)"
    sed -n "s/.* alignments: /match $match: /p" "$out/log" >> "$out/alignments.txt"
done
cmp "$out/consensus.fa" "$data/expected.fa" >&2 || stop "does not give the sequences of racon 1.5.0"

if [ -n "$version" ]; then
    actual=$("$racon" --version) || stop "--version exited with status $?"
    [ "$actual" = "$version" ] || stop "is version $actual, expected $version"
    diff "$out/alignments.txt" "$data/alignments.txt" >&2 || stop "does not use the bounded search as it should"
fi
