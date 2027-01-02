#!/bin/bash
# test_docker_image.sh — Verify the default Docker image works for new users
#
# Run this from your HOST machine (not inside a container).
# Requires: Docker (rootful), internet access for image build.
#
# Usage:
#   bash tests/test_docker_image.sh                    # build + test
#   bash tests/test_docker_image.sh --skip-build       # test existing image
#   bash tests/test_docker_image.sh --image ghcr.io/akihitomamiya-del/l3rseq:latest  # test pulled image
#
# What it tests:
#   1. Docker image builds from Dockerfile
#   2. L3Rseq --version works
#   3. All conda environments and key tools are present
#   4. Synthetic test suite passes inside the container
#   5. --user UID:GID file ownership works correctly
#   6. README-style standalone run (only data folders mounted, so the image's
#      own /workspace code runs) as the host user, as uid 1000 and as an
#      arbitrary uid; plus --config-file loading and a user reference on the
#      read-only input mount

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
IMAGE="l3rseq:test"
SKIP_BUILD=0
CONTEXT_DIR="."

while [ $# -gt 0 ]; do
    case "$1" in
        --skip-build) SKIP_BUILD=1; shift ;;
        --image)      IMAGE="$2"; SKIP_BUILD=1; shift 2 ;;
        --context)    CONTEXT_DIR="$2"; shift 2 ;;
        --help)
            echo "Usage: bash tests/test_docker_image.sh [--skip-build] [--image <name>] [--context <dir>]"
            exit 0 ;;
        *) echo "Unknown option: $1" >&2; exit 1 ;;
    esac
done

PASS=0
FAIL=0

pass() { echo "  [PASS] $1"; PASS=$((PASS + 1)); }
fail() { echo "  [FAIL] $1"; FAIL=$((FAIL + 1)); }

# Runs a command in the image: what it says is then in SAID, its exit status in RC. So a command
# that fails is not taken for one that works, and does not end this script without a message.
in_image() {
    RC=0
    SAID=$(docker run --rm "$@" 2>&1) || RC=$?
}

echo "========================================"
echo "L3Rseq Docker Image Test"
echo "========================================"
echo "  Image: $IMAGE"
echo ""

# ---------------------------------------------------------------------------
# Step 1: Build
# ---------------------------------------------------------------------------

if [ "$SKIP_BUILD" -eq 0 ]; then
    echo "[1/6] Building Docker image ..."
    if docker build -f .devcontainer/build/Dockerfile -t "$IMAGE" "$CONTEXT_DIR" > /tmp/docker_build.log 2>&1; then
        pass "Docker build succeeded"
    else
        fail "Docker build failed (see /tmp/docker_build.log)"
        tail -20 /tmp/docker_build.log | sed 's/^/    /'
        echo ""
        echo "Results: $PASS passed, $FAIL failed"
        exit 1
    fi
else
    echo "[1/6] Skipping build (using existing image: $IMAGE)"
    if docker image inspect "$IMAGE" > /dev/null 2>&1; then
        pass "Image exists: $IMAGE"
    else
        fail "Image not found: $IMAGE"
        echo "  Try: docker pull $IMAGE"
        exit 1
    fi
fi
echo ""

# ---------------------------------------------------------------------------
# Step 2: Version + basic commands
# ---------------------------------------------------------------------------

echo "[2/6] Checking L3Rseq version and help ..."

in_image "$IMAGE" L3Rseq --version
if [ "$RC" -eq 0 ] && [[ "$SAID" == "L3Rseq "[0-9]* ]]; then
    pass "L3Rseq --version: $SAID"
else
    fail "L3Rseq --version failed (status $RC): $SAID"
fi

if docker run --rm "$IMAGE" L3Rseq --help > /dev/null 2>&1; then
    pass "L3Rseq --help works"
else
    fail "L3Rseq --help failed"
fi

# Check pipeline code is present
for f in L3Rseq config.sh scripts/plot_umi_bins.py src/l3rseq/tail_correct.py src/l3rseq/config.py src/l3rseq/count.py UMIC-seq_L3Rseq/UMIC-seq_fastq_v2.py longread_umi_L3Rseq/scripts/consensus_racon.sh resources/references/test_gene.fasta; do
    if docker run --rm "$IMAGE" test -f "/workspace/$f"; then
        pass "File present: $f"
    else
        fail "File missing: $f"
    fi
done
echo ""

# ---------------------------------------------------------------------------
# Step 3: Conda environments and tools
# ---------------------------------------------------------------------------

echo "[3/6] Checking conda environments and tools ..."

# Check each conda env exists
for env in longread_umi cutadaptenv NanoporeMap LoFreq UMIC-seq l3rseq_py; do
    if docker run --rm "$IMAGE" bash -c "eval \"\$(conda shell.bash hook)\" && conda activate $env" 2>/dev/null; then
        pass "Conda env: $env"
    else
        fail "Conda env missing: $env"
    fi
done

# Check key tools
TOOL_CHECKS=(
    "NanoporeMap:minimap2 --version"
    "NanoporeMap:samtools --version"
    "longread_umi:vsearch --version"
    "longread_umi:racon --version"
    "cutadaptenv:cutadapt --version"
    "LoFreq:lofreq version"
    "NanoporeMap:blastn -version"
)

# racon: the patched one must be the racon of the environment and polish like the original,
# with the licences of its parts beside it.
if RACON_OUT=$(docker run --rm -v "$REPO_ROOT/tests:/tests:ro" "$IMAGE" bash -c '
    eval "$(conda shell.bash hook)" && conda activate longread_umi
    [ "$(command -v racon)" = /opt/miniforge/envs/longread_umi/bin/racon ] || { echo "racon is $(command -v racon)"; exit 1; }
    bash /tests/check_racon.sh racon 1.5.0-bounded || exit 1
    for part in racon spoa bioparser biosoup edlib thread_pool; do
        grep -q "Permission is hereby granted" "$CONDA_PREFIX/share/licenses/racon/$part.txt" || { echo "no licence of $part"; exit 1; }
    done' 2>&1); then
    pass "racon 1.5.0-bounded: path, polishing, licences"
else
    fail "racon: $RACON_OUT"
fi

# GNU parallel --pipe (step 04 UMI binning) must run cleanly. Under conda-forge
# perl 5.44.0 every block writer dies with glibc "munmap_chunk(): invalid
# pointer" while parallel still exits 0, so check stderr, not just the status.
for env in longread_umi UMIC-seq; do
    PAR_OUT=$(docker run --rm "$IMAGE" bash -c "eval \"\$(conda shell.bash hook)\" && conda activate $env && seq 1 4000 | parallel -L4 -j 2 --block 1k --pipe wc -l 2>&1 >/dev/null; echo \"rc=\$?\"" 2>&1)
    if [ "$PAR_OUT" = "rc=0" ]; then
        pass "GNU parallel --pipe runs cleanly ($env)"
    else
        fail "GNU parallel --pipe ($env): $(printf '%s' "$PAR_OUT" | sort | uniq -c | tr -s ' \n' ' ')"
    fi
done

# The LoFreq env's bcftools version is pinned in the Dockerfile (in both the
# `mamba create` and the `mamba install lofreq` command). Up to v1.2.1 the pin
# was only in the first one and fresh builds drifted from 1.21 to 1.24.
in_image "$IMAGE" /opt/miniforge/envs/LoFreq/bin/bcftools --version
BCF_VER=${SAID%%$'\n'*}
case "$BCF_VER" in
    "bcftools 1.24"|"bcftools 1.24."*) pass "bcftools pin holds (LoFreq): $BCF_VER" ;;
    *) fail "bcftools in the LoFreq env is '$BCF_VER', expected 1.24 (see the Dockerfile pin)" ;;
esac

for check in "${TOOL_CHECKS[@]}"; do
    env="${check%%:*}"
    cmd="${check#*:}"
    tool="${cmd%% *}"
    in_image "$IMAGE" bash -c "eval \"\$(conda shell.bash hook)\" && conda activate $env && $cmd"
    if [ "$RC" -eq 0 ] && [ -n "$SAID" ]; then
        pass "$tool ($env): ${SAID%%$'\n'*}"
    else
        fail "$tool ($env): status $RC, ${SAID%%$'\n'*}"
    fi
done
echo ""

# ---------------------------------------------------------------------------
# Step 4: Synthetic test suite
# ---------------------------------------------------------------------------

echo "[4/6] Running synthetic test suite inside container ..."
echo "  (this takes a few minutes)"
echo ""

rm -rf "$REPO_ROOT/tests/output"
# Tests 10 and 11 start Snakemake. It needs two files that are not in the image, and a user with a name
if docker run --rm --user "$(id -u):$(id -g)" -e USER=test -v "$REPO_ROOT/tests:/workspace/tests" \
    -v "$REPO_ROOT/Snakefile:/workspace/Snakefile:ro" -v "$REPO_ROOT/config.yaml:/workspace/config.yaml:ro" \
    "$IMAGE" bash -c "cd /workspace && bash tests/run_tests.sh --skip-preprocess --no-viewer" 2>&1 | \
    tee /tmp/docker_test.log | tail -5; then
    pass "Synthetic test suite passed"
else
    fail "Synthetic test suite failed (see /tmp/docker_test.log)"
    grep -A 8 '\[FAIL\]' /tmp/docker_test.log | sed 's/^/    /' || true
fi
echo ""

# ---------------------------------------------------------------------------
# Step 5: File ownership with --user
# ---------------------------------------------------------------------------

echo "[5/6] Checking --user file ownership ..."

TMPOUT=$(mktemp -d)
docker run --rm \
    --user "$(id -u):$(id -g)" \
    -v "$TMPOUT:/data/output" \
    "$IMAGE" \
    bash -c "echo test > /data/output/ownership_test.txt" 2>&1

if [ -f "$TMPOUT/ownership_test.txt" ]; then
    if [ "$(uname -s)" = "Darwin" ]; then
        OWNER=$(stat -f '%u' "$TMPOUT/ownership_test.txt")
    else
        OWNER=$(stat -c '%u' "$TMPOUT/ownership_test.txt")
    fi
    if [ "$OWNER" = "$(id -u)" ]; then
        pass "Output file owned by host user (UID=$OWNER)"
    else
        fail "Output file owned by UID=$OWNER (expected $(id -u))"
    fi
else
    fail "Output file not created"
fi
rm -rf "$TMPOUT"
echo ""

# ---------------------------------------------------------------------------
# Step 6: README-style standalone run as a regular user
# ---------------------------------------------------------------------------
# What a new user does: mount their own input/output folders and nothing else,
# so the image's own /workspace code runs (v1.2.0-v1.2.1 lacked src/ and failed
# at step 09 here, while every bind-mounted test passed). Runs as the host user
# (ownership checked), as uid 1000 (the image's built-in vscode user) and as an
# arbitrary uid with no /etc/passwd entry. On a Linux host this exercises the
# uid/permission behaviour of native Docker Engine. Docker Desktop (macOS,
# Windows/WSL2) shares folders differently, so a pass on Linux says nothing
# about those platforms: run this script there too.

echo "[6/6] Standalone run with only data folders mounted (README usage) ..."

owner_uid() {
    if [ "$(uname -s)" = "Darwin" ]; then stat -f '%u' "$1"; else stat -c '%u' "$1"; fi
}

HOST_UG="$(id -u):$(id -g)"
STANDALONE_TMP=$(mktemp -d)
mkdir -p "$STANDALONE_TMP/input"
cp -r "$REPO_ROOT/tests/data/demux/." "$STANDALONE_TMP/input/"
cp "$REPO_ROOT/config.yaml" "$STANDALONE_TMP/input/config.yaml"

STEP6_FAIL_BEFORE=$FAIL
in_image --user "$HOST_UG" -v "$STANDALONE_TMP/input:/data/input:ro" "$IMAGE" \
    L3Rseq --config-file /data/input/config.yaml --version
# With a config file that it cannot read it says so after [load_config], and may still go on.
if [ "$RC" -eq 0 ] && [[ "$SAID" == "L3Rseq "[0-9]* && "$SAID" != *"[load_config]"* ]]; then
    pass "--config-file loads ($SAID)"
else
    fail "--config-file not loaded by the image's code (status $RC):"
    printf '%s\n' "$SAID" | sed -n '1,3s/^/    /p'
fi

UGS=("$HOST_UG")
[ "$(id -u)" = "1000" ] || UGS+=("1000:1000")
UGS+=("54321:54321")
for ug in "${UGS[@]}"; do
    uid="${ug%%:*}"
    out="$STANDALONE_TMP/out_$uid"
    log="$STANDALONE_TMP/run_$uid.log"
    mkdir -p "$out"
    # A real user runs as themselves on a folder they own; the other uids can
    # only write if the folder is open to them.
    [ "$ug" = "$HOST_UG" ] || chmod 777 "$out"
    if docker run --rm --user "$ug" \
        -v "$STANDALONE_TMP/input:/data/input:ro" -v "$out:/data/output" "$IMAGE" \
        L3Rseq run --input /data/input --outdir /data/output/run \
            --ref /workspace/resources/references/test_gene.fasta \
            --pattern CT --start-at 4 --stop-at 10 --threads 2 > "$log" 2>&1; then
        shopt -s nullglob
        csvs=("$out"/run/10_csv/*.csv)
        shopt -u nullglob
        n=${#csvs[@]}
        if [ "$n" -eq 4 ]; then
            pass "Standalone run as uid $uid: 4 step-10 CSVs"
        else
            fail "Standalone run as uid $uid: expected 4 step-10 CSVs, got $n (log: $log)"
        fi
        if [ "$ug" = "$HOST_UG" ] && [ "$n" -gt 0 ]; then
            csv="${csvs[0]}"
            if [ "$(owner_uid "$csv")" = "$(id -u)" ]; then
                pass "Standalone output owned by host user (UID=$(id -u))"
            else
                fail "Standalone output owned by UID=$(owner_uid "$csv") (expected $(id -u))"
            fi
        fi
        if [ "$ug" = "$HOST_UG" ]; then
            # Step 08 adds ##contig lines before filtering LoFreq's VCF, so
            # htslib must not warn about missing headers.
            if grep -q 'W::vcf_parse' "$log"; then
                fail "Standalone run log has htslib VCF header warnings (log: $log)"
            else
                pass "Standalone run log: no htslib VCF header warnings"
            fi
            # A process aborting inside the run (e.g. parallel --pipe under
            # perl 5.44.0) does not fail the run, so look for glibc's message.
            if grep -qE 'munmap_chunk|free\(\): invalid|double free|malloc\(\)' "$log"; then
                fail "Standalone run log has a glibc heap abort (log: $log)"
            else
                pass "Standalone run log: no glibc heap aborts"
            fi
        fi
    else
        fail "Standalone run as uid $uid failed (log: $log)"
        grep -m3 -E 'ERROR|Error|No module|denied' "$log" | sed 's/^/    /' || true
    fi
done

# The user's own reference in the read-only input folder, as in the README:
# no .fai and Windows line endings, so it needs both an index and a fix.
# Steps 07-09 must use a copy in the output folder, the input folder must stay
# unchanged, and the results must match the run with the built-in reference.
# $'...' gives sed a real CR: BSD sed (macOS) reads \r in a replacement as a plain r.
sed $'s/$/\r/' "$REPO_ROOT/resources/references/test_gene.fasta" > "$STANDALONE_TMP/input/ref.fa"
input_sums() { (cd "$STANDALONE_TMP/input" && find . -type f -exec cksum {} + | sort -k3); }
IN_SUMS_BEFORE=$(input_sums)
out="$STANDALONE_TMP/out_userref"
log="$STANDALONE_TMP/run_userref.log"
mkdir -p "$out"
if docker run --rm --user "$HOST_UG" \
    -v "$STANDALONE_TMP/input:/data/input:ro" -v "$out:/data/output" "$IMAGE" \
    L3Rseq run --input /data/input --outdir /data/output/run --ref /data/input/ref.fa \
        --pattern CT --start-at 4 --stop-at 10 --threads 2 > "$log" 2>&1; then
    if [ -f "$out/run/reference/ref.fa.fai" ]; then
        pass "Read-only user reference: indexed copy in the output folder"
    else
        fail "Read-only user reference: no indexed copy in $out/run/reference (log: $log)"
    fi
    ref_out="$STANDALONE_TMP/out_$(id -u)/run/10_csv"
    n_same=0
    for csv in "$ref_out"/*.csv; do
        [ -f "$csv" ] && cmp -s "$csv" "$out/run/10_csv/$(basename "$csv")" && n_same=$((n_same + 1))
    done
    if [ "$n_same" -eq 4 ]; then
        pass "Read-only user reference: same 4 step-10 CSVs as the built-in reference"
    else
        fail "Read-only user reference: $n_same of 4 step-10 CSVs match the built-in reference run"
    fi
else
    fail "Standalone run with a read-only user reference failed (log: $log)"
    grep -m3 -E 'ERROR|Error|Read-only|denied' "$log" | sed 's/^/    /' || true
fi
if [ "$(input_sums)" = "$IN_SUMS_BEFORE" ]; then
    pass "Read-only input folder unchanged (no .fai or rewrite next to ref.fa)"
else
    fail "Input folder changed during the run"
fi

# Files written as other uids can't be removed by the host user: hand them back.
docker run --rm --user 0:0 -v "$STANDALONE_TMP:/t" "$IMAGE" chown -R "$HOST_UG" /t > /dev/null 2>&1 || true
if [ "$FAIL" -eq "$STEP6_FAIL_BEFORE" ]; then
    rm -rf "$STANDALONE_TMP"
else
    echo "  Kept for inspection: $STANDALONE_TMP"
fi
echo ""

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------

echo "========================================"
echo "Results: $PASS passed, $FAIL failed"
echo "========================================"

if [ "$FAIL" -gt 0 ]; then
    echo "Some tests FAILED."
    exit 1
fi

echo "All checks passed. Image is ready for publication."
