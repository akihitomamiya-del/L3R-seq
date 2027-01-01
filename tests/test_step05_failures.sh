#!/bin/bash
# test_step05_failures.sh — step 05 must tell a failed tool from a bin without
# consensus.
#
#   - a bin whose tools ran and returned no sequence: no consensus, exit
#     status 0, one row in bins_no_consensus.tsv;
#   - a bin for which minimap2 or racon failed (exit status, signal): the
#     sample fails after the other bins are done, bins_failed.tsv names the
#     bin, no consensus file and no record are left.
#
# Until v1.2.10 both cases looked the same and the sample was marked complete.
# Needs the longread_umi conda env (minimap2, racon, gawk).
#
# Usage: bash tests/test_step05_failures.sh
#        L3RSEQ_TEST_PIPELINE_DIR=<other checkout> bash tests/test_step05_failures.sh

set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_DIR="${L3RSEQ_TEST_PIPELINE_DIR:-$(dirname "$SCRIPT_DIR")}"
PASS=0
FAIL=0
pass() { echo "  [PASS] $1"; PASS=$((PASS + 1)); }
fail() { echo "  [FAIL] $1"; FAIL=$((FAIL + 1)); }
check_exact() {
    if [ "$2" = "$3" ]; then pass "$1: $2"; else fail "$1: got '$2', expected '$3'"; fi
}

source /opt/miniforge/etc/profile.d/conda.sh
conda activate longread_umi

T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT

# Five bins. umi1-3: six reads of one molecule each (a consensus comes out).
# umi4: two unrelated reads; only the seed read overlaps itself, racon ends
# with status 0 and writes nothing. umi5: two reads too short for a minimap2
# seed; the PAF is empty and racon ends with status 1, "empty overlap set".
B="$T/in/barcode01/barcode01_RPI_1/UMIclusterfull/0"
mkdir -p "$B"
for i in 1 2 3; do
    python3 "$SCRIPT_DIR/generators/generate_polya_bin.py" "$B/umi${i}bins.fastq" 6 20 300
done
python3 - "$B" <<'PY'
import sys
state = 12345
def base():
    global state
    state = (1664525 * state + 1013904223) & 0xFFFFFFFF
    return "ACGT"[(state >> 8) % 4]
def read(n):
    return "".join(base() for _ in range(n))
with open(sys.argv[1] + "/umi4bins.fastq", "w") as fh:
    for k in range(2):
        s = read(300); fh.write(f"@r{k}\n{s}\n+\n{'I' * len(s)}\n")
with open(sys.argv[1] + "/umi5bins.fastq", "w") as fh:
    for k in range(2):
        s = read(12); fh.write(f"@s{k}\n{s}\n+\n{'I' * len(s)}\n")
PY

# Stand-ins: fail for the bin named in FAULT_BIN (or for every bin with
# FAULT_BIN=all), with exit status 42 or by SIGKILL; otherwise the real tool.
mkdir -p "$T/shim_racon" "$T/shim_mm"
for tool in racon minimap2; do
    d="$T/shim_racon"; [ "$tool" = minimap2 ] && d="$T/shim_mm"
    cat > "$d/$tool" <<SHIM
#!/bin/bash
hit=0
[ "\${FAULT_BIN:-}" = all ] && hit=1
for a in "\$@"; do case "\$a" in */"\${FAULT_BIN:-none}".fastq) hit=1 ;; esac; done
if [ "\$hit" = 1 ]; then
    [ "\${FAULT_HOW:-exit}" = kill ] && kill -9 \$\$
    echo "stand-in for $tool: forced failure" >&2
    exit 42
fi
exec "$(command -v $tool)" "\$@"
SHIM
    chmod +x "$d/$tool"
done

run_cons() {    # run_cons <name> [VAR=value ...]: consensus_racon.sh on the five bins; status in RC
    local name="$1"; shift
    env "$@" LONGREAD_UMI_PATH="$PIPELINE_DIR/longread_umi_L3Rseq" \
        bash "$PIPELINE_DIR/longread_umi_L3Rseq/scripts/consensus_racon.sh" \
        -d "$T/in/barcode01/barcode01_RPI_1/UMIclusterfull" -o "$T/$name" -t 2 -r 4 -p "lr:hq -f 50" \
        > "$T/$name.log" 2>&1
    RC=$?
}
n_seqs() { if [ -f "$1" ]; then grep -c '^>' "$1" || true; else echo none; fi; }
rows()   { if [ -f "$1" ]; then awk 'NR > 1' "$1" | wc -l | tr -d ' '; else echo none; fi; }

echo "--- consensus_racon.sh ---"
run_cons ok
check_exact "no failure: exit status / sequences / bins_failed.tsv" \
    "$RC $(n_seqs "$T/ok/consensus_ok.fa") $(rows "$T/ok/bins_failed.tsv")" "0 3 none"
check_exact "no failure: bins without consensus and their reasons" \
    "$(awk -F'\t' 'NR > 1 { printf "%s=%s;", $1, $3 }' "$T/ok/bins_no_consensus.tsv" 2>/dev/null)" \
    "umi4bins=racon returned no sequence;umi5bins=no read overlaps the seed read;"

run_cons one PATH="$T/shim_racon:$PATH" FAULT_BIN=umi2bins
check_exact "racon exit 42 for one bin: exit status / consensus file / failed bin, tool, status" \
    "$RC $(n_seqs "$T/one/consensus_one.fa") $(awk -F'\t' 'NR > 1 { printf "%s,%s,%s;", $1, $3, $4 }' "$T/one/bins_failed.tsv" 2>/dev/null)" \
    "2 none umi2bins,racon,42;"
check_exact "racon exit 42 for one bin: the message names the bin" \
    "$(grep -c 'umi2bins: racon exit status 42' "$T/one.log")" "1"

run_cons killed PATH="$T/shim_mm:$PATH" FAULT_BIN=umi3bins FAULT_HOW=kill
check_exact "minimap2 killed for one bin: exit status / consensus file / failed bin, tool, status" \
    "$RC $(n_seqs "$T/killed/consensus_killed.fa") $(awk -F'\t' 'NR > 1 { printf "%s,%s,%s;", $1, $3, $4 }' "$T/killed/bins_failed.tsv" 2>/dev/null)" \
    "2 none umi3bins,minimap2,137;"

run_cons all PATH="$T/shim_racon:$PATH" FAULT_BIN=all
# (five rows: for umi5bins minimap2 writes an empty PAF and the stand-in for
#  racon fails like for the others)
check_exact "racon fails for every bin: exit status / consensus file / rows in bins_failed.tsv" \
    "$RC $(n_seqs "$T/all/consensus_all.fa") $(rows "$T/all/bins_failed.tsv")" "2 none 5"

echo "--- run_step_05 (scripts/05_consensus.sh) ---"
step05() {      # step05 <name> [VAR=value ...]: status in RC
    local name="$1"; shift
    set +e
    ( set -e
      export L3RSEQ_UNCHECKED_INPUT=1   # made-up bins: no record of step 04
      for kv in "$@"; do export "${kv?}"; done
      _summary_append() { :; }
      source "$PIPELINE_DIR/scripts/05_consensus.sh"
      run_step_05 "$T/in" "$T/$name" 2 4 "lr:hq -f 50" 0 ""
    ) > "$T/$name.log" 2>&1
    RC=$?
    set +e
}
S="05_consensus/barcode01/barcode01_RPI_1"
record() { [ -n "$(find "$T/$1/.l3rseq/$(dirname "$S")" -name '*.json' 2>/dev/null)" ] && echo record || echo none; }
step05 w_ok
check_exact "wrapper, no failure: status / record / sequences" \
    "$RC $(record w_ok) $(n_seqs "$T/w_ok/$S/consensus_barcode01_RPI_1.fa")" \
    "0 record 3"
if cmp -s "$T/w_ok/$S/consensus_barcode01_RPI_1.fa" "$T/ok/consensus_ok.fa"; then
    pass "wrapper and script give the same consensus file"
else
    fail "wrapper and script give different consensus files"
fi
RACON_PATH=$(readlink -f "$(command -v racon)")
check_exact "the log names the racon once" "$(grep '^\[Step 05\] racon' "$T/w_ok.log")" \
    "[Step 05] racon $(racon --version): $RACON_PATH, SHA-256 $(sha256sum "$RACON_PATH" | cut -d' ' -f1)"
step05 w_fail "PATH=$T/shim_racon:$PATH" FAULT_BIN=umi1bins
check_exact "wrapper, racon fails for one bin: status / record / consensus file / bins_failed.tsv rows" \
    "$RC $(record w_fail) $(n_seqs "$T/w_fail/$S/consensus_barcode01_RPI_1.fa") $(rows "$T/w_fail/$S/bins_failed.tsv")" \
    "1 none none 1"
check_exact "wrapper: the step names the failed sample" \
    "$(grep -A1 'ERROR: 1 sample(s) failed:' "$T/w_fail.log" | tail -n 1)" "    barcode01/barcode01_RPI_1"

# Failures after a partial enumeration, a completed seed batch, a failed
# overlap swap, and duplicated records must not publish a sample. A sort
# returning 0 after dropping names tests independent input reconciliation.
mkdir -p "$T/shims"
cat > "$T/shims/sort" <<'SHIM'
#!/bin/bash
if [[ $1 == -t* && $FAULT == sort* ]]; then
    awk 'NR <= 2'
    [ "$FAULT" = sort_ok ] && exit 0
    exit 42
fi
exec "$REAL_SORT" "$@"
SHIM
cat > "$T/shims/gawk" <<'SHIM'
#!/bin/bash
if [[ -n ${SEED_OUT:-} && $FAULT == seed ]]; then
    "$REAL_GAWK" "$@"
    exit 42
fi
exec "$REAL_GAWK" "$@"
SHIM
cat > "$T/shims/mv" <<'SHIM'
#!/bin/bash
if [[ $* == *ovlp_ends.paf* && $FAULT == swap ]]; then exit 42; fi
exec "$REAL_MV" "$@"
SHIM
cat > "$T/shims/racon" <<'SHIM'
#!/bin/bash
if [[ $FAULT == duplicate ]]; then
    printf '>one\nACGT\n>two\nACGT\n'
    exit 0
fi
exec "$REAL_RACON" "$@"
SHIM
export REAL_SORT="$(command -v sort)" REAL_GAWK="$(command -v gawk)"
export REAL_MV="$(command -v mv)" REAL_RACON="$(command -v racon)"
chmod +x "$T"/shims/*
for fault in sort sort_ok seed swap duplicate; do
    step05 "fault_$fault" "PATH=$T/shims:$PATH" "FAULT=$fault"
    target="$T/fault_$fault/$S"
    check_exact "wrapper, $fault: failure / no record / no sample FASTA" \
        "$RC $(record "fault_$fault") $(n_seqs "$target/consensus_barcode01_RPI_1.fa")" "1 none none"
done

# The same bins again in the same folder: nothing is done twice, another setting makes
# the sample again, and bins that do not fit the table of step 04 are refused.
cp -r "$T/in" "$T/in space"
again05() {     # again05 <run_vote>
    ( export L3RSEQ_UNCHECKED_INPUT=1
      source "$PIPELINE_DIR/scripts/05_consensus.sh"
      _summary_append() { :; }
      run_step_05 "$T/in space" "$T/out space" 2 4 'lr:hq -f 50' 0 '' auto "$1"
    ) > "$T/again.log" 2>&1
    RC=$?
}
target="$T/out space/$S"
again05 0
check_exact "space in both paths: exit status / sequences" "$RC $(n_seqs "$target/consensus_barcode01_RPI_1.fa")" "0 3"
again05 1
check_exact "another vote: the sample is made again" "$RC $(grep -c 'Processing barcode' "$T/again.log")" "0 1"
again05 1
check_exact "the same call: nothing is made again" \
    "$RC $(grep -c 'Processing barcode' "$T/again.log") $(grep -c '1 of 1 result(s) of step 5 are there already' "$T/again.log")" "0 0 1"
: > "$target/consensus_barcode01_RPI_1.fa"
again05 1
check_exact "damaged output is made again" "$RC $(n_seqs "$target/consensus_barcode01_RPI_1.fa")" "0 3"
cp "$target/consensus_barcode01_RPI_1.fa" "$T/good.fa"
cluster="$T/in space/barcode01/barcode01_RPI_1/UMIclusterfull"
mv "$cluster/0/umi1bins.fastq" "$T/unstaged"
again05 1
check_exact "other bins in a folder with results: refused, the result stays" \
    "$RC $(grep -c 'Use a fresh output folder' "$T/again.log") $(cmp -s "$target/consensus_barcode01_RPI_1.fa" "$T/good.fa" && echo same)" "1 1 same"
mv "$T/unstaged" "$cluster/0/umi1bins.fastq"
# A bin of the table is not there.
mkdir -p "$T/in/barcode01/barcode01_RPI_1/read_binning"
printf 'bin_name\treads\tstatus\numi1bins\t6\tkept\numi7bins\t1\tsmall\n' \
    > "$T/in/barcode01/barcode01_RPI_1/read_binning/umi_bin_size_dist.tsv"
step05 w_table
check_exact "bins that are not those of the table: failure / message / no sample FASTA" \
    "$RC $(grep -c 'are not those in the table of step 04' "$T/w_table.log") $(n_seqs "$T/w_table/$S/consensus_barcode01_RPI_1.fa")" "1 1 none"
rm -r "$T/in/barcode01/barcode01_RPI_1/read_binning"

# One extra A at 400. Seven correct reads have Q9 only in the middle
# 400 bases. A split into three windows leaves three layers in the middle,
# and Racon keeps the insertion despite nine correct reads.
mkdir -p "$T/layers"
python3 - "$T/layers" <<'PY'
import pathlib
import random
import sys
out = pathlib.Path(sys.argv[1])
seq = "".join(random.Random(6).choices("ACGT", k=1200))
seq = seq[:398] + "CAAG" + seq[402:]
(out / "expected").write_text(seq + "\n")
reads = []
for k in range(10):
    s = seq if k else seq[:400] + "A" + seq[400:]
    q = "I" * len(s) if k < 3 else "I" * 400 + "*" * 400 + "I" * 400
    reads.append(f"@r{k}\n{s}\n+\n{q}\n")
(out / "umi1bins.fastq").write_text("".join(reads))
(out / "umi2bins.fastq").write_text("".join(reversed(reads)))
PY
LONGREAD_UMI_PATH="$PIPELINE_DIR/longread_umi_L3Rseq" \
    bash "$PIPELINE_DIR/longread_umi_L3Rseq/scripts/consensus_racon.sh" \
    -d "$T/layers" -o "$T/auto" -t 1 -r 4 -p 'lr:hq -f 50' -w auto > "$T/auto.log" 2>&1
check_exact "low effective depth: status / correct sequences" \
    "$? $(grep -Fxc -f "$T/layers/expected" "$T/auto/consensus_auto.fa")" "0 2"
if cmp -s "$T/auto/umi1bins/ovlp.paf" "$T/auto/umi2bins/ovlp.paf"; then
    pass "reversing the bin preserves auto overlap order"
else
    fail "overlaps differ after reversing the bin"
fi

# How racon is called with the shipped settings: its options (-w: one window for the 900 bases) and
# the order of the reads. With other values a consensus comes out too, a slightly different one,
# which no other test would notice. A stand-in writes them down and hands the sequence back.
mkdir -p "$T/call/shim"
awk 'BEGIN { srand(1); for (i = 0; i < 900; i++) s = s substr("ACGT", int(rand() * 4) + 1, 1); q = s; gsub(/./, "I", q)
    n = split("r3 r1 r5 r2 r4", name, " "); for (i = 1; i <= n; i++) print "@" name[i] "\n" s "\n+\n" q }' > "$T/call/umi1bins.fastq"
printf '%s\n' '#!/bin/bash' \
    'echo "${@:1:$#-3} | $(cut -f 1 "${@:$#-1:1}" | xargs)" >> "$RACON_CALLS"; cat "${@:$#}"' > "$T/call/shim/racon"
chmod +x "$T/call/shim/racon"
RACON_CALLS="$T/call/calls" PATH="$T/call/shim:$PATH" LONGREAD_UMI_PATH="$PIPELINE_DIR/longread_umi_L3Rseq" \
    bash "$PIPELINE_DIR/longread_umi_L3Rseq/scripts/consensus_racon.sh" \
    -d "$T/call" -o "$T/called" -t 1 -r 1 -p 'lr:hq -f 50' > "$T/called.log" 2>&1
check_exact "racon is called with these options and this order of the reads" \
    "$(sort -u "$T/call/calls")" "-t 1 -m 8 -x -6 -g -8 -w 900 --no-trimming | r1 r2 r3 r4 r5"

# Step 05 can be invoked on external bins, skipping step 04. Racon
# identifies a read by its first header word. Never collapse duplicate IDs
# in seed selection or polish an incomplete record.
for fault in duplicate_id incomplete quality; do
    case "$fault" in
        duplicate_id) printf '@same 1\nACGT\n+\nIIII\n@same 2\nACGT\n+\nIIII\n' ;;
        incomplete) printf '@a\nACGT\n+\n' ;;
        quality) printf '@a\nACGT\n+\nIII\n' ;;
    esac > "$B/umi6bins.fastq"
    run_cons "bad_$fault"
    check_exact "$fault: failure / no sample FASTA / recorded seed error" \
        "$RC $(n_seqs "$T/bad_$fault/consensus_bad_$fault.fa") $(awk '$1=="umi6bins"{print $3}' "$T/bad_$fault/bins_failed.tsv")" "2 none gawk"
done

# The right sequences do not make a good racon when it fails afterwards or writes more than them.
echo "--- check_racon.sh ---"
printf '#!/bin/bash\nracon "$@"\nexit 23\n' > "$T/fails"
printf '#!/bin/bash\nracon "$@"\nprintf ">extra\\nACGT\\n"\n' > "$T/adds"
chmod +x "$T/fails" "$T/adds"
answers=$(for racon in racon "$T/fails" "$T/adds"; do
    bash "$SCRIPT_DIR/check_racon.sh" "$racon" 2> /dev/null && echo accepted || echo refused; done | xargs)
check_exact "racon of this image / with exit status 23 / with one more sequence" "$answers" "accepted refused refused"

echo ""
echo "========================================"
echo "Step 05 failure tests: $PASS passed, $FAIL failed"
echo "========================================"
[ "$FAIL" -eq 0 ]
