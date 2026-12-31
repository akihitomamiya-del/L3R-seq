#!/bin/bash
# 05_consensus.sh -- Racon-based consensus calling via longread_umi
# Called by L3Rseq dispatcher. Expects longread_umi conda env already activated.
# Requires: INPUT_DIR, OUTPUT_DIR, THREADS, ROUNDS, PRESET
# Optional: KEEP_INTERMEDIATES (0=clean per-bin dirs after consensus, 1=keep all)
#           RACON_ARGS (extra racon arguments for every polishing round,
#           e.g. "--no-trimming"; empty = racon defaults)
#           WINDOW (racon window: "auto" (default) or a number of bases;
#           500 = the windows of v1.2.10 and earlier)
#           RUN_VOTE (1 (default) = runs of one base get the median length of
#           the reads of the bin, where more than half of these have the pure
#           run; 0 = as racon wrote them)

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
_STEP05_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

_process_sample_05() {
    local bname="$1" rpi_name="$2" rpi_dir="$3"
    local output_dir="$4" threads="$5" rounds="$6" preset="$7" keep_intermediates="$8"
    local racon_args="$9" window="${10}" run_vote="${11}"
    local cluster_dir="$rpi_dir/UMIclusterfull"
    local odir="$output_dir/05_consensus/$bname/$rpi_name"
    local racon_opt=() rc=0
    [ -z "$racon_args" ] || racon_opt=(-a "$racon_args")

    echo "  Processing $bname / $rpi_name ..."
    python3 "$_STEP05_DIR/consensus_manifest.py" check "$cluster_dir"

    # Prefer workspace source (longread_umi_L3Rseq/) over conda env copy,
    # so fixes take effect without rebuilding the Docker image.
    local base="$_STEP05_DIR/../longread_umi_L3Rseq"
    [ -f "$base/scripts/consensus_racon.sh" ] || base="$CONDA_PREFIX/longread_umi"

    # The script ends with a status other than 0 when minimap2, racon or gawk
    # failed for a bin (after the other bins are done; the reasons are in
    # bins_failed.tsv, which stays in the folder).
    LONGREAD_UMI_PATH="${LONGREAD_UMI_PATH:-$base}" \
        bash "$base/scripts/consensus_racon.sh" \
        -d "$cluster_dir" \
        -o "$odir" \
        -t "$threads" \
        -r "$rounds" \
        -p "$preset" \
        -w "$window" \
        ${racon_opt[@]+"${racon_opt[@]}"} || rc=$?

    # Cleanup per-bin intermediates (ovlp.paf, *_centroids.fa, per-bin dirs)
    # The merged consensus_*.fa is the only output needed by step 06.
    if [ "$keep_intermediates" -eq 0 ] && [ -d "$odir" ]; then
        find "$odir" -mindepth 1 -maxdepth 1 -type d -exec rm -rf {} +
    fi
    if [ "$rc" -ne 0 ]; then
        echo "  ERROR: $bname/$rpi_name: consensus failed (exit status $rc). See above and any bins_failed.tsv in $odir." >&2
        return 1
    fi

    # Runs of one base (10 bases or more, in practice the poly(A) tail) get the
    # median length of the reads of the bin. racon writes such a run longer than
    # the reads have it, the more so the longer the run and the more reads, and
    # its length changed with the order of the reads
    # (src/l3rseq/homopolymer_vote.py). The changed runs are listed in
    # runs_set_to_read_median.tsv. All others stay as they are and are listed in
    # runs_left_open.tsv: nothing but the length of a pure run is changed.
    # run_vote 0 = the runs as racon wrote them (v1.2.10).
    local fa voted n_seq n_set n_open
    fa=$(find "$odir" -maxdepth 1 -name 'consensus_*.fa' | sort | awk 'NR == 1')
    if [ "$run_vote" = 1 ] && [ -n "$fa" ] && [ -s "$fa" ]; then
        voted=$(PYTHONPATH="$_L3RSEQ_SRC${PYTHONPATH:+:$PYTHONPATH}" python3 -m l3rseq.homopolymer_vote \
            --consensus "$fa" --bins "$cluster_dir" --out "$fa" \
            --changes "$odir/runs_set_to_read_median.tsv" \
            --open "$odir/runs_left_open.tsv" \
            --ends "$odir/ends_set_to_reads.tsv" --threads "$threads")
        IFS=$'\t' read -r n_seq n_set n_open <<< "$voted"
        echo "    $bname/$rpi_name: a single-base run set to the median of the reads in $n_set of $n_seq sequences; $n_open run(s) left as racon wrote them (runs_left_open.tsv)"
    fi

    # Independently reconcile input names and sizes against the final FASTA and
    # the no-consensus table, before the bins may be deleted.
    local counts n_bins n_cons n_lost
    counts=$(python3 "$_STEP05_DIR/consensus_manifest.py" finish "$cluster_dir" "$odir")
    read -r n_bins n_cons <<< "$counts"
    n_lost=$(( n_bins - n_cons ))
    if [ $(( n_lost * 20 )) -gt "$n_bins" ]; then
        echo "  WARNING: $bname/$rpi_name: $n_lost of $n_bins UMI bins gave no consensus sequence although every tool call succeeded (more than 5%; see bins_no_consensus.tsv)" >&2
    elif [ "$n_lost" -gt 0 ]; then
        echo "    $bname/$rpi_name: $n_lost of $n_bins UMI bins gave no consensus sequence (bins_no_consensus.tsv)"
    fi
    if [ "$n_cons" -eq 0 ]; then
        # No bin, or no bin whose reads gave a consensus (a failed tool is an error above).
        echo "  WARNING: $bname/$rpi_name: 0 consensus sequences" >&2
    fi
    finish_unit 05 "$output_dir" "$bname/$rpi_name"
    _summary_append "$output_dir" "$bname" "$rpi_name" "05" "consensus_seqs" "$n_cons" || echo "  WARNING: Failed to write summary metric" >&2
    echo "    $bname/$rpi_name: $n_cons consensus sequences"
}

# After a failed sample: no consensus of it for step 06 or the user. The table of
# reasons stays.
_process_sample_05_on_failure() {
    local bname="$1" rpi_name="$2" output_dir="$4"
    rm -f "$output_dir/05_consensus/$bname/$rpi_name"/consensus_*.fa
}

run_step_05() {
    local input_dir="$1"
    local output_dir="$2"
    local threads="$3"
    local rounds="$4"
    local preset="$5"
    local keep_intermediates="${6:-0}"
    local racon_args="${7:-}"
    local window="${8:-auto}"
    local run_vote="${9:-1}"

    begin_step 05 "$output_dir" 04="$input_dir" -- consensus_rounds="$rounds" consensus_preset="$preset" \
        consensus_racon_args="$racon_args" consensus_window="$window" consensus_run_vote="$run_vote" || return 1

    echo "[Step 05] Generating consensus sequences ..."
    echo "  minimap2 settings: -x $preset"
    [ -z "$racon_args" ] || echo "  racon extra arguments: $racon_args"
    echo "  racon window: $window"
    [ "$run_vote" != 1 ] || echo "  runs of one base: median length of the reads of the bin"

    iterate_samples "$input_dir" _process_sample_05 "$output_dir" "$threads" "$rounds" "$preset" \
        "$keep_intermediates" "$racon_args" "$window" "$run_vote"
    report_failed_samples 05 || return 1
    echo "[Step 05] Done. Output in $output_dir/05_consensus/"
}
