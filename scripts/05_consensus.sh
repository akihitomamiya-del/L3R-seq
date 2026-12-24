#!/bin/bash
# 05_consensus.sh -- Racon-based consensus calling via longread_umi
# Called by L3Rseq dispatcher. Expects longread_umi conda env already activated.
# Requires: INPUT_DIR, OUTPUT_DIR, THREADS, ROUNDS, PRESET
# Optional: KEEP_INTERMEDIATES (0=clean per-bin dirs after consensus, 1=keep all)
#           RACON_ARGS (extra racon arguments for every polishing round,
#           e.g. "--no-trimming"; empty = racon defaults)

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"

run_step_05() {
    local input_dir="$1"
    local output_dir="$2"
    local threads="$3"
    local rounds="$4"
    local preset="$5"
    local keep_intermediates="${6:-0}"
    local racon_args="${7:-}"
    local _racon_opt=()
    [ -n "$racon_args" ] && _racon_opt=(-a "$racon_args")

    mkdir -p "$output_dir/05_consensus"

    echo "[Step 05] Generating consensus sequences ..."
    echo "  minimap2 settings: -x $preset"
    [ -n "$racon_args" ] && echo "  racon extra arguments: $racon_args"
    local _step05_count=0

    # Prefer workspace source (longread_umi_L3Rseq/) over conda env copy,
    # so fixes take effect without rebuilding the Docker image.
    local _script_dir
    _script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    local _cons_script="$_script_dir/../longread_umi_L3Rseq/scripts/consensus_racon.sh"
    local _longread_umi_path="$_script_dir/../longread_umi_L3Rseq"
    if [ ! -f "$_cons_script" ]; then
        _cons_script="$CONDA_PREFIX/longread_umi/scripts/consensus_racon.sh"
        _longread_umi_path="$CONDA_PREFIX/longread_umi"
    fi

    for barcode_dir in "$input_dir"/*/; do
        [ -d "$barcode_dir" ] || continue

        local bname
        bname=$(basename "$barcode_dir")

        for rpi_dir in "$barcode_dir"/*/; do
            [ -d "$rpi_dir" ] || continue

            local rpi_name
            rpi_name=$(basename "$rpi_dir")

            local _cons_dir="$output_dir/05_consensus/$bname/$rpi_name"

            # Resume support: skip RPIs that already completed.
            # Checked BEFORE UMIclusterfull — after cleanup, UMIclusterfull
            # is gone but .done proves the consensus FASTA was already built.
            if [ -f "$_cons_dir/.done" ]; then
                echo "  Skipping $bname / $rpi_name (already complete)"
                continue
            fi

            local cluster_dir="$rpi_dir/UMIclusterfull"
            if [ ! -d "$cluster_dir" ]; then
                echo "  WARNING: No UMIclusterfull directory in $bname/$rpi_name, skipping (run step 04 first)"
                continue
            fi

            # Clean up any partial output from an interrupted run
            rm -rf "$_cons_dir"

            _step05_count=$((_step05_count + 1))
            echo "  Processing $bname / $rpi_name ..."
            mkdir -p "$output_dir/05_consensus/$bname"

            LONGREAD_UMI_PATH="${LONGREAD_UMI_PATH:-$_longread_umi_path}" \
                bash "$_cons_script" \
                -d "$cluster_dir" \
                -o "$_cons_dir" \
                -t "$threads" \
                -r "$rounds" \
                -p "$preset" \
                ${_racon_opt[@]+"${_racon_opt[@]}"}

            # Cleanup per-bin intermediates (ovlp.paf, *_centroids.fa, per-bin dirs)
            # The merged consensus_*.fa is the only output needed by step 06.
            if [ "$keep_intermediates" -eq 0 ]; then
                find "$_cons_dir" -mindepth 1 -maxdepth 1 -type d -exec rm -rf {} +
            fi

            # Mark complete AFTER cleanup — this is the resume marker. Not when
            # there were bins but no consensus sequence came out (racon failed
            # for every bin, e.g. a wrong consensus_racon_args): the sample
            # must be redone on the next run, and `L3Rseq run` keeps its bins.
            local _n_bins _n_cons
            _n_bins=$(find "$cluster_dir" -name '*bins.fastq' 2>/dev/null | wc -l)
            _n_cons=$(cat "$_cons_dir"/consensus_*.fa 2>/dev/null | grep -c '^>' || true)
            if [ "$_n_bins" -gt 0 ] && [ "${_n_cons:-0}" -eq 0 ]; then
                echo "  WARNING: $bname/$rpi_name: no consensus sequence from $_n_bins UMI bin(s); not marked complete" >&2
            else
                touch "$_cons_dir/.done"
                # A few bins without a consensus are normal (in the real runs
                # checked for v1.2.3: 216 of 2.24 million bins, at most 0.5%
                # of a sample). They used to disappear without a word. Many
                # of them point to a failing tool (racon or minimap2 killed).
                local _n_lost=$(( _n_bins - ${_n_cons:-0} ))
                if [ "$_n_lost" -gt 0 ]; then
                    if [ $(( _n_lost * 20 )) -gt "$_n_bins" ]; then
                        echo "  WARNING: $bname/$rpi_name: $_n_lost of $_n_bins UMI bins gave no consensus sequence (more than 5%; a tool may have failed - re-run with --verbose to see tool errors)" >&2
                    else
                        echo "    $bname/$rpi_name: $_n_lost of $_n_bins UMI bins gave no consensus sequence"
                    fi
                fi
            fi

        done
    done

    if [ "$_step05_count" -eq 0 ]; then
        echo "  WARNING: No UMI bins found in $input_dir. Check step 04 output." >&2
    fi

    # Summary: count consensus sequences per RPI
    for _cdir in "$output_dir"/05_consensus/*/*; do
        [ -d "$_cdir" ] || continue
        local _bname _rname
        _bname=$(basename "$(dirname "$_cdir")")
        _rname=$(basename "$_cdir")
        local _fa
        _fa=$(find "$_cdir" -maxdepth 1 -name 'consensus_*.fa' 2>/dev/null | head -1)
        if [ -n "$_fa" ] && [ -f "$_fa" ]; then
            local _ncons
            _ncons=$(grep -c '^>' "$_fa" || true)
            echo "    $_bname/$_rname: $_ncons consensus sequences"
            if [ "$_ncons" -eq 0 ]; then
                # Step 04 produced bins for this RPI, so zero consensus means racon
                # failed on every bin (e.g. bad racon arguments); tool stderr is
                # hidden unless --verbose.
                echo "  WARNING: $_bname/$_rname: 0 consensus sequences from its UMI bins - racon likely failed (re-run with --verbose to see tool errors)" >&2
            fi
            _summary_append "$output_dir" "$_bname" "$_rname" "05" "consensus_seqs" "$_ncons" || echo "  WARNING: Failed to write summary metric" >&2
        fi
    done
    echo "[Step 05] Done. Output in $output_dir/05_consensus/"
}
