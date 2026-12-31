#!/bin/bash
# 06_extract.sh -- Target region extraction with cutadapt
# Called by L3Rseq dispatcher. Expects cutadaptenv conda env already activated.
# Requires: INPUT_DIR, OUTPUT_DIR, TARGET_FWD, TARGET_REV, ERROR_RATE, MIN_OVERLAP

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"

_process_sample_06() {
    local bname="$1" rpi_name="$2" rpi_dir="$3"
    local output_dir="$4" target_fwd="$5" target_rev="$6" error_rate="$7" min_overlap="$8"

    # Find consensus fasta -- longread_umi outputs consensus_*.fa
    local consensus_fa=""
    for f in "$rpi_dir"/consensus_*.fa "$rpi_dir"/consensus.fa; do
        if [ -f "$f" ]; then
            consensus_fa="$f"
            break
        fi
    done

    echo "  Processing $bname / $rpi_name ..."
    local odir="$output_dir/06_extract/$bname/$rpi_name"
    local prefix="${rpi_name}_"

    # cutadapt on one core: a consensus FASTA has thousands of records, and
    # starting a worker per CPU (--cores=0, until v1.2.10) took longer than
    # the search itself. The output is the same for any number of cores.
    if [ -n "$target_fwd" ]; then
        # Linked adapter: both forward and reverse primers required
        local adapter_spec="^${target_fwd}...${target_rev};min_overlap=${min_overlap}"

        # Extract with adapters retained (uncut)
        cutadapt --cores=1 --action=none --rc -e "$error_rate" --discard-untrimmed \
            -g "$adapter_spec" \
            -o "$odir/${prefix}extracted_uncut.fa" \
            "$consensus_fa" \
            > "$odir/${prefix}extracted_uncut.log"

        # Extract with adapters trimmed
        cutadapt --cores=1 --rc -e "$error_rate" --discard-untrimmed \
            -g "$adapter_spec" \
            -o "$odir/${prefix}extracted_trimmed.fa" \
            "$consensus_fa" \
            > "$odir/${prefix}extracted_trimmed.log"
    else
        # No forward primer: trim only the reverse (adapter) side.
        # All consensus reads are kept (no --discard-untrimmed).
        echo "    (no forward primer — trimming reverse adapter only)"

        cp "$consensus_fa" "$odir/${prefix}extracted_uncut.fa"

        cutadapt --cores=1 --rc -e "$error_rate" \
            -a "${target_rev}" \
            -o "$odir/${prefix}extracted_trimmed.fa" \
            "$consensus_fa" \
            > "$odir/${prefix}extracted_trimmed.log"
    fi
    finish_unit 06 "$output_dir" "$bname/$rpi_name"
}

# After a failed sample: remove what step 07 would read (the logs stay).
_process_sample_06_on_failure() {
    local bname="$1" rpi_name="$2" output_dir="$4"
    rm -f "$output_dir/06_extract/$bname/$rpi_name/${rpi_name}_extracted_uncut.fa" \
          "$output_dir/06_extract/$bname/$rpi_name/${rpi_name}_extracted_trimmed.fa"
}

run_step_06() {
    local input_dir="$1"
    local output_dir="$2"
    local target_fwd="$3"
    local target_rev="$4"
    local error_rate="$5"
    local min_overlap="$6"

    begin_step 06 "$output_dir" 05="$input_dir" -- target_fwd="$target_fwd" target_rev="$target_rev" \
        error_rate="$error_rate" target_min_overlap="$min_overlap" || return 1

    echo "[Step 06] Extracting target region ..."

    iterate_samples "$input_dir" _process_sample_06 \
        "$output_dir" "$target_fwd" "$target_rev" "$error_rate" "$min_overlap"

    # Summary: count extracted sequences per RPI
    local _unit _edir _bname _rname
    for _unit in ${L3R_UNITS[@]+"${L3R_UNITS[@]}"}; do
        _bname=${_unit%%/*} _rname=${_unit#*/}
        _edir="$output_dir/06_extract/$_unit"
        local _rpi_prefix="${_rname}_"
        if [ -f "$_edir/${_rpi_prefix}extracted_trimmed.fa" ]; then
            local _n
            _n=$(grep -c '^>' "$_edir/${_rpi_prefix}extracted_trimmed.fa" || true)
            echo "    $_bname/$_rname: $_n extracted"
            _summary_append "$output_dir" "$_bname" "$_rname" "06" "extracted_seqs" "$_n" || echo "  WARNING: Failed to write summary metric" >&2
        fi
    done
    report_failed_samples 06 || return 1
    echo "[Step 06] Done. Output in $output_dir/06_extract/"
}
