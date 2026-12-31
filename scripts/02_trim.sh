#!/bin/bash
# 02_trim.sh -- 3-pass adapter trimming with cutadapt
# Called by L3Rseq dispatcher. Expects conda env already activated.
# Requires: INPUT_DIR, OUTPUT_DIR, ADAPTER_FWD, ADAPTER_REV, ADAPTER_TRIM3, ERROR_RATE

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"

run_step_02() {
    local input_dir="$1"
    local output_dir="$2"
    local adapter_fwd="$3"
    local adapter_rev="$4"
    local adapter_trim3="$5"
    local error_rate="$6"

    begin_step 02 "$output_dir" 01="$input_dir" -- adapter_fwd="$adapter_fwd" \
        adapter_rev="$adapter_rev" adapter_trim3="$adapter_trim3" error_rate="$error_rate" || return 1

    local _cores fname fq odir
    _cores=$(cutadapt_cores)
    echo "[Step 02] Trimming fastq files from $input_dir (cutadapt on $_cores cores) ..."

    for fname in ${L3R_UNITS[@]+"${L3R_UNITS[@]}"}; do
        fq="$input_dir/$fname.fastq.gz"
        odir="$output_dir/02_trim/$fname"

        echo "  Processing $fname ..."

        # Pass 1: Discard reads with two 3' adapters in the same direction
        cutadapt_long_reads --cores="$_cores" --rc -e "$error_rate" --discard-trimmed \
            -g "${adapter_fwd}...${adapter_fwd}" \
            -o "$odir/${fname}_trim1.fastq.gz" \
            "$fq" \
            > "$odir/${fname}_trim1_report.log"

        # Pass 2: Discard reads with two 3' adapters in the opposite direction
        cutadapt_long_reads --cores="$_cores" --rc -e "$error_rate" --discard-trimmed \
            -g "${adapter_fwd}...${adapter_rev}" \
            -o "$odir/${fname}_trim2.fastq.gz" \
            "$odir/${fname}_trim1.fastq.gz" \
            > "$odir/${fname}_trim2_report.log"

        # Pass 3: Discard reads with no detectable 3' adapter
        cutadapt_long_reads --cores="$_cores" --action=none -e "$error_rate" --rc --discard-untrimmed \
            -a "$adapter_trim3" \
            -o "$odir/${fname}_trim3.fastq.gz" \
            "$odir/${fname}_trim2.fastq.gz" \
            > "$odir/${fname}_trim3_report.log"
        if [ ! -s "$odir/${fname}_trim3.fastq.gz" ]; then
            echo "ERROR: Missing cutadapt output for $fname" >&2
            return 1
        fi
        finish_unit 02 "$output_dir" "$fname" || return 1
    done

    # Summary: parse trim3 cutadapt report for reads in/out
    local _bn _odir
    for _bn in ${L3R_UNITS[@]+"${L3R_UNITS[@]}"}; do
        _odir="$output_dir/02_trim/$_bn"
        # Reads of the library = reads that pass 1 was given. Step 01 used to
        # decompress every file once more only to count them (as long as the
        # copy took 0.07 s, the count took 7 s for a file of 195 MB).
        local _log1="$_odir/${_bn}_trim1_report.log"
        if [ -f "$_log1" ]; then
            local _n01
            _n01=$(grep -m1 'Total reads processed' "$_log1" | grep -oE '[0-9,]+' | tr -d ',' || true)
            _n01=${_n01:-0}
            echo "    $_bn: $_n01 reads in the library"
            _summary_append "$output_dir" "$_bn" "-" "01" "reads" "$_n01" || echo "  WARNING: Failed to write summary metric" >&2
        fi
        local _log="$_odir/${_bn}_trim3_report.log"
        if [ -f "$_log" ]; then
            local _in _out _pct
            # `|| true` and the defaults: for a barcode without reads cutadapt
            # writes only "No reads processed!", and the failing grep stopped
            # the run without a message.
            _in=$(grep -m1 'Total reads processed' "$_log" | grep -oE '[0-9,]+' | tr -d ',' || true)
            _out=$(grep -m1 'Reads written' "$_log" | grep -oE '[0-9,]+' | head -1 | tr -d ',' || true)
            _in=${_in:-0}; _out=${_out:-0}
            _pct=$(( _out * 100 / (_in > 0 ? _in : 1) ))
            echo "    $_bn: ${_in:-?} → ${_out:-?} reads after trimming (${_pct}%)"
            _summary_append "$output_dir" "$_bn" "-" "02" "reads_in" "${_in:-0}" || echo "  WARNING: Failed to write summary metric" >&2
            _summary_append "$output_dir" "$_bn" "-" "02" "reads_out" "${_out:-0}" || echo "  WARNING: Failed to write summary metric" >&2
        fi
    done
    echo "[Step 02] Done. Output in $output_dir/02_trim/"
}
