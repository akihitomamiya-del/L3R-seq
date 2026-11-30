#!/bin/bash
# 10_export_csv.sh -- SAM-to-CSV conversion + quality report
# Called by the L3Rseq dispatcher and the Snakefile, both with the l3rseq_py
# env active (any python3 works: the export module needs no extra package).
# Requires: INPUT_DIR, OUTPUT_DIR

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"

# The CSV and the quality report of one sample are written by the Python
# module src/l3rseq/export_csv.py (standard library only). Until v1.2.3 an awk
# program and Python text inside this file did that work; the output is the
# same (tests/benchmarks/diff_step10.sh compares the two).
_STEP10_SRC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../src" && pwd)"

_process_sample_10() {
    local bname="$1" rpi_name="$2" rpi_dir="$3"
    local output_dir="$4"

    local corrected_sam="$rpi_dir/${rpi_name}_corrected.sam"
    require_input "$corrected_sam" "$bname" "$rpi_name" "09" || return 0

    echo "  Exporting $bname / $rpi_name ..."

    # A problem in the SAM ends this sample with an error message (and the
    # step with exit status 1); until v1.2.3 a failing report was only a
    # warning that python3 is required, with the real message discarded.
    PYTHONPATH="$_STEP10_SRC_DIR${PYTHONPATH:+:$PYTHONPATH}" python3 -m l3rseq.export_csv \
        --sam "$corrected_sam" \
        --csv "$output_dir/10_csv/${bname}_${rpi_name}.csv" \
        --report "$output_dir/10_csv/${bname}_${rpi_name}_quality_report.txt" \
        --label "$bname / $rpi_name"
}

# After a failed sample: remove its CSV and report.
_process_sample_10_on_failure() {
    local bname="$1" rpi_name="$2" output_dir="$4"
    rm -f "$output_dir/10_csv/${bname}_${rpi_name}.csv" \
          "$output_dir/10_csv/${bname}_${rpi_name}.csv.tmp" \
          "$output_dir/10_csv/${bname}_${rpi_name}_quality_report.txt"
}

run_step_10() {
    local input_dir="$1"
    local output_dir="$2"

    mkdir -p "$output_dir/10_csv"

    echo "[Step 10] Exporting CSV files ..."

    iterate_samples "$input_dir" _process_sample_10 "$output_dir"

    # Summary: CSV rows + key stats from corrected SAM
    for _cdir in "$input_dir"/*/*; do
        [ -d "$_cdir" ] || continue
        local _bname _rname
        _bname=$(basename "$(dirname "$_cdir")")
        _rname=$(basename "$_cdir")
        local _csv="$output_dir/10_csv/${_bname}_${_rname}.csv"
        if [ -f "$_csv" ]; then
            local _nrows _ec_total
            _nrows=$(( $(wc -l < "$_csv") - 1 ))
            echo "    $_bname/$_rname: $_nrows rows exported"
            _summary_append "$output_dir" "$_bname" "$_rname" "10" "csv_rows" "$_nrows" || echo "  WARNING: Failed to write summary metric" >&2
        fi
        local _rpi_prefix="${_rname}_"
        local _sam="$_cdir/${_rpi_prefix}corrected.sam"
        if [ -f "$_sam" ]; then
            local _corrected _abnormal _ec_sum
            # `|| true`: grep exits 1 when it counts 0 lines (a sample with no
            # corrected read), which stopped the run after all CSVs were written.
            _corrected=$(grep -cv '^@' "$_sam" || true)
            _chimeric=0
            if [ -f "$_cdir/${_rpi_prefix}chimeric_rightclip.sam" ]; then
                _chimeric=$(grep -cv '^@' "$_cdir/${_rpi_prefix}chimeric_rightclip.sam" 2>/dev/null) || _chimeric=0
            fi
            _ec_sum=$(awk '!/^@/ { line = $0
                    while (match(line, /EC:i:[0-9]+/)) {
                        s += substr(line, RSTART + 5, RLENGTH - 5)
                        line = substr(line, RSTART + RLENGTH)
                    } }
                END { printf "%.0f\n", s }' "$_sam")
            _summary_append "$output_dir" "$_bname" "$_rname" "09" "corrected_reads" "$_corrected" || echo "  WARNING: Failed to write summary metric" >&2
            _summary_append "$output_dir" "$_bname" "$_rname" "09" "chimeric_clips" "$_chimeric" || echo "  WARNING: Failed to write summary metric" >&2
            _summary_append "$output_dir" "$_bname" "$_rname" "09" "total_editing_count" "$_ec_sum" || echo "  WARNING: Failed to write summary metric" >&2
        fi
    done
    report_failed_samples 10 || return 1
    echo "[Step 10] Done. Output in $output_dir/10_csv/"
}
