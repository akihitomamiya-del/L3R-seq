#!/bin/bash
# 10_export_csv.sh -- SAM-to-CSV conversion + quality report
# Called by the L3Rseq dispatcher and the Snakefile, both with the l3rseq_py
# env active (any python3 works: the export module needs no extra package).
# Requires: INPUT_DIR, OUTPUT_DIR

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"

# The CSV and the quality report of one sample are written by the Python
# module src/l3rseq/export_csv.py (standard library only). Until v1.2.3 an awk
# program and Python text inside this file did that work.

# Optional arguments 5 to 7: the run's count_pattern and introns settings
# (any text = set) and restore_clipped_ends (1 = on). They provide fallback
# columns for older empty SAMs without a step-09 schema.
_process_sample_10() {
    local bname="$1" rpi_name="$2" rpi_dir="$3"
    local output_dir="$4" count_pattern="${5:-}" introns="${6:-}" restore_ends="${7:-0}"
    local _empty_opt=()
    [ -n "$count_pattern" ] && _empty_opt+=(--secondary-count)
    [ -n "$introns" ] && _empty_opt+=(--splice-columns)
    [ "$restore_ends" = 1 ] && _empty_opt+=(--restored-columns)

    local corrected_sam="$rpi_dir/${rpi_name}_corrected.sam"
    local csv="$output_dir/10_csv/${bname}_${rpi_name}.csv"

    echo "  Exporting $bname / $rpi_name ..."

    # A problem in the SAM ends this sample with an error message (and the
    # step with exit status 1); until v1.2.3 a failing report was only a
    # warning that python3 is required, with the real message discarded.
    PYTHONPATH="$_L3RSEQ_SRC${PYTHONPATH:+:$PYTHONPATH}" python3 -m l3rseq.export_csv \
        --sam "$corrected_sam" \
        --csv "$csv" \
        --report "$output_dir/10_csv/${bname}_${rpi_name}_quality_report.txt" \
        --label "$bname / $rpi_name" ${_empty_opt[@]+"${_empty_opt[@]}"}
    finish_unit 10 "$output_dir" "$bname/$rpi_name"
}

# After a failed sample: remove its CSV and report.
_process_sample_10_on_failure() {
    local bname="$1" rpi_name="$2" output_dir="$4"
    rm -f "$output_dir/10_csv/${bname}_${rpi_name}.csv" \
          "$output_dir/10_csv/${bname}_${rpi_name}_quality_report.txt"
}

_primary_sam_totals_10() {
    # Older corrected and chimeric SAMs can still contain split mappings.
    # As in export_csv.py, skip flags 0x4, 0x100, 0x800 (portable awk).
    awk -F '\t' '
        /^@/ || int($2/4)%2 || int($2/256)%2 || int($2/2048)%2 { next }
        {
            n++
            for (i=12; i<=NF; i++)
                if ($i ~ /^EC:i:[0-9]+$/) { s += substr($i,6); break }
        }
        END { printf "%.0f %.0f\n", n, s }
    ' "$1"
}

run_step_10() {
    local input_dir="$1"
    local output_dir="$2"
    local count_pattern="${3:-}" introns="${4:-}" restore_ends="${5:-0}"

    begin_step 10 "$output_dir" 09="$input_dir" -- count_pattern="$count_pattern" introns="$introns" \
        restore_clipped_ends="$restore_ends" || return 1

    echo "[Step 10] Exporting CSV files ..."

    iterate_samples "$input_dir" _process_sample_10 "$output_dir" "$count_pattern" "$introns" "$restore_ends"

    # Summary: CSV rows + key stats from corrected SAM
    local _unit _cdir _bname _rname
    for _unit in ${L3R_UNITS[@]+"${L3R_UNITS[@]}"}; do
        _bname=${_unit%%/*} _rname=${_unit#*/}
        _cdir="$input_dir/$_unit"
        local _csv="$output_dir/10_csv/${_bname}_${_rname}.csv"
        if [ -f "$_csv" ]; then
            local _nrows
            _nrows=$(( $(wc -l < "$_csv") - 1 ))
            echo "    $_bname/$_rname: $_nrows rows exported"
            _summary_append "$output_dir" "$_bname" "$_rname" "10" "csv_rows" "$_nrows" || echo "  WARNING: Failed to write summary metric" >&2
        fi
        local _rpi_prefix="${_rname}_"
        local _sam="$_cdir/${_rpi_prefix}corrected.sam"
        if [ -f "$_sam" ]; then
            local _corrected _chimeric _ec_sum _totals
            _totals=$(_primary_sam_totals_10 "$_sam") || return 1
            read -r _corrected _ec_sum <<< "$_totals"
            _chimeric=0
            if [ -f "$_cdir/${_rpi_prefix}chimeric_rightclip.sam" ]; then
                _totals=$(_primary_sam_totals_10 "$_cdir/${_rpi_prefix}chimeric_rightclip.sam") || return 1
                _chimeric=${_totals%% *}
            fi
            _summary_append "$output_dir" "$_bname" "$_rname" "09" "corrected_reads" "$_corrected" || echo "  WARNING: Failed to write summary metric" >&2
            _summary_append "$output_dir" "$_bname" "$_rname" "09" "chimeric_clips" "$_chimeric" || echo "  WARNING: Failed to write summary metric" >&2
            _summary_append "$output_dir" "$_bname" "$_rname" "09" "total_editing_count" "$_ec_sum" || echo "  WARNING: Failed to write summary metric" >&2
        fi
    done
    report_failed_samples 10 || return 1
    echo "[Step 10] Done. Output in $output_dir/10_csv/"
}
