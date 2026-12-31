#!/bin/bash
# filter.sh -- Pre-filter reads by rough mapping (optional)
# Called by L3Rseq dispatcher. Expects NanoporeMap conda env already activated.
# Requires: INPUT_DIR, OUTPUT_DIR, REF_FILE, MAP_PRESET

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"

run_step_filter() {
    local input_dir="$1"
    local output_dir="$2"
    local ref_file="$3"
    local preset="${4:-lr:hq}"
    local -a preset_args
    read -r -a preset_args <<< "$preset"

    if [ ! -f "$ref_file" ]; then
        echo "ERROR: --ref file not found: $ref_file" >&2
        return 1
    fi
    begin_step filter "$output_dir" 03="$input_dir" -- prefilter_ref="$ref_file" \
        prefilter_preset="$preset" || return 1

    echo "[Filter] Pre-filtering reads by mapping to reference ..."

    local bname fq fname
    for bname in ${L3R_UNITS[@]+"${L3R_UNITS[@]}"}; do
        local total=0
        local mapped=0

        for fq in "$input_dir/$bname"/*.fastq; do
            [ -f "$fq" ] || continue
            fname=$(basename "$fq")

            # Skip the reads without an RPI
            is_unassigned_fastq "$bname" "$fname" && continue

            # Skip empty files (e.g. RPIs with no assigned reads)
            [ ! -s "$fq" ] && continue

            local count_before
            count_before=$(( $(wc -l < "$fq") / 4 ))
            total=$((total + count_before))

            # Map with minimap2, extract mapped reads, convert back to fastq
            # (No trap for the temporary files: it would replace the one of `L3Rseq run`.)
            local tmp_sam rc=0
            tmp_sam=$(mktemp)
            minimap2 -ax "${preset_args[@]}" "$ref_file" "$fq" 2> "$tmp_sam.log" > "$tmp_sam" || rc=$?

            # Extract mapped reads as fastq
            # Primary alignments only (0x904 = unmapped|secondary|supplementary).
            # -F 4 alone also emitted secondary/supplementary records, i.e. extra
            # (and, for supplementary, hard-clipped partial) copies of the same read.
            [ "$rc" -ne 0 ] || samtools fastq -F 0x904 "$tmp_sam" \
                > "$output_dir/filter/$bname/$fname" 2>> "$tmp_sam.log" || rc=$?
            if [ "$rc" -ne 0 ]; then
                cat "$tmp_sam.log" >&2
                rm -f "$tmp_sam" "$tmp_sam.log"
                echo "ERROR: the filter failed for $fq (map_preset '$preset', exit status $rc)" >&2
                return 1
            fi

            local count_after
            count_after=$(( $(wc -l < "$output_dir/filter/$bname/$fname") / 4 ))
            mapped=$((mapped + count_after))

            rm -f "$tmp_sam" "$tmp_sam.log"
        done

        echo "  $bname: $mapped / $total reads mapped (on-target)" \
            > "$output_dir/filter/$bname/${bname}_filter_report.log"
        echo "  $bname: $mapped / $total reads on-target"
        finish_unit filter "$output_dir" "$bname" || return 1
    done

    echo "[Filter] Done. Output in $output_dir/filter/"
}
