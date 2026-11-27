#!/bin/bash
# 01_concat.sh -- Concatenate per-barcode fastq.gz files
# Called by L3Rseq dispatcher. Expects: INPUT_DIR, OUTPUT_DIR, PREFIX (optional)
# No conda environment needed.

set -euo pipefail

run_step_01() {
    local input_dir="$1"
    local output_dir="$2"
    local prefix="${3:-}"

    mkdir -p "$output_dir/01_concat"

    echo "[Step 01] Concatenating fastq.gz files from $input_dir ..."

    ls -1 "$input_dir" | while read -r barcode_dir; do
        [ -d "$input_dir/$barcode_dir" ] || continue

        local n_files
        n_files=$(find "$input_dir/$barcode_dir" -maxdepth 1 -name '*fastq.gz' | wc -l)
        echo "  $barcode_dir: $n_files fastq.gz files"
        if [ "$n_files" -eq 0 ]; then
            # (`ls ... | wc -l` failed here under pipefail and stopped the
            # run without a message, also for the barcodes still to come.)
            echo "  WARNING: no *fastq.gz file in $input_dir/$barcode_dir, skipped" >&2
            continue
        fi

        local out_name
        if [ -n "$prefix" ]; then
            out_name="${prefix}_${barcode_dir}"
        else
            out_name="$barcode_dir"
        fi

        cat "$input_dir/$barcode_dir"/*fastq.gz \
            > "$output_dir/01_concat/${out_name}.fastq.gz"

    done

    if ! compgen -G "$output_dir/01_concat/*.fastq.gz" > /dev/null; then
        echo "[Step 01] ERROR: no reads found. --input must contain one folder per barcode, each with *fastq.gz files (got: $input_dir)" >&2
        return 1
    fi

    echo "[Step 01] Done. Output in $output_dir/01_concat/"

    # Summary: count reads per barcode
    for _fq in "$output_dir"/01_concat/*.fastq.gz; do
        [ -f "$_fq" ] || continue
        local _bn
        _bn=$(basename "$_fq" .fastq.gz)
        local _nreads
        _nreads=$(gzip -dc "$_fq" | awk 'NR%4==1' | wc -l)
        local _size
        _size=$(du -h "$_fq" | cut -f1)
        echo "    $_bn: $_nreads reads ($_size)"
        _summary_append "$output_dir" "$_bn" "-" "01" "reads" "$_nreads" || echo "  WARNING: Failed to write summary metric" >&2
    done
}
