#!/bin/bash
# 01_concat.sh -- Concatenate per-barcode fastq.gz files
# Called by L3Rseq dispatcher. Expects: INPUT_DIR, OUTPUT_DIR, PREFIX (optional)
# No conda environment needed.

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"

run_step_01() {
    local input_dir="$1"
    local output_dir="$2"
    local prefix="${3:-}"

    if [[ "$prefix" == */* || "$prefix" == .* ]]; then
        echo "ERROR: --prefix must be a visible filename prefix without slashes" >&2
        return 1
    fi
    begin_step 01 "$output_dir" raw="$input_dir" -- prefix="$prefix" || return 1

    echo "[Step 01] Concatenating fastq.gz files from $input_dir ..."

    # The size only. The reads are counted by step 02, which reads every file
    # anyway (first cutadapt report; step 02 also writes the "01 reads" line of
    # the summary). Until v1.2.10 every file was decompressed here once more only
    # for that number.
    local out_name out_fq
    local -a parts
    for out_name in ${L3R_UNITS[@]+"${L3R_UNITS[@]}"}; do
        parts=("$input_dir/${out_name#"${prefix:+${prefix}_}"}"/*fastq.gz)
        out_fq="$output_dir/01_concat/$out_name.fastq.gz"
        cat "${parts[@]}" > "$out_fq" || { rm -f "$out_fq"; return 1; }
        finish_unit 01 "$output_dir" "$out_name" || return 1
        echo "    $out_name: ${#parts[@]} fastq.gz files, $(du -h "$out_fq" | cut -f1)"
    done
    echo "[Step 01] Done. Output in $output_dir/01_concat/"
}
