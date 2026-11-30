#!/bin/bash
# discover_introns.sh -- Discover candidate introns from mapped SAM files
# Called by L3Rseq discover-introns subcommand.
#
# Scans mapped SAM files for clusters of large deletions that indicate
# intron splicing. Outputs a candidate BED file and human-readable report.
#
# Requires: INPUT_DIR (07_map output), OUTPUT_DIR
# Run with the l3rseq_py env active (any python3 works: the module
# src/l3rseq/discover_introns.py needs no extra package).

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
_DISCOVER_SRC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../src" && pwd)"

run_discover_introns() {
    local input_dir="$1"
    local output_dir="$2"
    local min_del_len="${3:-50}"       # minimum deletion length to consider
    local min_support_pct="${4:-5}"    # minimum % of reads supporting a candidate
    local boundary_tolerance="${5:-10}" # max bp deviation for clustering boundaries

    mkdir -p "$output_dir"

    echo "[discover-introns] Scanning mapped SAMs for candidate introns ..."

    for barcode_dir in "$input_dir"/*/; do
        [ -d "$barcode_dir" ] || continue

        local bname
        bname=$(basename "$barcode_dir")

        for rpi_dir in "$barcode_dir"/*/; do
            [ -d "$rpi_dir" ] || continue

            local rpi_name
            rpi_name=$(basename "$rpi_dir")

            local input_sam="$rpi_dir/${rpi_name}_mapped_only.sam"
            if [ ! -f "$input_sam" ]; then
                echo "  WARNING: No ${rpi_name}_mapped_only.sam in $bname/$rpi_name, skipping (run step 07 first)"
                continue
            fi

            echo "  Processing $bname / $rpi_name ..."

            local bed_file="$output_dir/${bname}_${rpi_name}_candidate_introns.bed"
            local report_file="$output_dir/${bname}_${rpi_name}_intron_discovery_report.txt"

            # Collect the large deletions, group them and judge each group:
            # src/l3rseq/discover_introns.py (Python text inside this file
            # until v1.2.3; same output).
            PYTHONPATH="$_DISCOVER_SRC_DIR${PYTHONPATH:+:$PYTHONPATH}" python3 -m l3rseq.discover_introns \
                --sam "$input_sam" \
                --bed "$bed_file" \
                --report "$report_file" \
                --label "$bname / $rpi_name" \
                --min-del-length "$min_del_len" \
                --min-support-pct "$min_support_pct" \
                --boundary-tolerance "$boundary_tolerance"

            if [ -f "$report_file" ]; then
                echo ""
                cat "$report_file"
                echo ""
            fi

        done
    done

    echo "[discover-introns] Done. Output in $output_dir/"
}
