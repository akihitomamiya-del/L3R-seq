#!/bin/bash
# 08_variants.sh -- Variant calling with LoFreq + bcftools filtering
# Called by L3Rseq dispatcher. Expects LoFreq conda env already activated.
# Requires: INPUT_DIR, OUTPUT_DIR, REF_FILE, MIN_AF, PATTERN
# Optional: LOFREQ_ARGS (extra `lofreq call` arguments, e.g. "--no-baq")

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"

_process_sample_08() {
    local bname="$1" rpi_name="$2" rpi_dir="$3"
    local output_dir="$4" ref_file="$5" min_af="$6" _var_regex="$7" _pattern_label="$8"
    local _lofreq_args="${9:-}"
    local _lofreq_opt=()
    [ -n "$_lofreq_args" ] && read -r -a _lofreq_opt <<< "$_lofreq_args"

    local sort_bam="$rpi_dir/${rpi_name}_aligned.sort.bam"
    require_input "$sort_bam" "$bname" "$rpi_name" "07" || return 0

    echo "  Processing $bname / $rpi_name ..."
    local odir="$output_dir/08_variants/$bname/$rpi_name"
    mkdir -p "$odir"

    # Call variants with LoFreq. --force-overwrite: without it LoFreq refuses
    # to replace an existing variants.vcf ("Cowardly refusing to overwrite"),
    # so re-running step 08 in an existing output directory always failed.
    # LoFreq's messages are shown only when it fails (it is noisy otherwise).
    # Only the last lines are kept, in a file: reads without base qualities
    # (consensus FASTA -> quality 255) make LoFreq print one "Base quality above
    # allowed maximum" warning per base, gigabytes for one sample. Held in a
    # shell variable, that stopped bash for good once it passed 2 GB (seen on
    # PB250723 ccmC barcode18_RPI_22, 2026-11-30).
    local _lofreq_errf="$odir/lofreq.stderr.tail"
    if ! { lofreq call --force-overwrite ${_lofreq_opt[@]+"${_lofreq_opt[@]}"} -f "$ref_file" \
        -o "$odir/variants.vcf" \
        "$sort_bam" 2>&1 >&3 \
        | { grep -v -F 'Base quality above allowed maximum' || true; } \
        | tail -n 5 > "$_lofreq_errf"; } 3>&1; then
        echo "  ERROR: lofreq failed for $bname/$rpi_name" >&2
        [ -s "$_lofreq_errf" ] && sed 's/^/    lofreq: /' "$_lofreq_errf" >&2
        rm -f "$_lofreq_errf"
        return 1
    fi
    rm -f "$_lofreq_errf"

    # LoFreq writes a VCFv4.0 header without ##contig lines, so htslib warns
    # for every sample ("Contig ... is not defined in the header", and from
    # htslib 1.24 also "Missing headers may cause later processing to fail").
    # Filter a temporary copy that has the contig lines from the reference
    # index; variants.vcf itself stays exactly as LoFreq wrote it. If the
    # index is missing or reheader fails, filter variants.vcf as before.
    local _vcf="$odir/variants.vcf"
    local _vcf_contigs="$odir/.variants.contigs.vcf"
    if [ -f "${ref_file}.fai" ] && \
        bcftools reheader --fai "${ref_file}.fai" -o "$_vcf_contigs" "$odir/variants.vcf"; then
        _vcf="$_vcf_contigs"
    fi

    # Filter for the specified editing pattern. grep's exit status 1 (no
    # variant of the pattern) is not an error; a failing bcftools is. (Until
    # v1.2.2 a trailing `|| true` hid both.)
    bcftools view --no-header -i "AF > $min_af" "$_vcf" | \
        awk '{print $2 $4 $5}' | \
        { grep -E "$_var_regex" || [ $? -eq 1 ]; } \
        > "$odir/observed_variants.txt"
    rm -f "$_vcf_contigs"
}

# After a failed sample: remove its variant files, so that step 09 does not
# use the list of an earlier run.
_process_sample_08_on_failure() {
    local bname="$1" rpi_name="$2" output_dir="$4"
    local odir="$output_dir/08_variants/$bname/$rpi_name"
    rm -f "$odir/variants.vcf" "$odir/observed_variants.txt" "$odir/.variants.contigs.vcf"
}

run_step_08() {
    local input_dir="$1"
    local output_dir="$2"
    local ref_file="$3"
    local min_af="$4"
    local pattern="$5"
    local lofreq_args="${6:-}"

    mkdir -p "$output_dir/08_variants"

    # Build grep regex from editing pattern(s) (supports comma-separated, e.g. "CT,AG")
    local _var_regex=""
    local _pattern_label=""
    IFS=',' read -ra _patterns <<< "$pattern"
    for _p in "${_patterns[@]}"; do
        _p="${_p// /}"
        local _rb="${_p:0:1}" _ab="${_p:1:1}"
        [ -n "$_var_regex" ] && _var_regex="${_var_regex}|"
        _var_regex="${_var_regex}[0-9]+${_rb}${_ab}"
        [ -n "$_pattern_label" ] && _pattern_label="${_pattern_label}, "
        _pattern_label="${_pattern_label}${_rb}>${_ab}"
    done

    echo "[Step 08] Calling variants (pattern: ${_pattern_label}) ..."
    [ -n "$lofreq_args" ] && echo "  lofreq extra arguments: $lofreq_args"

    iterate_samples "$input_dir" _process_sample_08 \
        "$output_dir" "$ref_file" "$min_af" "$_var_regex" "$_pattern_label" "$lofreq_args"

    # Summary: variant position counts
    for _vdir in "$output_dir"/08_variants/*/*; do
        [ -d "$_vdir" ] || continue
        local _bname _rname
        _bname=$(basename "$(dirname "$_vdir")")
        _rname=$(basename "$_vdir")
        local _vf="$_vdir/observed_variants.txt"
        if [ -f "$_vf" ]; then
            local _nvar
            _nvar=$(wc -l < "$_vf")
            echo "    $_bname/$_rname: $_nvar ${_pattern_label} variant positions"
            _summary_append "$output_dir" "$_bname" "$_rname" "08" "variant_positions" "$_nvar" || echo "  WARNING: Failed to write summary metric" >&2
        fi
    done
    report_failed_samples 08 || return 1
    echo "[Step 08] Done. Output in $output_dir/08_variants/"
}
