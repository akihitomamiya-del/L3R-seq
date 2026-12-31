#!/bin/bash
# 08_variants.sh -- Variant calling with LoFreq + bcftools filtering
# Called by L3Rseq dispatcher. Expects LoFreq conda env already activated.
# Requires: INPUT_DIR, OUTPUT_DIR, REF_FILE, MIN_AF, PATTERN
# Optional: LOFREQ_ARGS (extra `lofreq call` arguments, e.g. "--no-baq")
#           STRAND_FILTER (1 = keep LoFreq's strand-bias filter, as until
#           v1.2.10; 0, the default = filter without it)

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"

_process_sample_08() {
    local bname="$1" rpi_name="$2" rpi_dir="$3"
    local output_dir="$4" ref_file="$5" min_af="$6" _var_regex="$7"
    local _lofreq_args="${8:-}"
    local _strand_filter="${9:-0}"
    local _lofreq_opt=()
    [ -n "$_lofreq_args" ] && read -r -a _lofreq_opt <<< "$_lofreq_args"

    local sort_bam="$rpi_dir/${rpi_name}_primary.sort.bam"
    local all_bam="$rpi_dir/${rpi_name}_aligned.sort.bam"
    # Older or standalone inputs may only include the all-alignment BAM.
    local source_bam="$sort_bam"
    [ -f "$sort_bam" ] || source_bam="$all_bam"

    echo "  Processing $bname / $rpi_name ..."
    local odir="$output_dir/08_variants/$bname/$rpi_name"

    # Never let split alignments count towards the variant depth threshold.
    local filtered="$odir/.primary.bam"
    if [ "$source_bam" = "$all_bam" ]; then
        if ! samtools view -b -F 0x900 -o "$filtered" "$all_bam" || ! samtools index "$filtered"; then
            echo "  ERROR: failed to build primary BAM for LoFreq ($bname/$rpi_name)" >&2
            return 1
        fi
        sort_bam="$filtered"
    fi

    # Call variants with LoFreq. --force-overwrite: without it LoFreq refuses
    # to replace an existing variants.vcf ("Cowardly refusing to overwrite"),
    # so re-running step 08 in an existing output directory always failed.
    # LoFreq's messages are shown only when it fails (it is noisy otherwise).
    # Only the last lines are kept, in a file: reads without base qualities
    # (consensus FASTA -> quality 255) make LoFreq print one "Base quality above
    # allowed maximum" warning per base, gigabytes for one sample. Held in a
    # shell variable, that stopped bash for good once it passed 2 GB.
    #
    # LoFreq's strand-bias filter is not used (strand_filter 0, the default).
    # `lofreq call` ends with its default filter: coverage of 10, variant
    # quality, and a test whether the variant sits on one strand more than
    # the reference base does. The molecules of an L3R-seq library all lie on
    # one strand, so that test says nothing about them, and it removed true
    # sites: a site edited in every molecule (no read with the reference
    # base: LoFreq writes the largest strand-bias value), and a site where
    # the few reads on the other strand carry the reference base. In a PacBio
    # run 196 of 2,912 sample x site pairs of ccmB and 375 of 1,006 of nad5a
    # with at least half the molecules edited were missing from the lists,
    # and the 3' walk of step 09 stopped at them. So the variants are called
    # without the default filter and then filtered with it, the strand test
    # switched off (--sb-thresh at its largest value); coverage and quality
    # filters are LoFreq's own. strand_filter 1 = the lists of v1.2.10.
    local _lofreq_errf="$odir/lofreq.stderr.tail"
    local _call_vcf="$odir/variants.vcf" _call_opt=()
    if [ "$_strand_filter" != 1 ]; then
        _call_vcf="$odir/.variants.unfiltered.vcf"
        _call_opt=(--no-default-filter)
    fi
    if ! { lofreq call --force-overwrite ${_call_opt[@]+"${_call_opt[@]}"} ${_lofreq_opt[@]+"${_lofreq_opt[@]}"} -f "$ref_file" \
        -o "$_call_vcf" \
        "$sort_bam" 2>&1 >&3 \
        | { grep -v -F 'Base quality above allowed maximum' || true; } \
        | tail -n 5 > "$_lofreq_errf"; } 3>&1; then
        echo "  ERROR: lofreq failed for $bname/$rpi_name" >&2
        [ -s "$_lofreq_errf" ] && sed 's/^/    lofreq: /' "$_lofreq_errf" >&2
        rm -f "$_lofreq_errf" "$odir/.variants.unfiltered.vcf"
        return 1
    fi
    rm -f "$_lofreq_errf"
    if [ "$_strand_filter" != 1 ]; then
        rm -f "$odir/variants.vcf"
        if ! lofreq filter --sb-thresh 2147483647 -i "$_call_vcf" -o "$odir/variants.vcf" 2> "$_lofreq_errf"; then
            echo "  ERROR: lofreq filter failed for $bname/$rpi_name" >&2
            [ -s "$_lofreq_errf" ] && tail -n 5 "$_lofreq_errf" | sed 's/^/    lofreq: /' >&2
            rm -f "$_lofreq_errf" "$_call_vcf" "$odir/variants.vcf"
            return 1
        fi
        rm -f "$_lofreq_errf" "$_call_vcf"
    fi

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

    # Keep coordinates unambiguous across contigs. Preserve the original
    # one-column file for single-contig runs and filter only on the site.
    local nref
    if [ -s "${ref_file}.fai" ]; then
        nref=$(wc -l < "${ref_file}.fai")
    else
        nref=$(awk '/^>/{n++} END{print n+0}' "$ref_file")
    fi
    bcftools view --no-header -i "AF > $min_af" "$_vcf" | \
        awk -v n="$nref" -v pat="$_var_regex" '{
            site = $2 $4 $5
            if (site ~ pat) print (n > 1 ? $1 "\t" : "") site
        }' > "$odir/observed_variants.txt"
    rm -f "$_vcf_contigs" "$filtered" "$filtered.bai"

    finish_unit 08 "$output_dir" "$bname/$rpi_name"
}

# After a failed sample: remove its variant files, so that step 09 does not
# use the list of an earlier run.
_process_sample_08_on_failure() {
    local bname="$1" rpi_name="$2" output_dir="$4"
    local odir="$output_dir/08_variants/$bname/$rpi_name"
    rm -f "$odir/variants.vcf" "$odir/observed_variants.txt" "$odir/.variants.contigs.vcf" \
          "$odir/.variants.unfiltered.vcf" "$odir/.primary.bam" "$odir/.primary.bam.bai"
}

run_step_08() {
    local input_dir="$1"
    local output_dir="$2"
    local ref_file="$3"
    local min_af="$4"
    local pattern="$5"
    local lofreq_args="${6:-}"
    local strand_filter="${7:-0}"

    begin_step 08 "$output_dir" 07="$input_dir" -- reference="$ref_file" pattern="$pattern" \
        min_af="$min_af" lofreq_args="$lofreq_args" lofreq_strand_filter="$strand_filter" || return 1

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
    [ "$strand_filter" = 1 ] && echo "  LoFreq's strand-bias filter is kept (lofreq_strand_filter)"

    iterate_samples "$input_dir" _process_sample_08 \
        "$output_dir" "$ref_file" "$min_af" "$_var_regex" "$lofreq_args" "$strand_filter"

    # Summary: variant position counts
    local _unit _vdir _bname _rname
    for _unit in ${L3R_UNITS[@]+"${L3R_UNITS[@]}"}; do
        _bname=${_unit%%/*} _rname=${_unit#*/}
        _vdir="$output_dir/08_variants/$_unit"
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
