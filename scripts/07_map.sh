#!/bin/bash
# 07_map.sh -- Mapping to reference with minimap2 + samtools
# Called by L3Rseq dispatcher. Expects NanoporeMap conda env already activated.
# Requires: INPUT_DIR, OUTPUT_DIR, REF_FILE, PRESET

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"

## Checks shared by sanitize_fasta and prepare_reference, so that both always
## agree on whether a reference has to be written to.
_fasta_has_cr()              { grep -q $'\r' "$1" 2>/dev/null; }
_fasta_lacks_final_newline() { [ "$(tail -c 1 "$1" | wc -l)" -eq 0 ]; }
_fai_missing_or_stale()      { [ ! -f "$1.fai" ] || [ "$1" -nt "$1.fai" ]; }

## Sanitize a FASTA reference: strip \r, ensure trailing newline, and
## regenerate .fai if the FASTA was modified or the index is missing or stale.
## Sequence lines are left at their length: samtools faidx and minimap2
## accept any line length. (A "rewrap lines longer than 80" branch existed
## here until v1.2.1 but its test could never succeed, so it never ran.)
sanitize_fasta() {
    local fa="$1"
    [ -f "$fa" ] || return 0
    local dirty=0

    # Windows line endings
    if _fasta_has_cr "$fa"; then
        sed 's/\r//g' "$fa" > "${fa}.tmp" && mv "${fa}.tmp" "$fa"
        dirty=1
        echo "  Fixed \\r line endings in $(basename "$fa")"
    fi

    # Ensure trailing newline
    if _fasta_lacks_final_newline "$fa"; then
        echo "" >> "$fa"
        dirty=1
        echo "  Added trailing newline to $(basename "$fa")"
    fi

    # Regenerate .fai if FASTA was modified or .fai is missing/stale
    if [ "$dirty" -eq 1 ] || _fai_missing_or_stale "$fa"; then
        samtools faidx "$fa"
        echo "  Regenerated $(basename "${fa}.fai")"
    fi
}

## True if sanitize_fasta (or lofreq/pysam, which build a missing .fai) would
## write next to this reference.
_reference_needs_write() {
    _fasta_has_cr "$1" || _fasta_lacks_final_newline "$1" \
        || _fai_missing_or_stale "$1"
}

## True if the reference and its .fai can be rewritten in place. `test -w`
## uses access(2), which reports a read-only mount as not writable even for
## root.
_reference_writable() {
    local fa="$1"
    [ -w "$fa" ] && [ -w "$(dirname "$fa")" ] \
        && { [ ! -e "$fa.fai" ] || [ -w "$fa.fai" ]; }
}

## Choose the reference file for steps 07-09 and set REF_RESOLVED to it.
## Usage: prepare_reference <ref.fa> <output_dir>
## A reference that is clean and indexed, or that can be fixed in place, is
## used as it is (step 07 fixes it in place, as before). One that needs fixing
## or indexing but cannot be written to (for example Docker's read-only
## /data/input) is copied to <output_dir>/reference/ and the copy is
## sanitized and indexed. The user's file is never changed.
prepare_reference() {
    local fa="$1" output_dir="$2"
    REF_RESOLVED="$fa"
    [ -f "$fa" ] || return 0
    _reference_needs_write "$fa" || return 0
    _reference_writable "$fa" && return 0

    local staged_dir="$output_dir/reference"
    local staged
    staged="$staged_dir/$(basename "$fa")"
    mkdir -p "$staged_dir"
    rm -f "$staged" "$staged.fai"
    cp "$fa" "$staged"
    echo "  Reference $fa is read-only and needs an index or clean-up:"
    echo "  using a copy in $staged_dir/ (the original is not changed)"
    sanitize_fasta "$staged"
    REF_RESOLVED="$staged"
}

_process_sample_07() {
    local bname="$1" rpi_name="$2" rpi_dir="$3"
    local output_dir="$4" ref_file="$5" preset="$6"

    local input_fa="$rpi_dir/${rpi_name}_extracted_trimmed.fa"
    require_input "$input_fa" "$bname" "$rpi_name" "06" || return 0

    echo "  Processing $bname / $rpi_name ..."
    local odir="$output_dir/07_map/$bname/$rpi_name"
    mkdir -p "$odir"
    local prefix="${rpi_name}_"

    # Align with minimap2
    if ! minimap2 -ax "$preset" "$ref_file" "$input_fa" \
        > "$odir/${prefix}aligned.sam" \
        2> "$odir/${prefix}aligned.minimap2.log"; then
        echo "  ERROR: minimap2 failed for $bname/$rpi_name (see $odir/${prefix}aligned.minimap2.log)" >&2
        return 1
    fi

    # Flagstat on all reads
    samtools flagstat "$odir/${prefix}aligned.sam" > "$odir/${prefix}aligned.flagstat.txt"

    # Convert to sorted BAM + index (all alignments)
    samtools view -bS "$odir/${prefix}aligned.sam" > "$odir/${prefix}aligned.bam"
    samtools sort "$odir/${prefix}aligned.bam" > "$odir/${prefix}aligned.sort.bam"
    samtools index "$odir/${prefix}aligned.sort.bam"

    # Primary-only sorted BAM for viewer (excludes secondary 0x100 + supplementary 0x800)
    samtools view -bS -F 0x900 "$odir/${prefix}aligned.sam" > "$odir/${prefix}primary.bam"
    samtools sort "$odir/${prefix}primary.bam" > "$odir/${prefix}primary.sort.bam"
    samtools index "$odir/${prefix}primary.sort.bam"

    # Extract mapped-only reads
    samtools view -h -F 4 "$odir/${prefix}aligned.sam" > "$odir/${prefix}mapped_only.sam"
    samtools flagstat "$odir/${prefix}mapped_only.sam" > "$odir/${prefix}mapped_only.flagstat.txt"
}

# After a failed sample: remove its alignment files, so that steps 08 and 09
# cannot pick up a partial result or the files of an earlier run. The
# minimap2 log stays.
_process_sample_07_on_failure() {
    local bname="$1" rpi_name="$2" output_dir="$4"
    local odir="$output_dir/07_map/$bname/$rpi_name" prefix="${rpi_name}_"
    rm -f "$odir/${prefix}aligned.sam" "$odir/${prefix}aligned.bam" \
          "$odir/${prefix}aligned.sort.bam" "$odir/${prefix}aligned.sort.bam.bai" \
          "$odir/${prefix}aligned.flagstat.txt" \
          "$odir/${prefix}primary.bam" "$odir/${prefix}primary.sort.bam" \
          "$odir/${prefix}primary.sort.bam.bai" \
          "$odir/${prefix}mapped_only.sam" "$odir/${prefix}mapped_only.flagstat.txt"
}

run_step_07() {
    local input_dir="$1"
    local output_dir="$2"
    local ref_file="$3"
    local preset="$4"

    mkdir -p "$output_dir/07_map"

    echo "[Step 07] Mapping to reference ..."

    # Use a staged copy if the reference cannot be fixed in place (a no-op
    # when `L3Rseq run` already passed the staged copy), then sanitize it.
    prepare_reference "$ref_file" "$output_dir"
    ref_file="$REF_RESOLVED"
    sanitize_fasta "$ref_file"

    iterate_samples "$input_dir" _process_sample_07 "$output_dir" "$ref_file" "$preset"

    # Summary: mapped read counts from flagstat
    for _mdir in "$output_dir"/07_map/*/*; do
        [ -d "$_mdir" ] || continue
        local _bname _rname
        _bname=$(basename "$(dirname "$_mdir")")
        _rname=$(basename "$_mdir")
        local _rpi_prefix="${_rname}_"
        local _fs="$_mdir/${_rpi_prefix}mapped_only.flagstat.txt"
        if [ -f "$_fs" ]; then
            local _mapped
            _mapped=$(head -1 "$_fs" | awk '{print $1}')
            echo "    $_bname/$_rname: $_mapped mapped"
            _summary_append "$output_dir" "$_bname" "$_rname" "07" "mapped_reads" "$_mapped" || echo "  WARNING: Failed to write summary metric" >&2
        fi
    done
    report_failed_samples 07 || return 1
    echo "[Step 07] Done. Output in $output_dir/07_map/"
}
