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
_fai_missing_or_stale() {
    [ -f "$1.fai" ] && [ ! "$1" -nt "$1.fai" ] || return 0
    # Restoring a FASTA with preserved timestamps can invalidate the offsets
    # even when names and lengths are unchanged. Compare a private index.
    local fa="$1" tmp rc=0
    [[ "$fa" = /* ]] || fa="$PWD/$fa"
    tmp=$(mktemp -d) || return 0
    if ln -s "$fa" "$tmp/ref.fa" && samtools faidx "$tmp/ref.fa" \
        && cmp -s "$tmp/ref.fa.fai" "$fa.fai"; then
        rc=1
    fi
    rm -rf "$tmp"
    return "$rc"
}

## Write <fa>.fai without ever opening an existing one: the index is made in a
## folder next to it and takes its place. (samtools writes into the file that
## is there, so an index that is a hard link to another run's was changed in
## that run too.)
_build_fai() {
    local fa="$1" tmp rc=0
    [[ "$fa" = /* ]] || fa="$PWD/$fa"
    tmp=$(mktemp -d "$(dirname "$fa")/.l3rseq-fai.XXXXXXXX") || return 1
    if ! ln -s "$fa" "$tmp/ref.fa" || ! samtools faidx "$tmp/ref.fa" \
        || ! mv -fT "$tmp/ref.fa.fai" "$fa.fai"; then
        rc=1
    fi
    rm -rf "$tmp"
    return "$rc"
}

## Sanitize a FASTA reference: strip \r, ensure trailing newline, and
## regenerate .fai if the FASTA was modified or the index is missing or stale.
## Changed files are written under another name and moved into place, never
## opened for writing. Sequence lines are left at their length: samtools faidx
## and minimap2 accept any line length. (A "rewrap lines longer than 80"
## branch existed here until v1.2.1 but its test could never succeed.)
sanitize_fasta() {
    local fa="$1" dirty=0 tmp
    [ -f "$fa" ] || return 0

    if _fasta_has_cr "$fa" || _fasta_lacks_final_newline "$fa"; then
        tmp=$(mktemp "${fa}.tmp.XXXXXXXX") || return 1
        # (sed adds no final newline that the file lacks: awk does)
        if ! LC_ALL=C awk '{ gsub(/\r/, ""); print }' "$fa" > "$tmp" \
            || ! chmod --reference="$fa" "$tmp" || ! mv -fT "$tmp" "$fa"; then
            rm -f "$tmp"
            echo "ERROR: could not clean up $fa" >&2
            return 1
        fi
        dirty=1
        echo "  Fixed line endings in $(basename "$fa")"
    fi

    # Regenerate .fai if FASTA was modified or .fai is missing/stale
    if [ "$dirty" -eq 1 ] || _fai_missing_or_stale "$fa"; then
        _build_fai "$fa" || { echo "ERROR: could not index $fa" >&2; return 1; }
        echo "  Regenerated $(basename "${fa}.fai")"
    fi
}

## True if sanitize_fasta (or lofreq/pysam, which build a missing .fai) would
## write next to this reference.
_reference_needs_write() {
    _fasta_has_cr "$1" || _fasta_lacks_final_newline "$1" \
        || _fai_missing_or_stale "$1"
}

## True if the reference and its .fai can be rewritten where they are. `test
## -w` uses access(2), which reports a read-only mount as not writable even for
## root. A reference that is a link, or has a second name elsewhere, is not
## changed in place: it may belong to another run or be shared by several.
_reference_writable() {
    local fa="$1"
    [ -w "$fa" ] && [ -w "$(dirname "$fa")" ] && [ ! -L "$fa.fai" ] \
        && [ ! "$fa" -ef "$fa.fai" ] \
        && { [ ! -e "$fa.fai" ] || [ -w "$fa.fai" ]; } || return 1
    if _fasta_has_cr "$fa" || _fasta_lacks_final_newline "$fa"; then
        [ ! -L "$fa" ] && [ "$(stat -c %h "$fa")" -eq 1 ]
    fi
}

## Choose the reference file for steps 07-09 and set REF_RESOLVED to it.
## Usage: prepare_reference <ref.fa> <output_dir>
## A reference that is clean and indexed, or that can be fixed in place, is
## prepared in place, including for restarts at 08 or 09. One that needs fixing
## or indexing but cannot be written to (for example Docker's read-only
## /data/input) is copied to <output_dir>/reference/ and the copy is
## sanitized and indexed. The user's file is never changed.
prepare_reference() {
    local fa="$1" output_dir="$2"
    REF_RESOLVED="$fa"
    [ -f "$fa" ] || return 0
    if _reference_writable "$fa"; then
        sanitize_fasta "$fa"
        return
    fi
    _reference_needs_write "$fa" || return 0

    local staged_dir="$output_dir/reference"
    local staged
    staged="$staged_dir/$(basename "$fa")"
    if [ -L "$staged_dir" ] || [ "$fa" -ef "$staged" ] || [ "$fa" -ef "$staged.fai" ]; then
        echo "ERROR: unsafe reference staging path or alias of the source: $staged" >&2
        return 1
    fi
    mkdir -p "$staged_dir"
    rm -f "$staged" "$staged.fai"
    cp -L "$fa" "$staged"
    chmod u+w "$staged"
    echo "  Reference $fa needs an index or clean-up and is read-only or linked:"
    echo "  using a copy in $staged_dir/ (the original is not changed)"
    sanitize_fasta "$staged"
    REF_RESOLVED="$staged"
}

# The module that merges the two mapping passes needs only the standard library: it
# runs with the python3 of the mapping environment.
_check_mapping_ids() {
    PYTHONPATH="$_L3RSEQ_SRC${PYTHONPATH:+:$PYTHONPATH}" python3 -m l3rseq.map_second_pass \
        check --fasta "$1" --sam "$2"
}

# Second mapping pass for the inserts the first pass left unmapped.
# Usage: _second_pass_07 <odir> <prefix> <ref> <preset words...> -- <rescue words...>
# minimap2 gets the preset (and its further options) of the first pass and
# then the options of `map_second_pass`, which override them. The alignments are
# put into <prefix>aligned.sam in place of the unmapped records; the records
# of every read the first pass mapped stay as they are, byte for byte.
# <prefix>second_pass.tsv lists the reads found here.
_second_pass_07() {
    local odir="$1" prefix="$2" ref_file="$3"; shift 3
    local sam="$odir/${prefix}aligned.sam"
    local fa="$odir/${prefix}second_pass.fa" sam2="$odir/${prefix}second_pass.sam"
    local table="$odir/${prefix}second_pass.tsv"
    local opts=() w
    for w in "$@"; do [ "$w" = "--" ] || opts+=("$w"); done

    PYTHONPATH="$_L3RSEQ_SRC${PYTHONPATH:+:$PYTHONPATH}" python3 -m l3rseq.map_second_pass \
        unmapped --sam "$sam" --fasta "$fa" || return 1
    if [ ! -s "$fa" ]; then
        printf 'read\tflag\tpos\tmapq\tcigar\tNM\tAS\n' > "$table" || return 1
        rm -f "$fa"
        return 0
    fi
    if ! minimap2 -ax "${opts[@]}" "$ref_file" "$fa" \
        > "$sam2" 2> "$odir/${prefix}second_pass.minimap2.log"; then
        echo "  ERROR: minimap2 (second pass) failed (see $odir/${prefix}second_pass.minimap2.log)" >&2
        return 1
    fi
    _check_mapping_ids "$fa" "$sam2" || return 1
    PYTHONPATH="$_L3RSEQ_SRC${PYTHONPATH:+:$PYTHONPATH}" python3 -m l3rseq.map_second_pass \
        merge --first "$sam" --second "$sam2" --out "$sam.merged" --table "$table" > /dev/null || return 1
    if ! mv "$sam.merged" "$sam"; then
        rm -f "$table" "$sam.merged"
        return 1
    fi
    rm -f "$fa" "$sam2"
}

# Before any file is changed. Usage: _check_map_options <map_preset> <map_second_pass>
_check_map_options() {
    local opt
    for opt in $1 $2; do
        case "$opt" in
            --eqx|--sam-hit-only)
                echo "  ERROR: $opt is incompatible with molecule counting or end correction" >&2
                return 1 ;;
        esac
    done
}

_process_sample_07() {
    local bname="$1" rpi_name="$2" rpi_dir="$3"
    local output_dir="$4" ref_file="$5" preset="$6"
    local rescue="${7:-}"

    local input_fa="$rpi_dir/${rpi_name}_extracted_trimmed.fa"
    echo "  Processing $bname / $rpi_name ..."
    local odir="$output_dir/07_map/$bname/$rpi_name"
    local prefix="${rpi_name}_"

    # map_preset is what minimap2 gets after -x: the preset, then further
    # options (as consensus_preset in step 05). map_second_pass: the options
    # of the second pass, "" = no second pass.
    local _preset_opt=() _rescue_opt=()
    read -r -a _preset_opt <<< "$preset"
    read -r -a _rescue_opt <<< "$rescue"

    # Align with minimap2
    if ! minimap2 -ax "${_preset_opt[@]}" "$ref_file" "$input_fa" \
        > "$odir/${prefix}aligned.sam" \
        2> "$odir/${prefix}aligned.minimap2.log"; then
        echo "  ERROR: minimap2 failed for $bname/$rpi_name (see $odir/${prefix}aligned.minimap2.log)" >&2
        return 1
    fi

    # Second pass: the inserts left unmapped, with shorter seeds
    if [ "${#_rescue_opt[@]}" -gt 0 ]; then
        _second_pass_07 "$odir" "$prefix" "$ref_file" "${_preset_opt[@]}" -- "${_rescue_opt[@]}" || {
            echo "  ERROR: second mapping pass failed for $bname/$rpi_name" >&2
            return 1
        }
    fi

    _check_mapping_ids "$input_fa" "$odir/${prefix}aligned.sam" || return 1

    # Flagstat on all reads
    samtools flagstat "$odir/${prefix}aligned.sam" > "$odir/${prefix}aligned.flagstat.txt"

    # Convert to sorted BAM + index (all alignments)
    samtools view -bS "$odir/${prefix}aligned.sam" > "$odir/${prefix}aligned.bam"
    samtools sort "$odir/${prefix}aligned.bam" > "$odir/${prefix}aligned.sort.bam"
    samtools index "$odir/${prefix}aligned.sort.bam"

    # Primary-only sorted BAM for variant calling, counting and the viewer (excludes secondary 0x100 + supplementary 0x800)
    samtools view -bS -F 0x900 "$odir/${prefix}aligned.sam" > "$odir/${prefix}primary.bam"
    samtools sort "$odir/${prefix}primary.bam" > "$odir/${prefix}primary.sort.bam"
    samtools index "$odir/${prefix}primary.sort.bam"

    # One mapped record per molecule. The full alignment remains in aligned.sam.
    samtools view -h -F 0x904 "$odir/${prefix}aligned.sam" > "$odir/${prefix}mapped_only.sam"
    samtools flagstat "$odir/${prefix}mapped_only.sam" > "$odir/${prefix}mapped_only.flagstat.txt"

    # What became of the extracted sequences, one row per sample (one record
    # per sequence: secondary and supplementary records are not counted).
    # "empty" sequences have no base left after step 06 and cannot be mapped.
    awk -F'\t' -v OFS='\t' -v b="$bname" -v r="$rpi_name" '
        /^@/ { next }
        int($2 / 256) % 2 || int($2 / 2048) % 2 { next }
        { n++ }
        int($2 / 4) % 2 { if ($10 == "" || $10 == "*") empty++; else unmapped++; next }
        { second = 0; for (i = 12; i <= NF; i++) if ($i == "XP:i:2") second = 1
          if (second) pass2++; else pass1++ }
        END {
            print "barcode", "sample", "sequences", "mapped_first_pass", "mapped_second_pass", "unmapped", "empty"
            print b, r, n + 0, pass1 + 0, pass2 + 0, unmapped + 0, empty + 0
        }' "$odir/${prefix}aligned.sam" > "$odir/${prefix}mapping_counts.tsv"
    finish_unit 07 "$output_dir" "$bname/$rpi_name"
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
          "$odir/${prefix}mapped_only.sam" "$odir/${prefix}mapped_only.flagstat.txt" \
          "$odir/${prefix}second_pass.fa" "$odir/${prefix}second_pass.sam" \
          "$odir/${prefix}second_pass.tsv" "$odir/${prefix}aligned.sam.merged" \
          "$odir/${prefix}mapping_counts.tsv"
}

run_step_07() {
    local input_dir="$1"
    local output_dir="$2"
    local ref_file="$3"
    local preset="$4"
    local rescue="${5:-}"

    _check_map_options "$preset" "$rescue" || return 1
    begin_step 07 "$output_dir" 06="$input_dir" -- reference="$ref_file" map_preset="$preset" \
        map_second_pass="$rescue" || return 1

    echo "[Step 07] Mapping to reference ..."

    # Use a staged copy if the reference cannot be fixed in place (a no-op
    # when `L3Rseq run` already passed the staged copy), then sanitize it.
    prepare_reference "$ref_file" "$output_dir"
    ref_file="$REF_RESOLVED"

    iterate_samples "$input_dir" _process_sample_07 "$output_dir" "$ref_file" "$preset" "$rescue"

    # Summary: mapped read counts from flagstat
    local _unit _mdir _bname _rname
    for _unit in ${L3R_UNITS[@]+"${L3R_UNITS[@]}"}; do
        _bname=${_unit%%/*} _rname=${_unit#*/}
        _mdir="$output_dir/07_map/$_unit"
        local _rpi_prefix="${_rname}_"
        local _fs="$_mdir/${_rpi_prefix}mapped_only.flagstat.txt"
        if [ -f "$_fs" ]; then
            local _mapped
            _mapped=$(head -1 "$_fs" | awk '{print $1}')
            echo "    $_bname/$_rname: $_mapped mapped"
            _summary_append "$output_dir" "$_bname" "$_rname" "07" "mapped_reads" "$_mapped" || echo "  WARNING: Failed to write summary metric" >&2
        fi
        local _sp="$_mdir/${_rpi_prefix}second_pass.tsv"
        if [ -f "$_sp" ]; then
            local _second
            _second=$(awk 'NR > 1 { n++ } END { print n + 0 }' "$_sp")
            [ "$_second" -gt 0 ] && echo "    $_bname/$_rname: $_second of them found in the second pass"
            _summary_append "$output_dir" "$_bname" "$_rname" "07" "second_pass_reads" "$_second" || echo "  WARNING: Failed to write summary metric" >&2
        fi
    done
    report_failed_samples 07 || return 1
    echo "[Step 07] Done. Output in $output_dir/07_map/"
}
