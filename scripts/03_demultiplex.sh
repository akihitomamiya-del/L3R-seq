#!/bin/bash
# 03_demultiplex.sh -- RPI barcode demultiplexing with cutadapt
# Called by L3Rseq dispatcher. Expects conda env already activated.
# Requires: INPUT_DIR, OUTPUT_DIR, RPI_FASTA, DEMUX_ERROR_RATE, DEMUX_MIN_OVERLAP
# Optional: DROP_AMBIGUOUS (1 = move reads that match two RPIs equally well to
#           <barcode>_unclassified_ambiguous.fastq; default 0)

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"

# Two RPIs can both match one read when their edit distance is at most the sum
# of their allowed errors (with -e 1: 2 edits; the 36-RPI set has 12 such pairs,
# e.g. RPI_1/RPI_9). cutadapt then gives the read to whichever RPI comes first in
# the FASTA, without warning. For every RPI with such a partner, scan its reads
# against the partners and move the ones that match out of the RPI's file.
_drop_ambiguous_03() {
    local ddir="$1" bname="$2" rpi_file="$3" error_rate="$4" min_overlap="$5"
    local amb_fq="$ddir/${bname}_unclassified_ambiguous.fastq"
    local report="$ddir/${bname}_ambiguous_report.tsv"
    local tmp
    tmp=$(mktemp -d)

    : > "$amb_fq"
    printf 'rpi\tpartners\treads_in\tambiguous\tkept\n' > "$report"

    # One line "<rpi>\t<partner,...>" per RPI with a close partner, plus
    # $tmp/<rpi>.partners.fasta holding those partners.
    python3 - "$rpi_file" "$error_rate" "$tmp" > "$tmp/partners.tsv" <<'PY'
import gzip
import sys

path, rate, outdir = sys.argv[1], float(sys.argv[2]), sys.argv[3]
seqs = {}
name = None
for line in (gzip.open(path, "rt") if path.endswith(".gz") else open(path)):
    line = line.strip()
    if not line:
        continue
    if line.startswith(">"):
        name = line[1:].split()[0]
        seqs[name] = ""
    else:
        seqs[name] += line.upper()


def max_errors(seq):
    # cutadapt: -e >= 1 is an absolute count, otherwise a rate over the match
    return int(rate) if rate >= 1 else int(rate * len(seq))


def edit_distance(a, b):
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return prev[-1]


for x, sx in seqs.items():
    partners = [y for y, sy in seqs.items()
                if y != x and edit_distance(sx, sy) <= max_errors(sx) + max_errors(sy)]
    if partners:
        with open(f"{outdir}/{x}.partners.fasta", "w") as fh:
            fh.writelines(f">{y}\n{seqs[y]}\n" for y in partners)
        print(f"{x}\t{','.join(partners)}")
PY

    local rpi partners fq n_in n_amb
    while IFS=$'\t' read -r rpi partners; do
        fq="$ddir/${bname}_${rpi}.fastq"
        [ -s "$fq" ] || continue
        # Never the files of the RPI before: a pass that ends without writing
        # one of them must not count, or append, the previous result again.
        rm -f "$tmp/ambiguous.fastq" "$tmp/kept.fastq"
        # No --rc: step 03 wrote every read in the orientation its RPI matched
        # in, so a partner at the same barcode position matches forward too.
        cutadapt_long_reads --cores="$(cutadapt_cores)" --action=none -e "$error_rate" -O "$min_overlap" \
            -a "file:$tmp/$rpi.partners.fasta" \
            -o "$tmp/ambiguous.fastq" \
            --untrimmed-output "$tmp/kept.fastq" \
            "$fq" > "$tmp/cutadapt.log"
        n_in=$(( $(wc -l < "$fq") / 4 ))
        if [ ! -f "$tmp/ambiguous.fastq" ] || [ ! -f "$tmp/kept.fastq" ]; then
            echo "ERROR: cutadapt wrote no result for the reads of $rpi that match two RPIs" >&2
            return 1
        fi
        n_amb=$(( $(wc -l < "$tmp/ambiguous.fastq") / 4 ))
        if [ $(( n_amb + $(wc -l < "$tmp/kept.fastq") / 4 )) -ne "$n_in" ]; then
            echo "ERROR: reads of $rpi were lost while reads that match two RPIs were taken out" >&2
            return 1
        fi
        cat "$tmp/ambiguous.fastq" >> "$amb_fq"
        mv "$tmp/kept.fastq" "$fq"
        printf '%s\t%s\t%d\t%d\t%d\n' "$rpi" "$partners" "$n_in" "$n_amb" "$(( n_in - n_amb ))" >> "$report"
    done < "$tmp/partners.tsv"

    rm -rf "$tmp"
}

# The IDs of an RPI list, one per line. They name the FASTQ files: an ID twice would
# merge two samples, and two names are taken by the reads without an RPI.
_rpi_ids() {
    if [ ! -f "$1" ] || ! gzip -dcf -- "$1" | awk '/^>/ {
        sub(/^>/, "")
        sub(/\r$/, "")
        if (!length($1) || $1 ~ /\// || $1 == "unclassified" || $1 == "unclassified_ambiguous" || seen[$1]++) exit 1
        print $1
        n++
    } END {if (!n) exit 1}'; then
        echo "ERROR: Missing RPI panel or invalid, reserved or repeated ID in $1" >&2
        return 1
    fi
}

run_step_03() {
    local input_dir="$1"
    local output_dir="$2"
    local rpi_fasta="$3"
    local error_rate="$4"
    local min_overlap="$5"
    local drop_ambiguous="${6:-0}"

    # The lists of all barcodes, before the first change. A panel_Bnn.fasta (or
    # .fasta.gz) stands for the file of each barcode: panel() in records.py.
    local bname rpi_file ddir trim3_fq ids rpi panels
    local -A panel_of=()
    panels=$(_records panels "$rpi_fasta" 02 "$input_dir" "") || return 1
    while IFS=$'\t' read -r bname rpi_file; do
        [ -n "$bname" ] || continue
        _rpi_ids "$rpi_file" > /dev/null || return 1
        panel_of["$bname"]=$rpi_file
    done <<< "$panels"
    begin_step 03 "$output_dir" 02="$input_dir" -- rpi_fasta="$rpi_fasta" \
        demux_error_rate="$error_rate" demux_min_overlap="$min_overlap" \
        demux_drop_ambiguous="$drop_ambiguous" || return 1

    echo "[Step 03] Demultiplexing trimmed files ..."

    for bname in ${L3R_UNITS[@]+"${L3R_UNITS[@]}"}; do
        rpi_file=${panel_of["$bname"]}
        echo "  $bname -> using RPI fasta: $(basename "$rpi_file")"
        trim3_fq="$input_dir/$bname/${bname}_trim3.fastq.gz"
        ddir="$output_dir/03_demux/$bname"
        cutadapt_long_reads --cores="$(cutadapt_cores)" --rc --action=none \
            -e "$error_rate" -O "$min_overlap" \
            -a "file:$rpi_file" \
            -o "$ddir/${bname}_{name}.fastq" \
            "$trim3_fq" \
            --untrimmed-output "$ddir/${bname}_unclassified.fastq" \
            > "$ddir/${bname}_demux_report.log"
        # Cutadapt creates one output per header, including zero-read files.
        ids=$(_rpi_ids "$rpi_file") || return 1
        while IFS= read -r rpi; do
            if [ ! -f "$ddir/${bname}_$rpi.fastq" ]; then
                echo "ERROR: Missing cutadapt output $ddir/${bname}_$rpi.fastq" >&2
                return 1
            fi
        done <<< "$ids"$'\n'unclassified

        if [ "$drop_ambiguous" = "1" ]; then
            _drop_ambiguous_03 "$ddir" "$bname" "$rpi_file" "$error_rate" "$min_overlap"
        fi
        finish_unit 03 "$output_dir" "$bname" || return 1
    done

    # Summary: count RPIs and reads per barcode
    local _bn _ddir _rfq
    for _bn in ${L3R_UNITS[@]+"${L3R_UNITS[@]}"}; do
        _ddir="$output_dir/03_demux/$_bn"
        local _nrpi=0 _nunclass=0
        for _rfq in "$_ddir/${_bn}_"*.fastq; do
            is_unassigned_fastq "$_bn" "${_rfq##*/}" && continue
            [ -s "$_rfq" ] || continue
            _nrpi=$((_nrpi + 1))
        done
        if [ -f "$_ddir/${_bn}_unclassified.fastq" ]; then
            _nunclass=$(( $(wc -l < "$_ddir/${_bn}_unclassified.fastq") / 4 ))
        fi
        echo "    $_bn: $_nrpi RPIs assigned, $_nunclass unclassified"
        _summary_append "$output_dir" "$_bn" "-" "03" "rpis_assigned" "$_nrpi" || echo "  WARNING: Failed to write summary metric" >&2
        _summary_append "$output_dir" "$_bn" "-" "03" "unclassified" "$_nunclass" || echo "  WARNING: Failed to write summary metric" >&2
        if [ "$drop_ambiguous" = "1" ]; then
            local _namb=0
            if [ -f "$_ddir/${_bn}_unclassified_ambiguous.fastq" ]; then
                _namb=$(( $(wc -l < "$_ddir/${_bn}_unclassified_ambiguous.fastq") / 4 ))
            fi
            echo "    $_bn: $_namb ambiguous (matched two RPIs; see ${_bn}_ambiguous_report.tsv)"
            _summary_append "$output_dir" "$_bn" "-" "03" "ambiguous" "$_namb" || echo "  WARNING: Failed to write summary metric" >&2
        fi
    done
    echo "[Step 03] Done. Output in $output_dir/03_demux/"
}
