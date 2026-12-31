#!/bin/bash
# 04_umi.sh -- UMI extraction and binning
# Called by L3Rseq dispatcher.
# Supports --method longread-umi (the dispatcher's default) and --method umic-seq.
# Requires: INPUT_DIR, OUTPUT_DIR, PROBE_FILE, UMI_LEN, UMI_LOC,
#           MIN_PROBE_SCORE, ALN_THRESH, SIZE_THRESH, CLUSTER_STEPS,
#           SAMPLE_SIZE, METHOD, UMI_FLANK5, UMI_FLANK3
# Optional: UMI_JOIN_RATIO (longread-umi only; default 5, 0 = no join): a UMI
#           one substitution or one inserted base from a UMI with at least
#           this many times its reads is joined to that UMI's bin (see
#           umi_binning_single.sh)
#           UMI_JOIN_LENGTH_TOL (longread-umi only; default 20, 0 = off): no
#           join when the reads of the two UMIs have clearly different lengths
#           UMI_FLANK_ERRORS (longread-umi only; default 3): errors allowed in
#           the long UMI flank

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"

## One sample <barcode>/<name>, whatever the method. The function named in
## _step04_MAKE_BINS makes the bins of <reads> in <sample folder> and returns
## 0, or 1 when the tools worked and there is no bin, or another status when one
## failed. GNU parallel starts the workers without errexit: every command that
## can fail is checked.
##
## No bin: typically an RPI with a few misassigned reads, or a library read too
## thinly. Such a sample is an EMPTY SAMPLE: its folder stays, with an empty
## UMIclusterfull/ and the file no_umi_bins.txt, and the later steps carry it
## along with no molecule (step 10 writes a CSV with the header only). Until
## v1.2.10 the folder was removed: `L3Rseq run` went on without the sample, and
## Snakemake, which had already planned the sample's later jobs, stopped the
## whole run.
_step04_process_one() {
    local unit="$1" rc=0
    local odir="$_step04_OUTPUT_DIR/04_umi/$unit"
    echo "  Processing ${unit/\// / } ..."
    "$_step04_MAKE_BINS" "$_step04_INPUT_DIR/$unit.fastq" "$odir" || rc=$?
    if [ "$rc" -eq 1 ]; then
        rm -rf "$odir/UMIclusterfull" && mkdir -p "$odir/UMIclusterfull" \
            && echo "The reads of this sample gave no UMI bin (see the step-04 messages). It has no molecule in the later steps." > "$odir/no_umi_bins.txt" \
            && echo "  WARNING: $unit: no UMI bins (see the messages above). The sample stays in the run, with no molecule." >&2 \
            && rc=0
    fi
    [ "$rc" -ne 0 ] || finish_unit 04 "$_step04_OUTPUT_DIR" "$unit" || rc=$?
    if [ "$rc" -ne 0 ]; then
        rm -rf "$odir"
        echo "  ERROR: $unit: a tool failed in the UMI step (exit status $rc; see the messages above)." >&2
        echo "$unit" >> "$_step04_FAILED_LIST"
    fi
}

## Settings of the longread-umi method that cannot work, before any sample (or
## in `L3Rseq run` any step) is started: umi_join_ratio is 0 (no join) or a
## number above 1 (umi_binning_single.sh checks it again).
## Usage: _step04_check_options <join ratio> <length tolerance> <flank errors>
_step04_check_options() {
    if ! [[ "$2" =~ ^[0-9]+$ ]]; then
        echo "[Step 04] ERROR: umi_join_length_tol must be a whole number of bases (0 = off), got '$2'." >&2
        return 1
    fi
    if ! [[ "$3" =~ ^([0-9]+|0?[.][0-9]+)$ ]]; then
        echo "[Step 04] ERROR: umi_flank_errors must be a whole number or a rate below 1, got '$3'." >&2
        return 1
    fi
    if ! [[ "$1" =~ ^[0-9]+([.][0-9]+)?$ ]] || ! awk -v r="$1" 'BEGIN { exit !(r == 0 || r > 1) }'; then
        echo "[Step 04] ERROR: umi_join_ratio must be 0 (no join) or a number above 1, got '$1'." >&2
        return 1
    fi
}

# Hand the bins to step 05: they must be those in the table that was written
# with them. Prints their number.
_step04_stage_bins() (
    set -o pipefail
    local odir="$1" subdir dest
    local -a files
    mkdir -p "$odir/UMIclusterfull" || return 1
    for subdir in "$odir/read_binning/bins"/*; do
        [ -d "$subdir" ] || continue
        files=("$subdir"/*bins.fastq)
        [ -f "${files[0]}" ] || continue
        dest="$odir/UMIclusterfull/${subdir##*/}"
        mkdir -p "$dest" || return 1
        ln "${files[@]}" "$dest/" 2>/dev/null || cp "${files[@]}" "$dest/" || return 1
    done
    find "$odir/UMIclusterfull" -type f -name '*bins.fastq' -printf '%f\t%s\n' |
    awk -F '\t' '
        NR == 1 && $0 != "bin_name\treads\tstatus" { bad=1; exit }
        NR == FNR { if ($3 == "kept") expected[$1 ".fastq"]=1; next }
        { if (!($1 in expected) || $2 == 0) bad=1; delete expected[$1]; n++ }
        END {
            if (NR == 0 || bad || length(expected)) exit 1
            print n+0
        }
    ' "$odir/read_binning/umi_bin_size_dist.tsv" -
)

## The bins of one sample with longread-umi. Usage: <reads> <sample folder>
_step04_bins_longread() {
    local fq="$1" odir="$2" _rc=0 staged
    LONGREAD_UMI_PATH="$_step04_LONGREAD_UMI_PATH" \
        bash "$_step04_UMI_SCRIPT" \
        -d "$fq" \
        -o "$odir" \
        -f "$_step04_UMI_FLANK5" \
        -r "$_step04_UMI_FLANK3" \
        -l "$_step04_UMI_LEN" \
        -n "$_step04_SIZE_THRESH" \
        -j "$_step04_UMI_JOIN_RATIO" \
        -L "$_step04_UMI_JOIN_LENGTH_TOL" \
        -e "$_step04_UMI_FLANK_ERRORS" \
        -t "$_step04_THREADS_PER_JOB" || _rc=$?
    [ "$_rc" -eq 0 ] || return "$_rc"
    if ! staged=$(_step04_stage_bins "$odir"); then
        echo "  ERROR: $odir: failed to stage all UMI bins." >&2
        return 2
    fi
    [ "$staged" != 0 ] || return 1
}

## The bins of one sample with UMIC-seq. Usage: <reads> <sample folder>
## Returns 1 only for a successful empty result: every other failure in a
## pipeline, also of tee, is a tool error.
_step04_bins_umic() (
    set -o pipefail
    local fq="$1" odir="$2" first_bin

    # NOTE: UMIC-seq argparse puts --threads at TOP level; it must come
    # BEFORE the subcommand name (UMIextract/clustertest/clusterfull).
    python "$_step04_UMIC_PY" --threads "$_step04_THREADS_PER_JOB" UMIextract \
        --input  "$fq" \
        --output "$odir/ExtractedUMIs.fasta" \
        --probe  "$_step04_UMIC_PROBE" \
        --umi_loc "$_step04_UMIC_UMI_LOC" --umi_len "$_step04_UMI_LEN" \
        --min_probe_score "$_step04_UMIC_MIN_PROBE_SCORE" \
        2>&1 | tee "$odir/ExtractedUMIs.log" || return 2

    [ -f "$odir/ExtractedUMIs.fasta" ] || return 2
    [ -s "$odir/ExtractedUMIs.fasta" ] || return 1

    # cluster_steps is a "L R W" triple — keep unquoted (nargs=3)
    # shellcheck disable=SC2086
    python "$_step04_UMIC_PY" --threads "$_step04_THREADS_PER_JOB" clustertest \
        --input  "$odir/ExtractedUMIs.fasta" \
        --steps  $_step04_UMIC_CLUSTER_STEPS \
        --output "$odir/UMIclustertest" \
        --samplesize "$_step04_UMIC_SAMPLE_SIZE" \
        2>&1 | tee "$odir/UMIclustertest.log" || return 2

    python "$_step04_UMIC_PY" --threads "$_step04_THREADS_PER_JOB" clusterfull \
        --input  "$odir/ExtractedUMIs.fasta" \
        --reads  "$fq" \
        --aln_thresh  "$_step04_UMIC_ALN_THRESH" \
        --size_thresh "$_step04_SIZE_THRESH" \
        --output "$odir/UMIclusterfull" \
        --stop_thresh 0 \
        2>&1 | tee "$odir/UMIclusterfull.log" || return 2
    first_bin=$(find "$odir/UMIclusterfull" -type f -name '*bins.fastq' -print -quit) || return 2
    [ -n "$first_bin" ] || return 1
)

run_step_04() {
    local input_dir="$1"        # 03_demux/ or filter/: <barcode>/<sample>.fastq
    local output_dir="$2"
    local probe_file="$3"
    local umi_len="$4"
    local umi_loc="$5"
    local min_probe_score="$6"
    local aln_thresh="$7"
    local size_thresh="$8"
    local cluster_steps="$9"
    local sample_size="${10}"
    local method="${11:-umic-seq}"
    local umi_flank5="${12:-CTGAC}"
    local umi_flank3="${13:-TGGAATTCTCGGGTGCCAAGGA}"
    local umi_join_ratio="${14-5}"     # 5 when not given; an empty value is refused below
    local umi_join_length_tol="${15:-20}"
    local umi_flank_errors="${16:-3}"
    local _here _from=03 _unit
    _here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

    # The tool of the method: the source in the checkout, so that a fix takes effect
    # without rebuilding the Docker image, else the copy in the conda environment.
    if [ "$method" = "longread-umi" ]; then
        _step04_check_options "$umi_join_ratio" "$umi_join_length_tol" "$umi_flank_errors" || return 1
        export _step04_LONGREAD_UMI_PATH="$_here/../longread_umi_L3Rseq"
        export _step04_UMI_SCRIPT="$_step04_LONGREAD_UMI_PATH/scripts/umi_binning_single.sh"
        if [ ! -f "$_step04_UMI_SCRIPT" ]; then
            _step04_LONGREAD_UMI_PATH="$CONDA_PREFIX/longread_umi"
            _step04_UMI_SCRIPT="$_step04_LONGREAD_UMI_PATH/scripts/umi_binning_single.sh"
        fi
        export _step04_MAKE_BINS=_step04_bins_longread
        export _step04_UMI_FLANK5="$umi_flank5" _step04_UMI_FLANK3="$umi_flank3"
        export _step04_UMI_FLANK_ERRORS="$umi_flank_errors"
        export _step04_UMI_JOIN_RATIO="$umi_join_ratio" _step04_UMI_JOIN_LENGTH_TOL="$umi_join_length_tol"
    else
        export _step04_UMIC_PY="$_here/../UMIC-seq_L3Rseq/UMIC-seq_fastq_v2.py"
        [ -f "$_step04_UMIC_PY" ] || _step04_UMIC_PY="$CONDA_PREFIX/UMIC-seq/UMIC-seq_fastq_v2.py"
        if [ ! -f "$_step04_UMIC_PY" ]; then
            echo "[Step 04] ERROR: UMIC-seq script not found" >&2
            echo "         Checked: UMIC-seq_L3Rseq/ and $CONDA_PREFIX/UMIC-seq/" >&2
            return 1
        fi
        export _step04_MAKE_BINS=_step04_bins_umic
        export _step04_UMIC_PROBE="$probe_file" _step04_UMIC_UMI_LOC="$umi_loc"
        export _step04_UMIC_MIN_PROBE_SCORE="$min_probe_score" _step04_UMIC_ALN_THRESH="$aln_thresh"
        export _step04_UMIC_CLUSTER_STEPS="$cluster_steps" _step04_UMIC_SAMPLE_SIZE="$sample_size"
    fi
    export _step04_UMI_LEN="$umi_len" _step04_SIZE_THRESH="$size_thresh"

    [ "$(basename "$(realpath -m "$input_dir")")" != filter ] || _from=filter
    begin_step 04 "$output_dir" "$_from"="$input_dir" -- umi_method="$method" umi_len="$umi_len" \
        umi_size_thresh="$size_thresh" umi_flank5="$umi_flank5" umi_flank3="$umi_flank3" \
        umi_flank_errors="$umi_flank_errors" umi_join_ratio="$umi_join_ratio" \
        umi_join_length_tol="$umi_join_length_tol" umi_probe="$probe_file" umi_loc="$umi_loc" \
        umi_min_probe_score="$min_probe_score" umi_aln_thresh="$aln_thresh" \
        umi_cluster_steps="$cluster_steps" umi_sample_size="$sample_size" || return 1

    echo "[Step 04] UMI extraction and clustering (method: $method) ..."
    if [ "$method" != "longread-umi" ]; then
        :
    elif [[ "$umi_join_ratio" =~ ^0+([.]0+)?$ ]]; then
        echo "  UMIs one substitution apart are not joined (umi_join_ratio 0)"
    elif [ "$umi_join_length_tol" = "0" ]; then
        echo "  UMIs one substitution or one inserted base from a UMI with >= $umi_join_ratio times their reads are joined to it (umi_join_ratio), whatever the lengths of their reads (umi_join_length_tol 0)"
    else
        echo "  UMIs one substitution or one inserted base from a UMI with >= $umi_join_ratio times their reads are joined to it (umi_join_ratio); not when their reads differ in length by more than $umi_join_length_tol bases (umi_join_length_tol)"
    fi

    # Parallelism across RPIs. UMI_PARALLEL_JOBS > 1 uses GNU parallel;
    # threads are divided evenly so total concurrent thread usage stays
    # near the user's --threads budget. Defaults to serial (1) to preserve
    # previous behavior exactly.
    local _jobs="${UMI_PARALLEL_JOBS:-1}" _failed
    export _step04_THREADS_PER_JOB=$(( ${THREADS:-$(nproc 2>/dev/null || echo 1)} / _jobs ))
    (( _step04_THREADS_PER_JOB >= 1 )) || _step04_THREADS_PER_JOB=1
    _failed=$(mktemp)
    # shellcheck disable=SC2064  # We want the mktemp path expanded now (unique per invocation)
    trap "rm -f '$_failed'" RETURN
    export _step04_FAILED_LIST="$_failed" _step04_INPUT_DIR="$input_dir" _step04_OUTPUT_DIR="$output_dir"
    if [ "$_jobs" -gt 1 ] && [ "${#L3R_UNITS[@]}" -gt 1 ] && command -v parallel >/dev/null 2>&1; then
        echo "  [parallel] $_jobs jobs × $_step04_THREADS_PER_JOB threads/job (UMI_PARALLEL_JOBS=$_jobs)"
        export -f _step04_process_one _step04_bins_longread _step04_bins_umic _step04_stage_bins finish_unit _records
        parallel --line-buffer -j "$_jobs" _step04_process_one '{}' ::: "${L3R_UNITS[@]}" || return 1
    else
        for _unit in ${L3R_UNITS[@]+"${L3R_UNITS[@]}"}; do _step04_process_one "$_unit" || return 1; done
    fi
    if [ -s "$_failed" ]; then
        echo "[Step 04] ERROR: a tool failed for $(wc -l < "$_failed") sample(s): $(sort "$_failed" | tr '\n' ' ')" >&2
        echo "  Their step-04 output was removed. The other samples are complete; fix the cause and run step 4 again." >&2
        return 1
    fi
    # Wrong settings. (A job of Snakemake holds one sample: there steps 09 and 11 look at this.)
    [ -n "${L3RSEQ_ONLY:-}" ] || check_not_all_empty "$output_dir" || return 1

    # Summary: report bins per RPI
    local _bname _rname _stats _bins _reads _mean _joined
    for _unit in ${L3R_UNITS[@]+"${L3R_UNITS[@]}"}; do
        _bname=${_unit%%/*} _rname=${_unit#*/}
        _stats="$output_dir/04_umi/$_unit/read_binning/umi_cluster_stats.tsv"
        if [ "$method" != "longread-umi" ]; then
            _bins=$(find "$output_dir/04_umi/$_unit/UMIclusterfull" -name '*bins.fastq' | wc -l)
            echo "    $_unit: $_bins bins"
        elif [ -f "$_stats" ]; then
            _bins=$(awk -F'\t' '$2=="kept_bins"{print $3}' "$_stats")
            _reads=$(awk -F'\t' '$2=="reads_in_kept_bins"{print $3}' "$_stats")
            _mean=$(awk -F'\t' '$2=="mean_cluster_size"{print $3}' "$_stats")
            # only in the table when the join is on (umi_join_ratio above 0)
            _joined=$(awk -F'\t' '$2=="umis_joined"{print $3}' "$_stats")
            echo "    $_unit: $_bins bins, $_reads reads in bins (mean cluster size $_mean)${_joined:+, UMIs joined to a larger one: $_joined}"
        else
            continue
        fi
        _summary_append "$output_dir" "$_bname" "$_rname" "04" "bins_kept" "$_bins" || echo "  WARNING: Failed to write summary metric" >&2
        [ -z "${_reads:-}" ] || _summary_append "$output_dir" "$_bname" "$_rname" "04" "reads_in_bins" "$_reads" || echo "  WARNING: Failed to write summary metric" >&2
        [ -z "${_joined:-}" ] || _summary_append "$output_dir" "$_bname" "$_rname" "04" "umis_joined" "$_joined" || echo "  WARNING: Failed to write summary metric" >&2
    done
    echo "[Step 04] Done. Output in $output_dir/04_umi/"
}
