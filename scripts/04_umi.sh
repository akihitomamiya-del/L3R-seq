#!/bin/bash
# 04_umi.sh -- UMI extraction and clustering
# Called by L3Rseq dispatcher.
# Supports --method longread-umi (the dispatcher's default) and --method umic-seq.
# Requires: INPUT_DIR, OUTPUT_DIR, PROBE_FILE, UMI_LEN, UMI_LOC,
#           MIN_PROBE_SCORE, ALN_THRESH, SIZE_THRESH, CLUSTER_STEPS,
#           SAMPLE_SIZE, METHOD, UMI_FLANK5, UMI_FLANK3
# Optional: UMI_JOIN_RATIO (longread-umi only; default 5, 0 = no join): a UMI
#           one substitution from a UMI with at least this many times its
#           reads is joined to that UMI's bin (see umi_binning_single.sh)

set -euo pipefail

## RPI FASTQs with fewer reads than this are skipped. Step 03 (cutadapt)
## writes one FASTQ for every RPI in the barcode FASTA, so RPIs that are not
## in the library arrive here empty or with a few misassigned reads, and
## neither UMI method can form a group from them. Keep this equal to
## `_min_reads_for_umi` in the Snakefile (rpis_for), which applies the same
## rule when it lists the samples.
STEP04_MIN_READS=10

## Write the samples step 04 will process to <tasks_file>, one
## "barcode<TAB>fastq<TAB>name" line each. Files named *unclassified* are
## ignored (as before); files with fewer than STEP04_MIN_READS reads are
## skipped with a message. Sets _STEP04_NTASKS and _STEP04_NSKIPPED.
_step04_list_tasks() {
    local demux_base="$1" tasks="$2"
    local barcode_dir bname fq fname nlines
    local min_lines=$((STEP04_MIN_READS * 4))
    _STEP04_NTASKS=0
    _STEP04_NSKIPPED=0
    for barcode_dir in "$demux_base"/*/; do
        [ -d "$barcode_dir" ] || continue
        bname=$(basename "$barcode_dir")
        for fq in "$barcode_dir"/*.fastq; do
            [ -f "$fq" ] || continue
            fname=$(basename "$fq" .fastq)
            [[ "$fname" == *"unclassified"* ]] && continue
            # Only the first lines are read, so large files cost nothing.
            nlines=$(head -n "$min_lines" "$fq" | wc -l)
            if [ "$nlines" -lt "$min_lines" ]; then
                echo "  Skipping $bname/$fname: $((nlines / 4)) read(s), fewer than $STEP04_MIN_READS (an RPI that is not in this library?)"
                _STEP04_NSKIPPED=$((_STEP04_NSKIPPED + 1))
                continue
            fi
            printf '%s\t%s\t%s\n' "$bname" "$fq" "$fname" >> "$tasks"
            _STEP04_NTASKS=$((_STEP04_NTASKS + 1))
        done
    done
}

## Stop step 04 when the task list is empty. Returns 0 (after a warning) when
## there were no FASTQs at all, as before; returns 1 when FASTQs exist but
## every one of them was too small to process.
_step04_no_tasks() {
    local demux_base="$1" output_dir="$2"
    if [ "$_STEP04_NSKIPPED" -gt 0 ]; then
        echo "[Step 04] ERROR: every RPI FASTQ in $demux_base has fewer than $STEP04_MIN_READS reads; nothing to process." >&2
        return 1
    fi
    echo "  WARNING: No input FASTQs found in $demux_base. Check --input path." >&2
    echo "[Step 04] Done. Output in $output_dir/04_umi/"
}

## Called by a worker when the UMI tool failed for one sample. Removes the
## sample's partial output so that later steps do not pick it up, and records
## the sample. The other samples go on.
## Exit status 1 (the default) means the reads gave no UMI bins, typically an
## RPI with a few misassigned reads ("No UMIs extracted" / no UMI group of the
## required size): a warning, and the sample is skipped. Status 2 or more (the
## longread-umi script only) means a tool failed: an error, and the step ends
## with exit status 1 after the other samples are done.
_step04_sample_failed() {
    local bname="$1" fname="$2" odir="$3" rc="${4:-1}"
    rm -rf "$odir"
    if [ "$rc" -ge 2 ]; then
        echo "  ERROR: $bname/$fname: a tool failed in the UMI step (exit status $rc; see the messages above)." >&2
        printf '%s/%s\n' "$bname" "$fname" >> "$_step04_FAILED_LIST.tools"
        return 0
    fi
    echo "  WARNING: $bname/$fname: no UMI bins (the UMI step failed for this sample; see the messages above). Sample skipped." >&2
    printf '%s/%s\n' "$bname" "$fname" >> "$_step04_FAILED_LIST"
}

## Called by a worker before it processes one sample. Removes what an earlier
## run left for this sample: old bins (the UMI tools add to the folder, so
## bins of a previous input stayed and were counted as molecules) and the
## step-05 "done" marker (so that step 05 builds the consensus from the new
## bins and does not skip the sample as "already complete").
_step04_fresh_sample() {
    local bname="$1" fname="$2" odir="$3"
    rm -rf "$odir"
    # $odir is <outdir>/04_umi/<barcode>/<sample>
    rm -f "${odir%/04_umi/*}/05_consensus/$bname/$fname/.done"
}

## After all workers: report the samples that failed. Returns 1 when a tool
## failed for a sample, or when none of the <n_tasks> samples produced UMI
## bins.
_step04_report_failures() {
    local n_tasks="$1" n_failed=0
    if [ -s "$_step04_FAILED_LIST.tools" ]; then
        echo "[Step 04] ERROR: a tool failed for $(wc -l < "$_step04_FAILED_LIST.tools") sample(s): $(sort "$_step04_FAILED_LIST.tools" | tr '\n' ' ')" >&2
        echo "  Their step-04 output was removed. The other samples are complete; fix the cause and run step 4 again." >&2
        return 1
    fi
    if [ -s "$_step04_FAILED_LIST" ]; then
        n_failed=$(wc -l < "$_step04_FAILED_LIST")
    fi
    [ "$n_failed" -eq 0 ] && return 0
    if [ "$n_failed" -ge "$n_tasks" ]; then
        echo "[Step 04] ERROR: no UMI bins for any of the $n_tasks sample(s). Check the UMI settings (flanking sequences or probe) and that --rpi-fasta lists the RPIs used in this library." >&2
        return 1
    fi
    echo "  WARNING: $n_failed of $n_tasks sample(s) gave no UMI bins and were skipped: $(sort "$_step04_FAILED_LIST" | tr '\n' ' ')" >&2
}

run_step_04() {
    local input_dir="$1"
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
    local umi_flank3="${13:-TGGAATTCTCGGGTGCCAAGGC}"
    local umi_join_ratio="${14-5}"     # 5 when not given; an empty value is refused below

    # Checked here, before any sample is started: 0 (no join) or a number
    # above 1 (see umi_binning_single.sh, which checks it again).
    if [ "$method" = "longread-umi" ] && { ! [[ "$umi_join_ratio" =~ ^[0-9]+([.][0-9]+)?$ ]] \
         || ! awk -v r="$umi_join_ratio" 'BEGIN { exit !(r == 0 || r > 1) }'; }; then
        echo "[Step 04] ERROR: umi_join_ratio must be 0 (no join) or a number above 1, got '$umi_join_ratio'." >&2
        return 1
    fi

    mkdir -p "$output_dir/04_umi"

    # input_dir should point directly to the demux (or filter) directory
    # containing barcode subdirectories with .fastq files
    local demux_base="$input_dir"

    if [ "$method" = "longread-umi" ]; then
        # ---- longread-umi method ----
        echo "[Step 04] UMI extraction and clustering (method: longread-umi) ..."
        if [ "$(awk -v r="$umi_join_ratio" 'BEGIN { print (r > 0) }')" = "1" ]; then
            echo "  UMIs one substitution from a UMI with >= $umi_join_ratio times their reads are joined to it (umi_join_ratio)"
        else
            echo "  UMIs one substitution apart are not joined (umi_join_ratio 0)"
        fi

        # Resolve umi_binning_single.sh path (workspace → conda fallback)
        local _script_dir _umi_script _longread_umi_path
        _script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
        _umi_script="$_script_dir/../longread_umi_L3Rseq/scripts/umi_binning_single.sh"
        _longread_umi_path="$_script_dir/../longread_umi_L3Rseq"
        if [ ! -f "$_umi_script" ]; then
            _umi_script="$CONDA_PREFIX/longread_umi/scripts/umi_binning_single.sh"
            _longread_umi_path="$CONDA_PREFIX/longread_umi"
        fi

        # Build task list: bname<TAB>fq<TAB>fname
        local _tasks _failed
        _tasks=$(mktemp)
        _failed=$(mktemp)
        # shellcheck disable=SC2064  # We want the mktemp paths expanded now (unique per invocation)
        trap "rm -f '$_tasks' '$_failed' '$_failed.tools'" RETURN
        _step04_list_tasks "$demux_base" "$_tasks"
        local _step04_count="$_STEP04_NTASKS"

        if [ "$_step04_count" -eq 0 ]; then
            _step04_no_tasks "$demux_base" "$output_dir"
            return
        fi

        # Parallelism across RPIs. UMI_PARALLEL_JOBS > 1 uses GNU parallel;
        # threads are divided evenly so total concurrent thread usage stays
        # near the user's --threads budget. Defaults to serial (1) to preserve
        # previous behavior exactly.
        local _jobs="${UMI_PARALLEL_JOBS:-1}"
        local _total_threads="${THREADS:-$(nproc 2>/dev/null || echo 1)}"
        local _threads_per_job=$(( _total_threads / _jobs ))
        (( _threads_per_job < 1 )) && _threads_per_job=1

        # Per-RPI worker (also handles UMIclusterfull hardlink creation so it
        # is part of each parallel job, not a serial tail).
        _step04_process_one() {
            local bname="$1" fq="$2" fname="$3"
            local odir="$_step04_OUTPUT_DIR/04_umi/$bname/$fname"
            echo "  Processing $bname / $fname ..."
            _step04_fresh_sample "$bname" "$fname" "$odir"
            local _rc=0
            LONGREAD_UMI_PATH="$_step04_LONGREAD_UMI_PATH" \
                bash "$_step04_UMI_SCRIPT" \
                -d "$fq" \
                -o "$odir" \
                -f "$_step04_UMI_FLANK5" \
                -r "$_step04_UMI_FLANK3" \
                -l "$_step04_UMI_LEN" \
                -n "$_step04_SIZE_THRESH" \
                -j "$_step04_UMI_JOIN_RATIO" \
                -t "$_step04_THREADS_PER_JOB" || _rc=$?
            if [ "$_rc" -ne 0 ]; then
                _step04_sample_failed "$bname" "$fname" "$odir" "$_rc"
                return 0
            fi
            # UMIclusterfull hardlinks for step 05 (see original rationale)
            if [ -d "$odir/read_binning/bins" ]; then
                rm -rf "$odir/UMIclusterfull"
                mkdir -p "$odir/UMIclusterfull"
                local _subdir _sname
                for _subdir in "$odir/read_binning/bins"/*/; do
                    [ -d "$_subdir" ] || continue
                    _sname=$(basename "$_subdir")
                    mkdir -p "$odir/UMIclusterfull/$_sname"
                    if ls "$_subdir"/*bins.fastq &>/dev/null; then
                        ln "$_subdir"/*bins.fastq "$odir/UMIclusterfull/$_sname/" 2>/dev/null || \
                            cp "$_subdir"/*bins.fastq "$odir/UMIclusterfull/$_sname/"
                    fi
                done
            fi
        }

        export _step04_OUTPUT_DIR="$output_dir"
        export _step04_UMI_SCRIPT="$_umi_script"
        export _step04_LONGREAD_UMI_PATH="$_longread_umi_path"
        export _step04_UMI_FLANK5="$umi_flank5"
        export _step04_UMI_FLANK3="$umi_flank3"
        export _step04_UMI_LEN="$umi_len"
        export _step04_SIZE_THRESH="$size_thresh"
        export _step04_UMI_JOIN_RATIO="$umi_join_ratio"
        export _step04_THREADS_PER_JOB="$_threads_per_job"
        export _step04_FAILED_LIST="$_failed"
        export -f _step04_process_one _step04_sample_failed _step04_fresh_sample

        if [ "$_jobs" -gt 1 ] && command -v parallel >/dev/null 2>&1; then
            echo "  [parallel] $_jobs jobs × $_threads_per_job threads/job (UMI_PARALLEL_JOBS=$_jobs)"
            # {1}/{2}/{3} are GNU parallel column substitutions, quoted to keep shellcheck happy.
            parallel --line-buffer -j "$_jobs" --colsep '\t' \
                _step04_process_one '{1}' '{2}' '{3}' < "$_tasks"
        else
            while IFS=$'\t' read -r bname fq fname; do
                _step04_process_one "$bname" "$fq" "$fname"
            done < "$_tasks"
        fi
        _step04_report_failures "$_step04_count" || return 1

        # Summary: report bins per RPI from stats files
        for _rdir in "$output_dir"/04_umi/*/*; do
            [ -d "$_rdir" ] || continue
            local _bname _rname _stats
            _bname=$(basename "$(dirname "$_rdir")")
            _rname=$(basename "$_rdir")
            _stats="$_rdir/read_binning/umi_cluster_stats.tsv"
            if [ -f "$_stats" ]; then
                local _bins _reads _mean _joined
                _bins=$(awk -F'\t' '$2=="kept_bins"{print $3}' "$_stats")
                _reads=$(awk -F'\t' '$2=="reads_in_kept_bins"{print $3}' "$_stats")
                _mean=$(awk -F'\t' '$2=="mean_cluster_size"{print $3}' "$_stats")
                # only in the table when the join is on (umi_join_ratio above 0)
                _joined=$(awk -F'\t' '$2=="umis_joined"{print $3}' "$_stats")
                echo "    $_bname/$_rname: $_bins bins, $_reads reads in bins (mean cluster size $_mean)${_joined:+, UMIs joined to a larger one: $_joined}"
                _summary_append "$output_dir" "$_bname" "$_rname" "04" "bins_kept" "$_bins" || echo "  WARNING: Failed to write summary metric" >&2
                _summary_append "$output_dir" "$_bname" "$_rname" "04" "reads_in_bins" "$_reads" || echo "  WARNING: Failed to write summary metric" >&2
                if [ -n "$_joined" ]; then
                    _summary_append "$output_dir" "$_bname" "$_rname" "04" "umis_joined" "$_joined" || echo "  WARNING: Failed to write summary metric" >&2
                fi
            fi
        done
        echo "[Step 04] Done. Output in $output_dir/04_umi/"
        return 0
    fi

    # ---- umic-seq method ----
    echo "[Step 04] UMI extraction and clustering (method: $method) ..."

    # Prefer workspace source (UMIC-seq_L3Rseq/) over conda env copy,
    # so fixes take effect without rebuilding the Docker image.
    local _script_dir_umic
    _script_dir_umic="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    local umic_py="$_script_dir_umic/../UMIC-seq_L3Rseq/UMIC-seq_fastq_v2.py"
    if [ ! -f "$umic_py" ]; then
        umic_py="$CONDA_PREFIX/UMIC-seq/UMIC-seq_fastq_v2.py"
    fi
    if [ ! -f "$umic_py" ]; then
        echo "[Step 04] ERROR: UMIC-seq script not found" >&2
        echo "         Checked: UMIC-seq_L3Rseq/ and $CONDA_PREFIX/UMIC-seq/" >&2
        return 1
    fi

    # Resolve probe_file to absolute path once so parallel subshells see
    # the same file regardless of cwd.
    local _probe_abs
    _probe_abs="$(cd "$(dirname "$probe_file")" && pwd)/$(basename "$probe_file")"

    # Build task list: bname<TAB>fq<TAB>fname
    local _tasks_umic _failed_umic
    _tasks_umic=$(mktemp)
    _failed_umic=$(mktemp)
    # shellcheck disable=SC2064  # We want the mktemp paths expanded now (unique per invocation)
    trap "rm -f '$_tasks_umic' '$_failed_umic' '$_failed_umic.tools'" RETURN
    _step04_list_tasks "$demux_base" "$_tasks_umic"
    local _step04_umic_count="$_STEP04_NTASKS"

    if [ "$_step04_umic_count" -eq 0 ]; then
        _step04_no_tasks "$demux_base" "$output_dir"
        return
    fi

    # Parallelism across RPIs. Same env var + semantics as longread-umi branch.
    local _jobs="${UMI_PARALLEL_JOBS:-1}"
    local _total_threads="${THREADS:-$(nproc 2>/dev/null || echo 1)}"
    local _threads_per_job=$(( _total_threads / _jobs ))
    (( _threads_per_job < 1 )) && _threads_per_job=1

    # The three UMIC-seq stages for one sample. Returns 1 at the first stage
    # that fails. The status of each `python ... | tee` is read from
    # PIPESTATUS, so this works the same under `set -e`/pipefail (serial) and
    # in the plain bash that GNU parallel starts (where neither is set).
    _step04_umic_stages() {
        local fq="$1" odir="$2"

        # NOTE: UMIC-seq argparse puts --threads at TOP level; it must come
        # BEFORE the subcommand name (UMIextract/clustertest/clusterfull).
        python "$_step04_UMIC_PY" --threads "$_step04_UMIC_THREADS_PER_JOB" UMIextract \
            --input  "$fq" \
            --output "$odir/ExtractedUMIs.fasta" \
            --probe  "$_step04_UMIC_PROBE" \
            --umi_loc "$_step04_UMIC_UMI_LOC" --umi_len "$_step04_UMIC_UMI_LEN" \
            --min_probe_score "$_step04_UMIC_MIN_PROBE_SCORE" \
            2>&1 | tee "$odir/ExtractedUMIs.log"
        [ "${PIPESTATUS[0]}" -eq 0 ] || return 1

        # cluster_steps is a "L R W" triple — keep unquoted (nargs=3)
        # shellcheck disable=SC2086
        python "$_step04_UMIC_PY" --threads "$_step04_UMIC_THREADS_PER_JOB" clustertest \
            --input  "$odir/ExtractedUMIs.fasta" \
            --steps  $_step04_UMIC_CLUSTER_STEPS \
            --output "$odir/UMIclustertest" \
            --samplesize "$_step04_UMIC_SAMPLE_SIZE" \
            2>&1 | tee "$odir/UMIclustertest.log"
        [ "${PIPESTATUS[0]}" -eq 0 ] || return 1

        python "$_step04_UMIC_PY" --threads "$_step04_UMIC_THREADS_PER_JOB" clusterfull \
            --input  "$odir/ExtractedUMIs.fasta" \
            --reads  "$fq" \
            --aln_thresh  "$_step04_UMIC_ALN_THRESH" \
            --size_thresh "$_step04_UMIC_SIZE_THRESH" \
            --output "$odir/UMIclusterfull" \
            --stop_thresh 0 \
            2>&1 | tee "$odir/UMIclusterfull.log"
        [ "${PIPESTATUS[0]}" -eq 0 ] || return 1
    }

    _step04_umic_process_one() {
        local bname="$1" fq="$2" fname="$3"
        local odir="$_step04_UMIC_OUTPUT_DIR/04_umi/$bname/$fname"
        echo "  Processing $bname / $fname ..."
        _step04_fresh_sample "$bname" "$fname" "$odir"
        mkdir -p "$odir"
        if ! _step04_umic_stages "$fq" "$odir"; then
            _step04_sample_failed "$bname" "$fname" "$odir"
        fi
        return 0
    }

    export _step04_UMIC_OUTPUT_DIR="$output_dir"
    export _step04_UMIC_PY="$umic_py"
    export _step04_UMIC_PROBE="$_probe_abs"
    export _step04_UMIC_UMI_LOC="$umi_loc"
    export _step04_UMIC_UMI_LEN="$umi_len"
    export _step04_UMIC_MIN_PROBE_SCORE="$min_probe_score"
    export _step04_UMIC_CLUSTER_STEPS="$cluster_steps"
    export _step04_UMIC_SAMPLE_SIZE="$sample_size"
    export _step04_UMIC_ALN_THRESH="$aln_thresh"
    export _step04_UMIC_SIZE_THRESH="$size_thresh"
    export _step04_UMIC_THREADS_PER_JOB="$_threads_per_job"
    export _step04_FAILED_LIST="$_failed_umic"
    export -f _step04_umic_process_one _step04_umic_stages _step04_sample_failed _step04_fresh_sample

    if [ "$_jobs" -gt 1 ] && command -v parallel >/dev/null 2>&1; then
        echo "  [parallel] $_jobs jobs × $_threads_per_job threads/job (UMI_PARALLEL_JOBS=$_jobs)"
        # {1}/{2}/{3} are GNU parallel column substitutions, quoted to keep shellcheck happy.
        parallel --line-buffer -j "$_jobs" --colsep '\t' \
            _step04_umic_process_one '{1}' '{2}' '{3}' < "$_tasks_umic"
    else
        while IFS=$'\t' read -r bname fq fname; do
            _step04_umic_process_one "$bname" "$fq" "$fname"
        done < "$_tasks_umic"
    fi
    _step04_report_failures "$_step04_umic_count" || return 1

    # Summary: report bins per RPI for UMIC-seq
    for _rdir in "$output_dir"/04_umi/*/*; do
        [ -d "$_rdir" ] || continue
        local _bname _rname
        _bname=$(basename "$(dirname "$_rdir")")
        _rname=$(basename "$_rdir")
        local _nbins=0
        if [ -d "$_rdir/UMIclusterfull" ]; then
            _nbins=$(find "$_rdir/UMIclusterfull" -name '*bins.fastq' 2>/dev/null | wc -l)
        fi
        echo "    $_bname/$_rname: $_nbins bins"
        _summary_append "$output_dir" "$_bname" "$_rname" "04" "bins_kept" "$_nbins" || echo "  WARNING: Failed to write summary metric" >&2
    done
    echo "[Step 04] Done. Output in $output_dir/04_umi/"
}
