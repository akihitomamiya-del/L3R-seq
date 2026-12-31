#!/usr/bin/env bash
# lib.sh — Shared utilities for L3Rseq pipeline scripts.
#
# Source from step scripts:
#   source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"

# Records of the results (src/l3rseq/records.py): what every step read and wrote. The
# module needs only the standard library and runs with the python3 of any environment.
export _L3RSEQ_SRC
_L3RSEQ_SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")/../src" && pwd)"
_records() { PYTHONPATH="$_L3RSEQ_SRC${PYTHONPATH:+:$PYTHONPATH}" python3 -m l3rseq.records "$@"; }

# Before the first change of a step: is what it will read finished, unchanged and of one
# run, and what is there already of the same run? Sets L3R_UNITS to the barcodes or
# samples to do; the others are there already.
# Usage: begin_step <step> <output folder> <step before>=<folder>... -- <setting>=<value>...
L3R_UNITS=()
begin_step() {
    local _units
    _units=$(_records begin "$@") || return 1
    L3R_UNITS=()
    [ -n "$_units" ] || return 0
    mapfile -t L3R_UNITS <<< "$_units"
    # No record names the racon that was used, so the log does. Not in 05_consensus.sh:
    # a changed step script makes all earlier results of the step "another version".
    if [ "$1" = 05 ]; then
        local _racon
        _racon=$(readlink -f "$(command -v racon)")
        echo "[Step 05] racon $(racon --version): $_racon, SHA-256 $(sha256sum < "$_racon" | cut -d' ' -f1)"
    fi
}

# When a result is complete. Usage: finish_unit <step> <output folder> <barcode or sample>
finish_unit() { _records finish "$@"; }

# Do the samples that begin_step listed.
# Calls: callback bname rpi_name rpi_dir [extra_args...]
# A sample is FAILED when a command in the callback fails: the callback
# stops there, `<callback>_on_failure` (if defined, same arguments) removes the
# sample's output files, the other samples are still processed, and the names
# are kept in L3R_FAILED_SAMPLES. iterate_samples itself returns 0; the step
# calls `report_failed_samples NN` at its end, which returns 1 if any failed.
#
# Until v1.2.2 this was `callback ... || true`. Bash ignores `set -e` inside a
# function called on the left of `||`, so after a failed tool the callback
# carried on with the next command, the failure was dropped and the run ended
# with exit status 0. The callback therefore runs in a subshell with `set -e`,
# as a plain command. For the same reason iterate_samples must not be called
# inside `if`, `!`, `&&` or `||`; it checks this and refuses.
L3R_FAILED_SAMPLES=()
iterate_samples() {
    local input_dir="$1"; shift
    local callback="$1"; shift
    local unit bname rpi_name _rc _had_e=0
    case $- in *e*) _had_e=1 ;; esac
    L3R_FAILED_SAMPLES=()

    # Is `set -e` being ignored here (caller is inside if/&&/||)? Then the
    # subshell below would not stop at a failed command.
    set +e
    ( set -e; false; true )
    _rc=$?
    [ "$_had_e" -eq 1 ] && set -e
    if [ "$_rc" -eq 0 ]; then
        echo "ERROR: iterate_samples ($callback) was called inside if/&&/||, where bash" >&2
        echo "       ignores 'set -e': failed samples could not be detected. Call the" >&2
        echo "       step as a plain command." >&2
        return 2
    fi

    for unit in ${L3R_UNITS[@]+"${L3R_UNITS[@]}"}; do
        bname=${unit%%/*}
        rpi_name=${unit#*/}
        set +e
        ( set -e; "$callback" "$bname" "$rpi_name" "$input_dir/$unit" "$@" )
        _rc=$?
        [ "$_had_e" -eq 1 ] && set -e
        if [ "$_rc" -ne 0 ]; then
            echo "  ERROR: $unit failed (exit status $_rc)" >&2
            L3R_FAILED_SAMPLES+=("$unit")
            if declare -F "${callback}_on_failure" > /dev/null; then
                "${callback}_on_failure" "$bname" "$rpi_name" "$input_dir/$unit" "$@" || true
            fi
        fi
    done
    return 0
}

# End a step: list the samples that failed in the last iterate_samples call
# and return 1 if there are any, so that the run stops with an error instead
# of going on to the next step without them.
# Usage: report_failed_samples <step number, e.g. 07>
report_failed_samples() {
    local step="$1"
    [ "${#L3R_FAILED_SAMPLES[@]}" -eq 0 ] && return 0
    echo "[Step $step] ERROR: ${#L3R_FAILED_SAMPLES[@]} sample(s) failed:" >&2
    local _s
    for _s in "${L3R_FAILED_SAMPLES[@]}"; do
        echo "    $_s" >&2
    done
    echo "  Their output files of this step were removed. The other samples are" >&2
    echo "  complete; fix the cause and run step ${step#0} again, or the step that a" >&2
    echo "  message above names." >&2
    return 1
}

# Reads without an RPI are written by step 03 to <barcode>_unclassified.fastq
# and <barcode>_unclassified_ambiguous.fastq. Only these names (with or without
# the barcode in front) are not samples; until v1.2.10 every name that held the
# word anywhere was left out of steps 04 to 11 without a message.
# Usage: is_unassigned_fastq <barcode> <file name>
is_unassigned_fastq() {
    local _stem="${2%.fastq}"
    case "${_stem#"$1"_}" in
        unclassified|unclassified_ambiguous) return 0 ;;
    esac
    return 1
}

# Number of cores for cutadapt in steps 02 and 03.
# THREADS when the caller set it to a whole number above 0 (`L3Rseq run
# --threads N`, or `THREADS={threads}` in a Snakemake rule); otherwise what
# `nproc` reports: all CPUs of the machine, or OMP_NUM_THREADS when that is
# set, which Snakemake does for every job (to the job's threads).
# Until v1.2.10 these steps called cutadapt with --cores=0 (every CPU of the
# machine), whatever --threads or the Snakemake rule said.
cutadapt_cores() {
    local _n="${THREADS:-}"
    case "$_n" in
        ''|*[!0-9]*) _n=$(nproc 2>/dev/null || echo 1) ;;
    esac
    [ "$_n" -ge 1 ] 2>/dev/null || _n=1
    echo "$_n"
}

# cutadapt for raw reads, which can be longer than cutadapt's input buffer.
# On more than one core cutadapt reads its input in pieces of 4 MB and stops
# with "OverflowError: FASTA/FASTQ record does not fit into buffer" when one
# record is larger (a Nanopore read above ~2 Mb, usually a concatemer or
# another artefact). The same command is then run again with a 64 MB buffer
# and, if a record is larger still, on one core, where there is no limit.
# The result is the same as from a run that needed no second try: output
# order does not depend on the buffer or the number of cores.
# Usage: cutadapt_long_reads <cutadapt arguments...>   (stdout: the report)
cutadapt_long_reads() {
    local _out _err _rc=0 _i
    local _extra=("" "--buffer-size=64000000" "--cores=1")
    local _what=("" "with a 64 MB buffer" "on one core")
    _out=$(mktemp); _err=$(mktemp)
    for _i in 0 1 2; do
        _rc=0
        # An option given twice: cutadapt uses the last one.
        cutadapt "$@" ${_extra[$_i]} > "$_out" 2> "$_err" || _rc=$?
        [ "$_rc" -ne 0 ] && [ "$_i" -lt 2 ] \
            && grep -q 'does not fit into buffer' "$_err" || break
        echo "    a read is too long for cutadapt's input buffer; running again ${_what[$((_i + 1))]}" >&2
    done
    cat "$_out"; cat "$_err" >&2
    rm -f "$_out" "$_err"
    return "$_rc"
}

# Stop when every sample of the run is an empty sample (no UMI bin: step 04
# left no_umi_bins.txt in its folder). One such sample is a thin library or an
# RPI that is not in the run; all of them means wrong UMI settings.
# Usage: check_not_all_empty <output_dir>   (returns 1 with a message)
check_not_all_empty() {
    local output_dir="$1" n_all=0 n_empty=0 d
    for d in "$output_dir"/04_umi/*/*/; do
        [ -d "$d" ] || continue
        n_all=$((n_all + 1))
        [ -f "$d/no_umi_bins.txt" ] && n_empty=$((n_empty + 1))
    done
    if [ "$n_all" -gt 0 ] && [ "$n_empty" -eq "$n_all" ]; then
        echo "ERROR: no UMI bins for any of the $n_all sample(s). Check the UMI settings (flanking sequences or probe) and that the RPI file lists the RPIs used in this library." >&2
        return 1
    fi
    return 0
}

# Step logging helpers.
log_step_start() { echo "[Step $1] $2 ..."; }
log_step_done()  { echo "[Step $1] Done. Output in $3"; }
