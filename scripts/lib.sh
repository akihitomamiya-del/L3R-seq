#!/usr/bin/env bash
# lib.sh — Shared utilities for L3Rseq pipeline scripts.
#
# Source from step scripts:
#   source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"

# Iterate barcode/RPI directories (2-level: barcode → RPI).
# Calls: callback bname rpi_name rpi_dir [extra_args...]
# The callback should `return 0` to skip a sample (replaces `continue` in a
# loop). A sample is FAILED when a command in the callback fails: the callback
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
#
# Future: add --flat / --no-rpi modes here to support non-standard barcoding.
L3R_FAILED_SAMPLES=()
iterate_samples() {
    local input_dir="$1"; shift
    local callback="$1"; shift
    local bname rpi_name _rc _had_e=0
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

    for barcode_dir in "$input_dir"/*/; do
        [ -d "$barcode_dir" ] || continue
        bname=$(basename "$barcode_dir")
        for rpi_dir in "$barcode_dir"/*/; do
            [ -d "$rpi_dir" ] || continue
            rpi_name=$(basename "$rpi_dir")
            set +e
            ( set -e; "$callback" "$bname" "$rpi_name" "$rpi_dir" "$@" )
            _rc=$?
            [ "$_had_e" -eq 1 ] && set -e
            if [ "$_rc" -ne 0 ]; then
                echo "  ERROR: $bname/$rpi_name failed (exit status $_rc)" >&2
                L3R_FAILED_SAMPLES+=("$bname/$rpi_name")
                if declare -F "${callback}_on_failure" > /dev/null; then
                    "${callback}_on_failure" "$bname" "$rpi_name" "$rpi_dir" "$@" || true
                fi
            fi
        done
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
    echo "  complete; fix the cause and run step ${step#0} again." >&2
    return 1
}

# Check a prerequisite file or directory exists. Returns 1 with warning if missing.
# Usage: require_input "$file" "$bname" "$rpi" "step_hint" || return 0
require_input() {
    local file="$1" bname="$2" rpi="$3" step_hint="$4"
    if [ ! -f "$file" ] && [ ! -d "$file" ]; then
        echo "  WARNING: Missing $(basename "$file") in $bname/$rpi, skipping (run step $step_hint first)"
        return 1
    fi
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

# Step logging helpers.
log_step_start() { echo "[Step $1] $2 ..."; }
log_step_done()  { echo "[Step $1] Done. Output in $3"; }
