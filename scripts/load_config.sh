#!/bin/bash
# load_config.sh -- YAML config loader for the L3Rseq dispatcher.
#
# Sourced by the L3Rseq bash dispatcher at startup. Exposes two functions:
#
#   _fallback_defaults   -- writes hardcoded DEFAULT_* values to the current
#                           shell. This is the pure-bash safety net used when
#                           config.yaml is missing or the l3rseq_py env isn't
#                           installed. Values here MUST stay in sync with
#                           config.yaml — scripts/check_config_sync.py enforces
#                           this on every PR.
#
#   l3rseq_load_config   -- usage: eval "$(l3rseq_load_config [<yaml_path>])"
#                           Shells out to `python -m l3rseq.config` in the
#                           l3rseq_py env and emits bash assignments. Falls
#                           back silently if the env or file is unavailable,
#                           so the caller should always invoke
#                           _fallback_defaults first to guarantee a floor.
#
# Precedence in the dispatcher:
#     CLI flag > YAML value (YAML_*) > fallback DEFAULT_*
#
# A config file that was asked for but cannot be loaded stops the dispatcher
# (l3rseq_load_config returns 1); it does not fall back to the defaults.

# ---------------------------------------------------------------------------
# _fallback_defaults — pure-bash defaults (the floor of the precedence stack)
#
# These values must match config.yaml. scripts/check_config_sync.py parses
# this function's body and compares each assignment against the YAML file.
# Edit both in lockstep, or extend YAML_TO_BASH in src/l3rseq/config.py if
# you are adding a new key.
# ---------------------------------------------------------------------------
_fallback_defaults() {
    # Step 02 — adapter trimming (cutadapt)
    DEFAULT_ADAPTER_FWD='CAAGCAGAAGACGGCATACGAGATNNNNNNGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA;min_overlap=63'
    DEFAULT_ADAPTER_REV='TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACNNNNNNATCTCGTATGCCGTCTTCTGCTTG;min_overlap=63'
    DEFAULT_ADAPTER_TRIM3='TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACNNNNNNATCTCGTATGCCGTCTTCTGCTTG$'
    DEFAULT_ERROR_RATE=0.2

    # Step 03 — RPI demultiplexing
    DEFAULT_DEMUX_ERROR_RATE=1
    DEFAULT_DEMUX_MIN_OVERLAP=20
    DEFAULT_DEMUX_DROP_AMBIGUOUS=0

    # Step 04 — UMI extraction (both methods)
    DEFAULT_UMI_LEN=15
    DEFAULT_SIZE_THRESH=3          # minimum reads per UMI group

    # Step 04 — UMIC-seq method only
    DEFAULT_UMI_LOC=down
    DEFAULT_MIN_PROBE_SCORE=33
    DEFAULT_ALN_THRESH=24
    DEFAULT_CLUSTER_STEPS='15 29 1'
    DEFAULT_SAMPLE_SIZE=50

    # Step 04 — longread-umi method only (the default method)
    DEFAULT_UMI_FLANK5=CTGAC
    DEFAULT_UMI_FLANK3=TGGAATTCTCGGGTGCCAAGGA
    DEFAULT_UMI_FLANK_ERRORS=3     # errors allowed in the long flank
    DEFAULT_UMI_JOIN_RATIO=5       # 0 = UMIs one substitution or one inserted base apart are not joined
    DEFAULT_UMI_JOIN_LENGTH_TOL=20 # 0 = joined whatever the read lengths

    # Step 05 — consensus (racon)
    DEFAULT_CONSENSUS_ROUNDS=4
    DEFAULT_CONSENSUS_PRESET='lr:hq -f 50'   # minimap2: preset, then further options
    DEFAULT_CONSENSUS_RACON_ARGS=""
    DEFAULT_CONSENSUS_WINDOW=auto   # or a number of bases; 500 = v1.2.10 and earlier
    DEFAULT_CONSENSUS_RUN_VOTE=1    # runs of one base: median length of the reads

    # Step 06 — target extraction (cutadapt)
    DEFAULT_TARGET_FWD=CTACGCGCAAATTCTCATTGG
    DEFAULT_TARGET_REV=CTGACNNNNNNNNNNNNNNNTGGAATTCTCGGGTGCCAAGGAACTCCAGTCA
    DEFAULT_TARGET_MIN_OVERLAP=52

    # Step 07 — mapping (minimap2)
    DEFAULT_MAP_PRESET=lr:hq
    DEFAULT_MAP_SECOND_PASS='-k11 -w5 -n2 -m20 -s40'   # "" = no second pass

    # Step 08 — variants (LoFreq)
    DEFAULT_MIN_AF=0.01
    DEFAULT_LOFREQ_ARGS=""
    DEFAULT_LOFREQ_STRAND_FILTER=0   # 1 = keep LoFreq's strand-bias filter (v1.2.10)
    DEFAULT_PATTERN=CT

    # Step 09 — tail correction
    DEFAULT_CLIP_THRESH=50
}

# ---------------------------------------------------------------------------
# l3rseq_load_config — emit bash assignments parsed from a YAML file.
#
# Usage:   eval "$(l3rseq_load_config <yaml_path>)"
#
# On success: writes `DEFAULT_<KEY>=<value>` and `YAML_<KEY>=<value>` lines
# to stdout; the caller evals them to overlay defaults and expose run-scoped
# keys. With no file name, or a file that does not exist, it writes nothing
# and returns 0. If the file exists but cannot be loaded (no python, YAML
# syntax error) it writes nothing to stdout, explains on stderr and returns 1:
# the dispatcher stops, because the file was asked for with --config-file.
# ---------------------------------------------------------------------------
l3rseq_load_config() {
    local yaml_path="${1:-}"
    if [ -z "$yaml_path" ] || [ ! -f "$yaml_path" ]; then
        return 0
    fi

    local script_dir
    script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
    local src_dir="$script_dir/src"

    # Prefer the l3rseq_py conda env's python if we can find it without
    # activating a whole subshell environment. Fall back to system python3
    # if the user set PYTHONPATH themselves. Either way, we only emit output
    # if the python helper exits 0.
    local py
    if [ -x "/opt/miniforge/envs/l3rseq_py/bin/python" ]; then
        py="/opt/miniforge/envs/l3rseq_py/bin/python"
    elif command -v python3 >/dev/null 2>&1; then
        py="python3"
    else
        echo "[load_config] python3 not found: cannot read $yaml_path" >&2
        return 1
    fi

    # stderr is not captured: python's messages go to the terminal, and only
    # the assignments on stdout are handed to `eval`.
    local output
    if ! output="$(PYTHONPATH="$src_dir" "$py" -m l3rseq.config \
                    --config-file "$yaml_path" --mode bash)"; then
        echo "[load_config] failed to parse $yaml_path" >&2
        return 1
    fi
    printf '%s\n' "$output"
}
