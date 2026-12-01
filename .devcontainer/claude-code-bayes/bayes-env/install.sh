#!/usr/bin/env bash
# bayes — Bayesian modelling env (analysis tooling, not used by the pipeline).
#
# Runs as root at image build time, as a local devcontainer Feature of the
# "Claude Code + Bayes" config. It is layered on top of the image built from
# ../claude-code/Dockerfile, so neither that image nor the published pipeline
# image (build/Dockerfile -> ghcr) changes.
#
# NumPyro/JAX for vectorised NUTS (CPU, or GPU when the container has one:
# see hostRequirements in devcontainer.json), PyMC + nutpie, CmdStanPy +
# CmdStan to run Stan programs (e.g. brms::make_stancode() output) as
# cross-checks against R analyses, ArviZ for diagnostics.
#
# The env is built to be the SAME on every rebuild. Before this file existed
# the env was solved from lower bounds only ("jax>=0.4.30", ...), so each
# container rebuild silently moved the whole stack to whatever conda-forge had
# that day (October 2026: jax 0.10; 27 November 2026: jax 0.12, pymc 6.4,
# numpy 2.5, pandas 3.1). Three ways, tried in this order:
#   1. linux-64: install the exact package files listed in conda-linux-64.lock
#      (no solving; CUDA build of jaxlib, which falls back to the CPU when no
#      GPU is visible);
#   2. otherwise (arm64, or a locked file is gone from conda-forge): solve with
#      the versions in PINS below, which are the top-level versions of the lock;
#   3. only if that fails too: solve from lower bounds, as before.
# Which one was used is written to <env>/L3RSEQ_BAYES_BUILD and reported by
# ../check-bayes-env.sh, which also compares the env with the lock.
#
# To update the env on purpose: change PINS, rebuild, run check-bayes-env.sh
# and your own checks, then refresh the lock from inside the container:
#   conda list -n bayes --explicit --md5 \
#     > .devcontainer/claude-code-bayes/bayes-env/conda-linux-64.lock
#
# Use: conda run -n bayes python ...   (activation also sets CMDSTAN)
set -euo pipefail

MAMBA=/opt/miniforge/bin/mamba
ENV_DIR=/opt/miniforge/envs/bayes
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LOCK="$HERE/conda-linux-64.lock"

if [ ! -x "$MAMBA" ]; then
    echo "[bayes-env] $MAMBA not found: this Feature needs the L3Rseq base image" >&2
    exit 1
fi

# Top-level versions of conda-linux-64.lock (keep the two in step).
PINS=(
    python=3.12
    jax=0.12.0.1
    numpyro=0.22.0
    pymc=6.4.0
    nutpie=0.16.11
    cmdstanpy=1.3.2
    cmdstan=2.39.0
    arviz=1.3.0
    numpy=2.5.5
    pandas=3.1.1
    scipy=1.18.1
    matplotlib=3.11.2
)
# What the env was solved from before the pins (last resort only).
LOOSE=(
    python=3.12 'jax>=0.4.30' 'numpyro>=0.15' 'pymc>=5.16' 'nutpie>=0.13'
    'cmdstanpy>=1.2' 'cmdstan>=2.35' 'arviz>=0.19' 'pandas>=2' 'scipy>=1.13'
    'matplotlib>=3.8'
)

# amd64 gets the CUDA build of jaxlib (conda-forge builds include sm_120,
# i.e. RTX 50xx / Blackwell). CONDA_OVERRIDE_CUDA lets the solver pick the
# CUDA build where the image is built without a GPU. arm64 gets the CPU build.
if [ "$(uname -m)" = "x86_64" ]; then
    export CONDA_OVERRIDE_CUDA=12.9
    JAXLIB_PINNED='jaxlib=0.12.0.1=cuda129*'
    JAXLIB_LOOSE='jaxlib=*=cuda*'
else
    JAXLIB_PINNED='jaxlib=0.12.0.1=cpu*'
    JAXLIB_LOOSE='jaxlib=*=cpu*'
fi

how=""
if [ "$(uname -m)" = "x86_64" ] && [ -f "$LOCK" ]; then
    if "$MAMBA" create -y -n bayes --file "$LOCK"; then
        how="lock file (conda-linux-64.lock)"
    else
        echo "[bayes-env] WARNING: the lock file could not be installed; solving from the version pins instead" >&2
        rm -rf "$ENV_DIR"
    fi
fi
if [ -z "$how" ]; then
    if "$MAMBA" create -y -n bayes -c conda-forge "${PINS[@]}" "$JAXLIB_PINNED"; then
        how="solve from the version pins in install.sh ($(uname -m)); transitive packages may differ from the lock"
    else
        echo "[bayes-env] WARNING: the pinned versions could not be solved; solving from lower bounds (versions WILL differ)" >&2
        rm -rf "$ENV_DIR"
        "$MAMBA" create -y -n bayes -c conda-forge "${LOOSE[@]}" "$JAXLIB_LOOSE"
        how="solve from LOWER BOUNDS ONLY: versions differ from the lock, check before trusting old results"
    fi
fi

# BlackJAX (ChEES-HMC / MEADS: samplers in which all chains take the same number of steps, for many chains on the
# GPU; trial of 2026-12). Added on top of the env without changing any package already installed
# (--freeze-installed), so everything in the lock stays as it is. If it cannot be added, the build goes on
# without it. After a successful rebuild check-bayes-env.sh reports the extra packages as a difference from
# the lock: refresh the lock (command in the header) once the trial is judged worth keeping.
if "$MAMBA" install -y -n bayes -c conda-forge --freeze-installed blackjax; then
    how="$how + blackjax (added with --freeze-installed)"
else
    echo "[bayes-env] WARNING: blackjax could not be added without changing installed packages; env left as it was" >&2
fi

echo "$(date -u +%Y-%m-%dT%H:%MZ) from $how" > "$ENV_DIR/L3RSEQ_BAYES_BUILD"
echo "[bayes-env] built from: $how"

"$MAMBA" clean -afy
chmod -R a+rX "$ENV_DIR"
