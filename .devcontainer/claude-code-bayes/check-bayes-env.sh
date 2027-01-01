#!/usr/bin/env bash
# Check the "AI Agent Sandbox + Bayes" dev container: the tools of the pipeline
# image it is built on, and the `bayes` conda env.
#
#   bash .devcontainer/claude-code-bayes/check-bayes-env.sh
#
# Run it after every container (re)build (README.md has the whole checklist).
# It takes about half a minute and checks, in this order:
#   1. the pipeline tools are those that the checked-out code expects: the
#      package versions fixed in ../build/Dockerfile, and the patched racon;
#   2. the env exists, and whether its packages are the ones in the lock file
#      (bayes-env/conda-linux-64.lock) or a fresh solve;
#   3. NumPyro NUTS on the CPU (float64);
#   4. the same on the GPU, if the container has one (skipped otherwise);
#   5. BlackJAX NUTS with window adaptation on the CPU (float64);
#   6. PyMC with the nutpie sampler;
#   7. CmdStanPy: compile and run a small Stan program;
#   8. ArviZ reads the results.
# Exit status 0 = nothing failed (a skipped GPU check does not count).
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
ENV_DIR=/opt/miniforge/envs/bayes
LOCK="$HERE/bayes-env/conda-linux-64.lock"
FAILED=0

ok()   { echo "  [PASS] $1"; }
bad()  { echo "  [FAIL] $1"; FAILED=$((FAILED + 1)); }
skip() { echo "  [SKIP] $1"; }

echo "== pipeline tools, image tag in devcontainer.json: $(grep -o '"L3RSEQ_IMAGE_TAG": "[^"]*"' "$HERE/devcontainer.json" | cut -d'"' -f4) =="
# A failure here: the container was built on another release than the
# checked-out code expects, or devcontainer.json has changed since.
if out=$(/opt/miniforge/bin/python - "$REPO/.devcontainer/build/Dockerfile" <<'PY'
"""Are the packages that the Dockerfile fixes as name=version installed?"""
import glob
import re
import sys

text = open(sys.argv[1]).read().replace("\\\n", " ")
fixed = {(env, *package.split("="))
         for env, packages in re.findall(r"mamba (?:create|install) -y -n (\S+)([^&|]*)", text)
         for package in re.findall(r"(?<=\s)[\w.-]+=[\w.]+(?=\s)", packages)}
# (on arm64 lofreq can come from pip)
missing = [f"{env}: {name} {version}" for env, name, version in sorted(fixed)
           if not glob.glob(f"/opt/miniforge/envs/{env}/conda-meta/{name}-{version}[-.]*.json")
           and not glob.glob(f"/opt/miniforge/envs/{env}/lib/python*/site-packages/{name}-{version}*")]
print("not installed: " + ", ".join(missing) if missing else f"{len(fixed)} package versions as in the Dockerfile")
sys.exit(bool(missing) or not fixed)
PY
); then ok "$out"; else bad "$out"; fi
if out=$(bash "$REPO/tests/check_racon.sh" /opt/miniforge/envs/longread_umi/bin/racon 1.5.0-bounded 2>&1); then
    ok "racon 1.5.0-bounded gives the sequences of the original racon"
else
    bad "racon: $out"
fi

echo "== bayes env =="
if [ ! -x "$ENV_DIR/bin/python" ]; then
    bad "$ENV_DIR not found: was the container built from .devcontainer/claude-code-bayes/?"
    exit 1
fi
[ -f "$ENV_DIR/L3RSEQ_BAYES_BUILD" ] && echo "  built: $(cat "$ENV_DIR/L3RSEQ_BAYES_BUILD")"

if [ "$(uname -m)" = "x86_64" ] && [ -f "$LOCK" ]; then
    # Same package files (name-version-build) as the lock?
    want=$(grep '^https' "$LOCK" | sed 's/#.*//; s#.*/##' | sort)
    have=$(/opt/miniforge/bin/conda list -p "$ENV_DIR" --explicit | grep '^https' | sed 's#.*/##' | sort)
    if [ "$want" = "$have" ]; then
        ok "packages are exactly those in the lock file ($(echo "$want" | wc -l) packages)"
    else
        n=$(diff <(echo "$want") <(echo "$have") | grep -c '^[<>]')
        bad "packages differ from the lock file in $n line(s): this env was solved afresh. Compare: diff <(grep ^https $LOCK | sed 's/#.*//; s#.*/##' | sort) <(conda list -n bayes --explicit | grep ^https | sed 's#.*/##' | sort)"
    fi
else
    skip "lock comparison (linux-64 only)"
fi

WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

cat > "$WORK/numpyro_check.py" <<'PY'
"""Tiny NumPyro NUTS fit; prints one RESULT line."""
import sys

import jax

jax.config.update("jax_enable_x64", True)  # float32 gave stuck chains on the GPU
import jax.numpy as jnp
import numpyro
import numpyro.distributions as dist
from numpyro.diagnostics import gelman_rubin
from numpyro.infer import MCMC, NUTS

want = sys.argv[1]  # "cpu" or "gpu"
platform = jax.devices()[0].platform
print(f"jax {jax.__version__}, numpyro {numpyro.__version__}, devices {jax.devices()}")
if want == "gpu" and platform != "gpu":
    print("RESULT skip no GPU visible to JAX")
    sys.exit(0)

y = jnp.asarray(dist.Normal(3.0, 2.0).sample(jax.random.PRNGKey(0), (400,)))


def model(y):
    mu = numpyro.sample("mu", dist.Normal(0.0, 10.0))
    sigma = numpyro.sample("sigma", dist.HalfNormal(5.0))
    numpyro.sample("y", dist.Normal(mu, sigma), obs=y)


mcmc = MCMC(NUTS(model), num_warmup=300, num_samples=300, num_chains=4,
            chain_method="vectorized", progress_bar=False)
mcmc.run(jax.random.PRNGKey(1), y)
s = mcmc.get_samples(group_by_chain=True)
rhat = float(gelman_rubin(s["mu"]))
mu, sigma = float(s["mu"].mean()), float(s["sigma"].mean())
good = rhat < 1.05 and abs(mu - 3.0) < 0.5 and abs(sigma - 2.0) < 0.5
print(f"RESULT {'pass' if good else 'fail'} on {platform}: mu={mu:.2f} sigma={sigma:.2f} r_hat={rhat:.3f}")
PY

cat > "$WORK/blackjax_check.py" <<'PY'
"""Tiny BlackJAX NUTS fit (window adaptation, then 4 chains); prints one RESULT line."""
import jax

jax.config.update("jax_enable_x64", True)
import blackjax
import jax.numpy as jnp
import jax.scipy.stats as st
from numpyro.diagnostics import gelman_rubin

print(f"blackjax {blackjax.__version__}, devices {jax.devices()}")
y = 3.0 + 2.0 * jax.random.normal(jax.random.PRNGKey(0), (400,))


def logdensity(p):
    sigma = jnp.exp(p["log_sigma"])  # + log_sigma below: Jacobian of exp
    return (st.norm.logpdf(p["mu"], 0.0, 10.0) + st.norm.logpdf(sigma, 0.0, 5.0)
            + p["log_sigma"] + st.norm.logpdf(y, p["mu"], sigma).sum())


init = {"mu": jnp.asarray(0.0), "log_sigma": jnp.asarray(0.0)}
warmup = blackjax.window_adaptation(blackjax.nuts, logdensity)
(state, params), _ = warmup.run(jax.random.PRNGKey(1), init, num_steps=300)
nuts = blackjax.nuts(logdensity, **params)


def chain(key):
    def one(s, k):
        s, _ = nuts.step(k, s)
        return s, s.position
    _, pos = jax.lax.scan(one, state, jax.random.split(key, 300))
    return pos


draws = jax.vmap(chain)(jax.random.split(jax.random.PRNGKey(2), 4))
rhat = float(gelman_rubin(draws["mu"]))
mu, sigma = float(draws["mu"].mean()), float(jnp.exp(draws["log_sigma"]).mean())
good = rhat < 1.05 and abs(mu - 3.0) < 0.5 and abs(sigma - 2.0) < 0.5
print(f"RESULT {'pass' if good else 'fail'} blackjax nuts: mu={mu:.2f} sigma={sigma:.2f} r_hat={rhat:.3f}")
PY

cat > "$WORK/pymc_check.py" <<'PY'
"""PyMC + nutpie, then ArviZ on the result; prints RESULT lines."""
import numpy as np
import pymc as pm
import nutpie
import arviz as az

print(f"pymc {pm.__version__}, nutpie {nutpie.__version__}, arviz {az.__version__}")
rng = np.random.default_rng(0)
y = rng.normal(3.0, 2.0, size=400)
with pm.Model():
    mu = pm.Normal("mu", 0.0, 10.0)
    sigma = pm.HalfNormal("sigma", 5.0)
    pm.Normal("y", mu, sigma, observed=y)
    idata = pm.sample(300, tune=300, chains=2, nuts_sampler="nutpie",
                      random_seed=1, progressbar=False)
post = idata.posterior
m, s = float(post["mu"].mean()), float(post["sigma"].mean())
good = abs(m - 3.0) < 0.5 and abs(s - 2.0) < 0.5
print(f"RESULT {'pass' if good else 'fail'} pymc+nutpie: mu={m:.2f} sigma={s:.2f}")
try:
    table = az.summary(idata, var_names=["mu", "sigma"])
    print(f"RESULT pass arviz summary: {len(table)} rows")
except Exception as exc:  # noqa: BLE001 - report any ArviZ API problem
    print(f"RESULT fail arviz summary: {type(exc).__name__}: {exc}")
PY

cat > "$WORK/stan_check.py" <<'PY'
"""CmdStanPy: compile and sample a Bernoulli model; prints one RESULT line."""
import logging
import os
import sys

import cmdstanpy

logging.getLogger("cmdstanpy").setLevel(logging.WARNING)
work = sys.argv[1]
print(f"cmdstanpy {cmdstanpy.__version__}, cmdstan {cmdstanpy.cmdstan_version()}, CMDSTAN={os.environ.get('CMDSTAN')}")
stan = os.path.join(work, "bernoulli.stan")
with open(stan, "w") as fh:
    fh.write("data { int<lower=0> N; array[N] int<lower=0,upper=1> y; }\n"
             "parameters { real<lower=0,upper=1> theta; }\n"
             "model { theta ~ beta(1, 1); y ~ bernoulli(theta); }\n")
model = cmdstanpy.CmdStanModel(stan_file=stan)
fit = model.sample(data={"N": 10, "y": [0, 1, 0, 0, 0, 0, 0, 0, 0, 1]}, chains=2,
                   iter_warmup=300, iter_sampling=300, seed=1, show_progress=False,
                   output_dir=work)
theta = float(fit.stan_variable("theta").mean())
good = abs(theta - 0.25) < 0.1
print(f"RESULT {'pass' if good else 'fail'} cmdstan: theta={theta:.2f}")
PY

# conda run activates the env (which also sets CMDSTAN for cmdstanpy).
run_check() {    # <title> <env assignments or ""> <script> [args...]
    local title="$1" envs="$2" script="$3"; shift 3
    echo "== $title =="
    local out
    # shellcheck disable=SC2086  # $envs is a list of VAR=value words
    out=$(env $envs /opt/miniforge/bin/conda run --no-capture-output -n bayes python "$script" "$@" 2>&1)
    local rc=$?
    echo "$out" | grep -vE '^RESULT ' | grep -E '^(jax|blackjax|pymc|cmdstanpy) ' | sed 's/^/  /'
    local results
    results=$(echo "$out" | grep '^RESULT ')
    if [ -z "$results" ]; then
        bad "$title: no result (exit $rc). Last lines:"
        echo "$out" | tail -8 | sed 's/^/      /'
        return
    fi
    while read -r _ status rest; do
        case "$status" in
            pass) ok "$rest" ;;
            skip) skip "$rest" ;;
            *)    bad "$rest" ;;
        esac
    done <<<"$results"
}

run_check "NumPyro NUTS, CPU" "JAX_PLATFORMS=cpu" "$WORK/numpyro_check.py" cpu
if command -v nvidia-smi >/dev/null 2>&1 && nvidia-smi -L >/dev/null 2>&1; then
    echo "  GPU: $(nvidia-smi --query-gpu=name,driver_version,memory.used,memory.total --format=csv,noheader | head -1)"
    # XLA's Triton GEMM path aborted NUTS compilation on an RTX 5090 (Oct 2026);
    # the analyses switch it off, so the check does too.
    run_check "NumPyro NUTS, GPU" "XLA_PYTHON_CLIENT_PREALLOCATE=false XLA_FLAGS=--xla_gpu_enable_triton_gemm=false" "$WORK/numpyro_check.py" gpu
else
    echo "== NumPyro NUTS, GPU =="
    skip "no GPU in this container (nvidia-smi missing or failing); JAX runs on the CPU"
fi
run_check "BlackJAX NUTS, CPU" "JAX_PLATFORMS=cpu" "$WORK/blackjax_check.py"
run_check "PyMC + nutpie, ArviZ" "" "$WORK/pymc_check.py"
run_check "CmdStanPy" "" "$WORK/stan_check.py" "$WORK"

echo ""
if [ "$FAILED" -eq 0 ]; then
    echo "All checks passed."
else
    echo "$FAILED check(s) FAILED."
    exit 1
fi
