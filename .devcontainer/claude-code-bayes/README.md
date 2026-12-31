# AI Agent Sandbox + Bayes dev container

`L3Rseq Pipeline (AI Agent Sandbox + Bayes)` is the AI Agent Sandbox container
(`../claude-code/`) plus a `bayes` conda env for Bayesian modelling
(NumPyro/JAX, BlackJAX, PyMC + nutpie, CmdStanPy + CmdStan, ArviZ). It is analysis
tooling: the L3Rseq pipeline does not use it, and it is not in the published
pipeline image.

## What it adds to `../claude-code/`

| Part | Where |
|---|---|
| `bayes` conda env (about 9 GB), installed from an exact package list | local Feature `bayes-env/` (`install.sh`, `conda-linux-64.lock`) |
| Optional GPU pass-through (`--gpus all` when Docker has the NVIDIA runtime) | `hostRequirements.gpu` in `devcontainer.json` |
| `XLA_PYTHON_CLIENT_PREALLOCATE=false` (JAX would otherwise reserve 75% of GPU memory) | `containerEnv` in `devcontainer.json` |
| Pipeline base image fixed at one release (`L3RSEQ_IMAGE_TAG`), not `latest` | `build.args` in `devcontainer.json` |
| A "Bayes env" section appended to `~/.claude/CLAUDE.md` | `CLAUDE.bayes.md`, `postCreateCommand` |

Everything else (Dockerfile, firewall, mounts, ports, commands) is the Claude
Code Sandbox config. `devcontainer.json` here is a copy of
`../claude-code/devcontainer.json` with those additions, because devcontainer
files cannot include one another: a change to one usually belongs in both.

## Why the versions are fixed

A rebuild should give the same environment, so that results do not change
because a container was rebuilt.

- **`bayes` env.** Built from `bayes-env/conda-linux-64.lock`, the exact
  package files of the env as it was on 27 November 2026 (jax 0.12.0.1 with
  the CUDA 12.9 jaxlib, numpyro 0.22.0, pymc 6.4.0, nutpie 0.16.11,
  cmdstan 2.39.0, arviz 1.3.0, numpy 2.5.5, pandas 3.1.1, scipy 1.18.1;
  blackjax 1.7.1 added on 1 December 2026 without changing any of them).
  Before the lock existed the env was solved from lower bounds at every
  rebuild and moved with conda-forge.
- **Pipeline tools.** `L3RSEQ_IMAGE_TAG` selects the release of
  `ghcr.io/akihitomamiya-del/l3rseq` the container is built on. The pipeline
  *code* always comes from the checked-out repository (it is mounted at
  `/workspace`); the tag only fixes the *tools* (minimap2, samtools, racon,
  LoFreq, ...). `../claude-code/` follows `latest`.

To move to newer versions on purpose, see the header of
`bayes-env/install.sh` (env) or change `L3RSEQ_IMAGE_TAG` (tools), rebuild,
and run the check below.

## After every build

```bash
bash .devcontainer/claude-code-bayes/check-bayes-env.sh
```

It takes under a minute and reports whether the env matches the lock, then
runs a small fit with NumPyro (CPU, and GPU if there is one), BlackJAX (CPU),
PyMC + nutpie and CmdStan. A missing GPU is reported as skipped, not as a failure; if you
expected one, check `nvidia-smi` on the host and
`docker info | grep -i nvidia`.

Notes for the GPU (RTX 5090, October 2026): enable float64
(`jax.config.update("jax_enable_x64", True)`), and set
`XLA_FLAGS=--xla_gpu_enable_triton_gemm=false` if NUTS aborts while compiling.

## Switching from the AI Agent Sandbox container

The Claude folder (`~/.claude`: login, memory, session history) and the shell
history live in Docker volumes named after the dev container's id, and a
different config file gives a different id. The new container therefore
starts with an empty Claude folder. To keep the old one, copy the volume once,
on the host:

```bash
# 1. Note the current volume(s) before switching.
docker volume ls --filter name=claude-code-config
# 2. In VS Code: "Dev Containers: Switch Container" (or "Reopen in Container")
#    and choose "L3Rseq Pipeline (AI Agent Sandbox + Bayes)". Let it build,
#    then close the VS Code window so that the container stops.
# 3. List again; the new volume is the one that was not there in step 1.
docker volume ls --filter name=claude-code-config
# 4. Copy old -> new (both containers stopped).
docker run --rm -v <old-volume>:/from:ro -v <new-volume>:/to alpine \
    sh -c 'cp -a /from/. /to/'
# 5. Reopen the folder in the Bayes container, then refresh CLAUDE.md
#    (the copy brought the old one):
cat .devcontainer/claude-code/CLAUDE.template.md .devcontainer/claude-code-bayes/CLAUDE.bayes.md > ~/.claude/CLAUDE.md
```

The same applies to `claude-code-bashhistory-<id>` if the shell history
matters. The `/runs` volume (`l3rseq-runs`) has a fixed name and is shared by
all the configs, so pipeline outputs need no copying.
