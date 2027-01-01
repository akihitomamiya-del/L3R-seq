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

To move the env to newer versions on purpose, see the header of
`bayes-env/install.sh`.

**After every release of the pipeline, review `L3RSEQ_IMAGE_TAG`.**
`git diff <old tag> <new tag> -- .devcontainer/build/Dockerfile` shows which
tools change. Set the new tag when the image of the release is published and
tested, not before: the test of the pull request builds on that image. Then
rebuild as described below.

## Rebuilding: checklist

A rebuild replaces the container. `/workspace` (a folder of the host) and the
volumes stay: `/runs`, `~/.claude`, `~/.codex`, `~/.gemini` and the shell
history. Everything else in the container is lost.

**Before**

1. No job is running, and every agent session has written down where it stands.
2. Files worth keeping are copied out of `/tmp` and the home folder. The
   GitHub login is lost too: run `gh auth login` again afterwards.
3. The wanted branch is checked out. The rebuild reads `devcontainer.json`
   from the checkout, so an old branch brings the old image back:
   `grep L3RSEQ_IMAGE_TAG .devcontainer/claude-code-bayes/devcontainer.json`
4. On the host, about 30 GB are free and `nvidia-smi` works. The locked
   packages are CUDA 12.9: use NVIDIA driver 575 or newer. With a broken
   driver the container does not start; the comment at `hostRequirements` in
   `devcontainer.json` says how to start it on the CPU only.
5. The image of the present container is noted (`docker ps`). It is the way
   back, so prune no images before the checks below have passed.

**Rebuild:** "Dev Containers: Rebuild Container" in VS Code.

**After**

6. Run the check (half a minute). Every line must say `[PASS]`:

   ```bash
   bash .devcontainer/claude-code-bayes/check-bayes-env.sh
   ```

   | Part | A `[FAIL]` or `[SKIP]` means |
   |---|---|
   | Pipeline tools | The container was built on another release than the code expects (step 3). `status 132`: the processor is too old for this racon, which needs AVX2. |
   | Lock file | A locked package could not be installed and the env was solved afresh. Do not compare new fits with old ones. |
   | CPU: NumPyro, BlackJAX, PyMC + nutpie, CmdStan | The named package does not work. |
   | GPU: NumPyro | `[SKIP]`: the container has no GPU and JAX uses the CPU. If you expected one, look at `nvidia-smi` and `docker info \| grep -i nvidia` on the host. |

7. Run the pipeline with the new tools (a few minutes; this stops a running
   viewer):

   ```bash
   PATH=/opt/miniforge/condabin:$PATH bash tests/run_tests.sh --quick --no-viewer
   ```

## Notes for the GPU

Seen with an RTX 5090:

- Enable float64: `jax.config.update("jax_enable_x64", True)`.
- Set `XLA_FLAGS=--xla_gpu_enable_triton_gemm=false` if NUTS aborts while
  compiling.
- Two runs with the same seed can give slightly different draws, because XLA
  chooses its routines by timing them at every start. With
  `--xla_gpu_autotune_level=0` they are the same. Try how fast your model is
  with it.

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
