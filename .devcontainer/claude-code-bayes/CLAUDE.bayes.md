
## Bayes env (AI Agent Sandbox + Bayes container only)

This container was built from `.devcontainer/claude-code-bayes/`, which adds
one more read-only conda env to the table under "Container environment":

| Env | Tools | Used by |
|---|---|---|
| `bayes` | jax + numpyro (CUDA build on amd64), blackjax, pymc + nutpie, cmdstanpy + cmdstan, arviz, pandas, scipy, matplotlib | Bayesian analyses only — not in the ghcr pipeline image or the plain `claude-code/` container; use `conda run -n bayes` |

The env is installed from an exact package list
(`.devcontainer/claude-code-bayes/bayes-env/conda-linux-64.lock`), and the
pipeline base image is fixed by `L3RSEQ_IMAGE_TAG` in that folder's
`devcontainer.json`, so a rebuild does not change versions. After a rebuild
run `bash .devcontainer/claude-code-bayes/check-bayes-env.sh` (under a
minute): it compares the env with the lock and runs small NumPyro (CPU and
GPU), BlackJAX (CPU), PyMC + nutpie and CmdStan fits. Updating versions is deliberate: see
the header of `bayes-env/install.sh`.

GPU: `hostRequirements.gpu: "optional"` passes the host GPU through when
Docker has the NVIDIA Container Toolkit; check with
`conda run -n bayes python -c "import jax; print(jax.devices())"`.
`[CpuDevice(id=0)]` plus a "Jax plugin configuration error ... cuInit"
traceback means no GPU was attached to this container (a host-side issue;
nothing to install in here). JAX/NumPyro still run on CPU.

This section is appended to `~/.claude/CLAUDE.md` by this config's
`postCreateCommand`; its source is
`.devcontainer/claude-code-bayes/CLAUDE.bayes.md`. Quick sync here:
`cat .devcontainer/claude-code/CLAUDE.md .devcontainer/claude-code-bayes/CLAUDE.bayes.md > ~/.claude/CLAUDE.md`
