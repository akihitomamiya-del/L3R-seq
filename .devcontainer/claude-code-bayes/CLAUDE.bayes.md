
## Bayes env (Bayes container only)

- `bayes` (JAX, NumPyro, BlackJAX, PyMC, nutpie, CmdStan, ArviZ) is for Bayesian
  analyses only: `conda run -n bayes python ...`.
- Before and after a rebuild follow the checklist in
  `.devcontainer/claude-code-bayes/README.md`. The check is
  `bash .devcontainer/claude-code-bayes/check-bayes-env.sh`.
- GPU: `conda run -n bayes python -c "import jax; print(jax.devices())"`. Only
  `CpuDevice` means that the host gave this container no GPU; nothing to install.
- Its versions are fixed on purpose; the header of
  `.devcontainer/claude-code-bayes/bayes-env/install.sh` says how to change them.
