[README](../README.md) | [Adaptation](adaptation.md) | [Requirements](requirements.md) | [Code Overview](code-overview.md) | **Development**

---

# Development

## Claude Code (AI-assisted development)

For running and customizing the pipeline with [Claude Code](https://docs.anthropic.com/en/docs/claude-code). Claude can execute the pipeline for you, explain results, and help you adapt the code to your own gene and organism — useful if you're less comfortable with shell scripting. If you want to modify the pipeline itself, fork the repo first so Claude can commit and push changes to your copy.

A dedicated devcontainer configuration (**L3Rseq Pipeline (AI Agent Sandbox)**) is provided for sandboxed use. It extends the pre-built L3Rseq image with the Claude CLI, a network firewall that limits outbound connections (it lowers, but does not remove, the risk of running Claude with `--dangerously-skip-permissions`: the workspace stays writable and GitHub stays reachable with your credentials), and developer tooling (zsh, git-delta). The firewall restricts outbound network access to GitHub, Anthropic API, npm, VS Code services and the OpenAI and Google services that Codex and Antigravity need (see below). The devcontainer setup is based on Anthropic's [Claude Code DevContainer reference](https://github.com/anthropics/claude-code/tree/main/.devcontainer).

**Getting started:**

1. Fork this repo (if you plan to make changes), then clone your fork
2. Open the repo in VS Code
3. Select **Reopen in Container** > **L3Rseq Pipeline (AI Agent Sandbox)**
4. Run `claude` in the terminal — authenticate interactively on first launch (no API key required)

The same container also runs **Codex** (OpenAI: the `codex` CLI and the Codex VS Code extension) and **Antigravity** (Google: the Antigravity VS Code extension), behind the same firewall. Sign in once each: `codex login --device-auth` in the terminal (ChatGPT plan; turn on device-code login in your ChatGPT security settings first), and the sign-in button in the Antigravity panel. Their logins are kept on Docker volumes across rebuilds. The command-line agents are updated without a rebuild: Claude Code updates itself (or `claude update`), and Codex offers an update when it starts (or `npm install -g @openai/codex@latest`); the updates go into `~/.npm-global`, and the extensions update through the VS Code Marketplace. OpenAI and Google change their server addresses often, so the firewall reaches them through a small proxy inside the container that allows only the hostnames in `.devcontainer/claude-code/egress-allow.txt`; see [authentication](auth.md#codex-and-antigravity).

## Viewer development

The IGV viewer (`igv_viewer/`) is a Node.js web app serving three pages that share a common dataset selector and navigation bar:

| Page | Path | Purpose |
|---|---|---|
| Alignment | `/` | IGV.js BAM tracks for steps 07/09, with sort/group/color by SAM tag |
| UMI analysis | `/umi` | Chart.js histograms of UMI bin size distributions from step 04 |
| Gene counts | `/genes` | Molecule counts, isoform breakdown, and coverage from step 11 |

The server (`server.js`) is a thin HTTP adapter; domain logic lives in `lib/` modules. Client JS is split per page (`js/alignment.js`, `js/umi.js`, `js/genes.js`) with shared utilities in `js/shared.js`. HTML files are slim shells with no inline JS. See [code overview](code-overview.md) for full file-by-file details.

### Development tools

Several tools are available for inspecting and verifying the viewer during development:

- **$\color{red}{\textsf{DEV}}$ overlay** — click the button in the bottom-right corner to toggle. Hover over any element to see its component name and CSS selector. Right-click copies the label to clipboard.
- **Puppeteer screenshots** — headless Chrome captures of any page for visual verification. IGV.js canvases appear blank in headless mode, but layout, headers, controls, and non-canvas elements are visible.
- **Puppeteer DOM tests** — `npm test` in `igv_viewer/` runs the automated checks (dataset loading, track toggles, display modes, etc.; how many run depends on the datasets the viewer finds).
- **Stress tests** — `npm run test:stress` checks what only shows with many tracks, samples and genes (track caps, barcode toggling, cross-page navigation), on the largest dataset of the viewer. GitHub gives it a run of the known molecules ([testing.md](testing.md#known-molecules)).
- **API smoke tests** — curl-based checks that all endpoints return valid JSON and correct HTTP status codes.

In the L3Rseq Pipeline (AI Agent Sandbox), Claude can use these tools directly — taking screenshots, running tests, and inspecting DOM state to verify its own changes without manual checking.

## Running the pipeline with Snakemake

L3Rseq has two equivalent execution paths:

- **Bash dispatcher** — `L3Rseq run --input ... --outdir ... [flags]` (the original)
- **Snakefile** — `snakemake --cores N --configfile config.yaml` (Phase 2 addition)

For the same samples both give the same corrected BAMs, CSVs and gene counts (checked by `tests/run_tests_snake.sh`; the README lists what differs around that). Use whichever fits your workflow — the dispatcher is simpler for one-off CLI runs, while Snakemake gives you resume-from-failure, DAG parallelism across `{barcode, RPI}` samples, and a declarative configuration surface.

### Quick start

```bash
# 1. Edit config.yaml to point at your input/output dirs and reference
$EDITOR config.yaml

# 2. Activate the Python env (Snakemake itself lives here, alongside pysam)
conda activate l3rseq_py

# 3. Dry-run to verify the DAG looks right
snakemake --cores 4 --configfile config.yaml --dry-run

# 4. Execute
snakemake --cores 4 --configfile config.yaml
```

### Useful flags

| Flag | What it does |
|---|---|
| `--cores N` | Max parallel jobs (set to your CPU count) |
| `--dry-run` | Show what would run without executing |
| `--forcerun <rule>` | Re-run a specific rule even if outputs exist |
| `--until <rule>` | Stop after a specific rule. The samples are known only after `demux`: in a fresh output folder start with `--until demux`, then for example `--until map`. Without the first command the second one does nothing |
| `--config key=value` | Override any config.yaml value (e.g. `--config pattern=CT,AG`) |
| `--configfile <path>` | Use an alternate YAML (e.g. `experiments/slam.yaml`) |
| `--rerun-incomplete` | Restart only the jobs that didn't finish cleanly |

### Resume-from-failure

Snakemake automatically tracks which outputs exist and re-runs only the missing jobs. Killing a run with Ctrl-C and re-launching the same command will pick up where it left off. Use a fresh output folder for other raw reads, other settings or another version of the pipeline (see [run folders](run-folders.md)).

### Step 11 (gene counting) requires explicit opt-in

The gene-counting rule is gated on `regions: ""` in `config.yaml` being non-empty. To run the full pipeline including step 11:

```bash
snakemake --cores 4 --configfile config.yaml \
          --config regions=tests/data/test_regions.tsv min_frac=0.3
```

The `min_frac=0.3` override is needed for the synthetic test fixture (whose consensus reads are ~500bp fragments of a 1300bp region); for amplicons keep the default `min_frac=0.95`. Reads that cover only a small part of a region, as with a whole genome as reference, need a lower value (see `config.yaml`).

### Single source of truth (config.yaml)

As of Phase 4 (config centralization), `config.yaml` is canonical for all pipeline step defaults. Both execution paths read from it:

- **Snakefile** — reads `config.yaml` natively via `snakemake --configfile config.yaml`.
- **Bash dispatcher** — loads `config.yaml` via `scripts/load_config.sh`, which shells out to `python -m l3rseq.config` (in the `l3rseq_py` env) and emits bash assignments. The dispatcher also keeps a pure-bash `_fallback_defaults` block in `load_config.sh` as a safety net for when `config.yaml` or `l3rseq_py` isn't available. `scripts/check_config_sync.py` runs in CI to guarantee the fallback block stays identical to `config.yaml` for the keys that both have.

Precedence in the dispatcher: **CLI flag > config.yaml (via `--config-file`) > fallback defaults**.

`config.sh` is now a small file holding only the values that don't belong in YAML: conda environment names (`ENV_*`) and `$(nproc)`-derived thread counts computed per host.

#### Per-experiment configs (`--config-file`)

The in-repo `config.yaml` ships with test-fixture values for `ref`, `input_dir`, etc. — they drive the Snakemake quick-test fixture. The bash dispatcher does **not** auto-load these. To use a YAML file from the dispatcher, pass it explicitly:

```bash
# Copy the shipped config as a starting point
cp config.yaml experiments/slam.yaml
$EDITOR experiments/slam.yaml     # tweak pattern, thresholds, paths

# Run the dispatcher with that file (--config-file can appear anywhere)
./L3Rseq --config-file experiments/slam.yaml run --input data/slam_run1 --outdir runs/slam_run1

# Any CLI flag still overrides the YAML value (CLI > YAML > fallback)
./L3Rseq --config-file experiments/slam.yaml run --pattern AG ...
```

The same file works for the Snakemake path: `snakemake --configfile experiments/slam.yaml --cores 4`.

#### Adding a new parameter

1. Add the key to `config.yaml` with its default value.
2. Add the matching bash assignment to `_fallback_defaults()` in `scripts/load_config.sh`.
3. Extend `YAML_TO_BASH` in `src/l3rseq/config.py` to register the mapping.
4. If the parameter decides the output of a step, add it to the entry of that step in `STEPS` (`src/l3rseq/records.py`) and to the `begin_step` call in the script of the step. Without this, results made with the old value pass as up to date.
5. Run `PYTHONPATH=src python3 scripts/check_config_sync.py` locally to confirm sync.

CI runs the same check. It compares only the keys registered in step 3, so it does not notice a missing step 3 or 4.

---

[README](../README.md) | [Adaptation](adaptation.md) | [Requirements](requirements.md) | [Code Overview](code-overview.md) | **Development**
