# L3Rseq — Claude Code Guidelines

## Memory

Actively use the memory system (`~/.claude/projects/-workspace/memory/`).
Save user preferences, feedback corrections, and project context as they
come up — don't wait to be asked. When you find a fix for a non-obvious
bug or environment issue, save it so the same problem is never debugged
twice. Personal details stay in memory files (not committed); only
behavioral instructions belong in this CLAUDE.md.

## Proactive workflow tips

Suggest these once per session, only when relevant:
- **`/loop`** for iterative debugging (e.g., `/loop 2m bash tests/run_tests.sh --quick`)
- **`/plan`** before complex multi-step changes
- **Custom slash commands** (`.claude/commands/`) for repeated workflows
- **Hooks** when the user keeps forgetting a step
- **Parallel subagents** for independent debugging
- **`/effort low`** for simple lookups

## After confirming a fix

Once verified (tests pass, manual checks succeed), **immediately offer to
commit and push**. Confirmed fixes sitting uncommitted risk being lost to
container restarts.

## Container environment

Sandboxed devcontainer with a network firewall: only GitHub, npm,
Anthropic APIs and the hosts in `.devcontainer/claude-code/egress-allow.txt`
(OpenAI and Google for Codex and Antigravity, see below) are reachable —
`apt-get install`, `pip install`, and arbitrary `curl` will fail.

**Conda envs are pre-built and read-only** — activate before use:

| Env | Tools | Used by |
|---|---|---|
| `longread_umi` | samtools, minimap2, bwa, racon, cutadapt, vsearch, parallel, pigz | most pipeline steps |
| `cutadaptenv` | cutadapt | steps 03, 06 |
| `NanoporeMap` | minimap2, samtools, bcftools | step 07, demo data |
| `LoFreq` | lofreq, bcftools | step 08 |
| `UMIC-seq` | python3, biopython, scikit-bio | alt UMI method |
| `Entrez` | efetch, esearch | NCBI fetch |
| `analysis` | matplotlib, numpy | plotting |
| `l3rseq_py` | pysam, biopython, pyranges, snakemake, pandas, scipy, pytest, ruff, mypy | steps 09-11, `discover-introns` + dev tooling |

The `L3Rseq` dispatcher handles env activation automatically. The IGV
viewer auto-starts on port 8080 via `postStartCommand`. Puppeteer + Chrome
is available (use `--no-sandbox`).

**Auth**: browser login (`claude /login`) or host-injected
`CLAUDE_CODE_OAUTH_TOKEN` (precedence: env var > credentials file >
prompt). Verify with `claude -p "say pong"`. Setup: `docs/auth.md`.

## Codex and Antigravity (same container)

The `claude-code/` and `claude-code-bayes/` containers also carry two other
coding agents. Both run inside the container, behind the same firewall:

- **Codex** (OpenAI): CLI `codex` (npm `@openai/codex`, installed at build)
  and the VS Code extension `openai.chatgpt`. Log in once with
  `codex login --device-auth` (ChatGPT plan; enable device-code login in the
  ChatGPT security settings first). Login + settings live in `~/.codex` (named
  volume). `config.toml` is seeded from
  `.devcontainer/claude-code/codex-config.toml` if missing:
  `sandbox_mode = "danger-full-access"` because Codex's bubblewrap sandbox
  cannot create namespaces in this unprivileged container (the container and
  firewall are the boundary, as for Claude), no analytics,
  and `[features] remote_plugin = false`: the plugins installed in the
  ChatGPT account are not downloaded (they come from OpenAI file storage,
  which the proxy refuses; user decision 2026-12-05). A `config.toml` seeded
  earlier keeps its old settings: add such a line there by hand.
  Without a sandbox Codex runs commands without asking except forced `rm`
  (default approval policy; Codex 0.174 rejects `approval_policy =
  "untrusted"` in config.toml and then refuses to start).
- **Antigravity** (Google): the VS Code extension `Google.google-antigravity`;
  its agent (`agy`) runs in the container. Sign in from its panel. Tokens and
  the agent binary live in `~/.gemini` (named volume). The Antigravity IDE's
  own dev-container mode was NOT chosen: it reportedly skips
  `postStartCommand`, so the firewall would never start.
- **Egress proxy** (`egress-proxy-start.sh`, run by `init-firewall.sh`):
  OpenAI is behind Cloudflare and Google's API hosts rotate addresses, so the
  firewall's resolve-once address list cannot hold them. Any HTTPS connection
  to an address outside that list is redirected to a local nginx (user
  `egress-proxy`) that reads the requested hostname from the TLS handshake
  (no decryption), resolves it itself and connects only to hostnames in
  `.devcontainer/claude-code/egress-allow.txt`. Keep that list short: hosts
  through which anyone can store data are left out unless a tool cannot work
  without them (`api.openai.com` is out; `storage.googleapis.com` is in only
  because the Antigravity extension downloads its agent from it).
  `egress-denied` lists refused hostnames. To allow one: add
  it to the file and rebuild, or without a rebuild as root from the Docker
  host (`docker exec -u 0 <ctr> ...`, steps in the script's header; an agent
  in the container cannot do this). Status: `/run/firewall/proxy-status`
  (yellow banner when it failed; the rest of the firewall is unaffected).
- **Firewall rules that also changed with this** (all checked by the CI job
  `devcontainer-sandbox.yml`, which builds the image): `sudo
  start-firewall.sh` refuses to run while the firewall is up (marker chain
  `FW_READY`; a re-run used to open egress for seconds while the rules were
  rebuilt); sudo allows both helper scripts only without arguments; DNS only
  to the resolvers in `/etc/resolv.conf`; IPv6 closed except loopback; red
  "has not run" banner when the firewall was not set up in the current start
  of the container (`/run` survives a restart, the rules do not, so
  `/run/firewall/status` counts only with a matching `start-id`): check with
  `sh /usr/local/bin/firewall-warning.sh` (no output = up), not with
  `cat /run/firewall/status`. Re-initialise
  deliberately only as root from the host:
  `docker exec -u 0 <ctr> /usr/local/bin/init-firewall.sh`. Outbound SSH
  only to the address allowlist (GitHub): VS Code forwards the user's SSH
  agent into the container, and the Docker host's sshd is reachable on the
  bridge, so open port 22 let any process log in to the host (user decision
  2026-12-05: no ssh/scp from the container to other machines).

## Updating the agents (no rebuild)

- **Claude Code CLI** updates itself (or `claude update`). **Codex CLI**
  offers an update when it starts, or run
  `npm install -g @openai/codex@latest`. Both install into `~/.npm-global`
  (`NPM_CONFIG_PREFIX`, and first on `PATH`; both set in `devcontainer.json`).
- The copies the image was built with are in `/usr/local/share/npm-global`
  and run until the first update. That folder keeps uid 1000 when
  `updateRemoteUserUID` gives `vscode` the host user's uid, so nothing can be
  updated in it; and a plain rebuild reuses the cached `npm install` layer, so
  only a rebuild without cache (Bayes env included) brought new versions.
- `~/.npm-global` is not a volume: a rebuild goes back to the image's copies.
  `command -v claude codex` shows which copies run.
- The VS Code extensions (Claude Code, Codex, Antigravity) update through the
  Marketplace; Antigravity's agent (`agy`) updates itself in `~/.gemini`.

## Step 04 RPI parallelism

Step 04 runs N RPIs concurrently via `--umi-parallel-jobs N` (or
`UMI_PARALLEL_JOBS=N`). Default 1. Threads divided evenly. Output
byte-identical to serial. On 64-core hosts: `longread-umi` → 8 (~4-8×);
`umic-seq` → 4 (~6-7×, internal multiprocessing.Pool — don't oversubscribe).
(The benchmark notes were removed from `docs/` after v1.2.1; they are in the
git history at that tag.)

## Steps 04-05: where the time goes

Steps 04 and 05 are nearly all of a run's time. After v1.2.3 both were made
faster without changing their output:

- **Step 04** (`umi_binning_single.sh`): the bins are joined, counted and
  sorted by one gawk process and a shell loop; no process is started per bin.
- **Step 05** (`consensus_racon.sh`): xargs starts `--threads` shells and
  each takes up to 16 bins (was one GNU parallel job per bin); polishing
  stops when a round returns the sequence it was given, because minimap2 and
  racon would return it again in every later round (no random numbers, one
  thread). `L3RSEQ_RACON_ALL_ROUNDS=1` runs all rounds;
  `L3RSEQ_RACON_ROUNDS_LOG=<file>` records the rounds each bin ran.
- **Measured** (Snakemake, 32 cores, steps 04-05, v1.2.3 against the new
  code on the same reads): Nanopore run of 18 samples 10.6 → 2.5 min;
  PacBio HiFi run of 153 samples 44.5 → 8.3 min. Every bin and every
  consensus sequence identical. With the early stop a bin runs 1.9 rounds on
  average with Nanopore reads and 1.3-1.4 with HiFi reads, instead of 4.
  Step 05 is now about 90% of the two steps.
- **Check on a run of your own**: `tests/benchmarks/diff_umi_consensus.sh
  <run A> <run B>` compares every bin and consensus file of two run folders.
- **Order of the sequences in `consensus_*.fa`**: by bin number since
  v1.2.4 (`sort -V`), so two runs on the same reads give the same files up
  to the CSV of step 10. Until v1.2.3 it was the order in which `find`
  listed the bin folders; GNU find lists a folder of more than 10,000
  entries by inode number, so for such a sample the order (and the row order
  of the later BAM and CSV files) differed from run to run. Against a run
  made with v1.2.3 or earlier, compare sorted records or rows.
- **racon and small bins**: a stretch is corrected only where at least two
  reads cover it. A bin of one read gives no sequence. In a bin of two reads
  no error can be outvoted: the result is the seed read or a mix of the two
  decided by base quality. Keep `umi_size_thresh` at 3 for Nanopore.
- **Long poly(A) tails: `consensus_preset: "lr:hq -f 50"`** (the default;
  `lr:hq` until v1.2.9). The value is what minimap2 gets after `-x`: the
  preset, then further options. Without `-f 50` a bin of hundreds of reads
  with a tail of 300 A's or more takes minutes to hours per bin (every
  position of the tail is paired with every other): 701 reads with 636 A's
  584 s → 2.1 s. Same consensus in 203,480 HiFi bins; in 196,028 Nanopore
  bins one tail came out 8 A's shorter (its reads disagree by 36). A bin
  that gives no consensus with the options is polished again with the
  preset alone (step 05 gives the number; none in the real runs, some in
  made-up 4-read bins with 6% errors). A config file written for v1.2.9 or
  earlier keeps `lr:hq`: add ` -f 50` there. See `docs/troubleshooting.md`.

## Fast output volume (`/runs`)

Docker named volume `l3rseq-runs` mounted at `/runs` (ext4). Post-create
hook symlinks `/workspace/runs → /runs`. `TMPDIR=/runs/.tmp`. Survives
container rebuilds; only `docker volume rm l3rseq-runs` deletes it.
Bypasses Windows-host 9P overhead — ~30× speedup on Windows/WSL2.
**No-op on native Linux** (already on ext4) but kept for portability.

Inspect/back-up:
```bash
docker volume ls
docker run --rm -v l3rseq-runs:/data -v "$PWD:/out" alpine \
    tar czf /out/runs-backup.tar.gz -C /data .
```

## Devcontainer configurations

| Directory | Notes |
|---|---|
| `devcontainer.json` (root) | Default for Codespaces. Pre-built ghcr image. No Claude CLI. |
| `claude-code/` | Builds Dockerfile. Adds Claude and Codex CLIs, the Codex and Antigravity extensions, firewall + egress proxy, dev tooling. |
| `claude-code-bayes/` | Same as `claude-code/`, plus a `bayes` conda env (NumPyro/JAX, PyMC, CmdStan) installed from an exact package list, optional GPU pass-through, and a fixed pipeline image tag. Analysis only; see its README. |
| `build/` | Builds Dockerfile. For testing local image changes. |

The two `claude-code*` configs are shown in VS Code as "L3Rseq Pipeline (AI
Agent Sandbox)" and "L3Rseq Pipeline (AI Agent Sandbox + Bayes)". Keep the
folder names: the volumes (`~/.claude` with login and memory, `~/.codex`,
`~/.gemini`, shell history) are named with `${devcontainerId}`, a hash of the
workspace path and the config file path, so a renamed folder starts with
empty volumes (the old ones stay on the host). The shown `name` is not in
the hash.

## Docker image publishing

Base: `ghcr.io/akihitomamiya-del/l3rseq`. CI publishes on version tags:
```bash
git tag v1.0.XX && git push origin v1.0.XX
```
The workflow builds amd64 + arm64, publishes `:v1.0.XX`, tests that image,
and only then moves `:latest`. A tag with a hyphen (`v1.0.XX-rc1`) is built
and tested but never becomes `:latest`: use one to rehearse a release, in
particular after a Dockerfile change (it cannot be built inside this
container).

Which image a dev container is built on: `claude-code/` follows `:latest`
(rebuild to pick up a release); `claude-code-bayes/` stays on the tag in its
`devcontainer.json` (`L3RSEQ_IMAGE_TAG`) until that is changed on purpose.

## Branch protection

`main` (set 2026-04-25): force pushes blocked, branch deletion blocked,
no PR/review/check-gating (solo-dev), `enforce_admins = false` (owner can
bypass). Inspect: `gh api repos/akihitomamiya-del/L3R-seq/branches/main/protection`.

### CLAUDE.md copies (keep in sync)

Three copies — update all three when changing this file:
1. `.devcontainer/claude-code/CLAUDE.md` — **committed** template
2. `~/.claude/CLAUDE.md` — **active** (what Claude reads; on a Docker volume)
3. `/workspace/CLAUDE.md` — **gitignored**, may not exist

Quick sync: `cp .devcontainer/claude-code/CLAUDE.md ~/.claude/CLAUDE.md`
(in the `claude-code-bayes/` container also append
`.devcontainer/claude-code-bayes/CLAUDE.bayes.md`; its README has the command).

## Before starting work

`git fetch --all && git pull` on `main`. Upstream fixes may already
address the issue.

## Common gotchas

- **Inverted `.gitignore`**: repo ignores `*` and allowlists with `!`-prefix.
  New files won't be staged unless their path is allowlisted.
  `/workspace/CLAUDE.md` is gitignored — never commit it; tracked copy is
  `.devcontainer/claude-code/CLAUDE.md`.
- **Line endings**: `.gitattributes` opens with `* text=auto eol=lf`,
  overriding Windows' `core.autocrlf=true`. **New binary file types** need
  `*.newext binary` added (BAM, BAI, gz, PNG, BLAST DB shards already
  tagged). If `git status` shows a large batch of unchanged "modified"
  files: `git ls-files --eol | awk '$1 ~ /crlf/'` to confirm, then
  `git add --renormalize <path>`.
- **`/runs` has two absolute paths**: the `/workspace/runs → /runs` symlink
  makes every output file reachable as both `/workspace/runs/x` and `/runs/x`.
  Tools that canonicalize paths or do prefix math trip on this — a symlink
  isn't `isDirectory()` (directory walks skip `/workspace/runs`), and a
  realpath'd `/runs/...` won't match a `/workspace/...` prefix. Anything
  reading `/runs` must be symlink-aware: resolve realpaths consistently, or
  address `/runs` via an explicit data dir (this is why the viewer needs
  `IGV_DATA_DIR=/runs`). Bit the viewer once (commit 8210ccf).
- **Viewer dev cycle (strict)**:
  1. Edit — apply to ALL 3 pages (index/umi/genes) when relevant
  2. Restart: `L3Rseq viewer --stop && L3Rseq viewer --dir <dir>`
  3. Screenshot-verify with Puppeteer (`LD_LIBRARY_PATH="/opt/miniforge/envs/analysis/lib"`)
  4. Test the user scenario end-to-end (gene click → alignment → back)
  5. Read screenshots before declaring success
  Never rely solely on API/JS state — screenshots catch caching, layout, navigation bugs.
- **IGV.js Shadow DOM (v3+)**: external CSS can't style IGV internals.
  Access `browser.root.getRootNode()` from JS. Puppeteer headless can read
  Shadow DOM state (`window.browser.trackViews.length`) but does NOT
  render IGV canvases visually — track areas are blank in headless
  screenshots. Use DOM/JS assertions for automated checks; ask the user
  to verify visual rendering when canvas matters.
- **Viewer primary usage flow** (test every change against this):
  Gene Counts → click gene → "Alignment Viewer" → toggle barcode groups
  → back → another gene → return. Verify: locus preserved across track
  toggles, controls bar visible with all tracks deselected, dataset/state
  preserves across pages.
- **Viewer shared code**: common CSS in `css/shared.css`, common JS in
  `js/shared.js` (sample selector, toggles, chart cleanup, nav sync,
  `initDatasetPage()`). Page JS in `js/{alignment,umi,genes}.js`. Server
  domain logic in `lib/` (`bam.js`, `discovery.js`, `pipeline-stats.js`,
  `fasta.js`, `helpers.js`); `server.js` is a thin HTTP adapter.
  Multi-page features go in shared files. The alignment page does NOT use
  the shared sample selector or `initDatasetPage()`.
- **Viewer dev overlay**: grey "DEV" button (bottom-right). Hover →
  component name + selector. Right-click copies label
  (`document.execCommand("copy")` because Simple Browser blocks the
  clipboard API). Never modifies styles, never intercepts left clicks.
- **Viewer state**: dataset via `?name=` query param; genes-page view
  state in URL hash (`#v=table&sel=GENE&g=FILTER`). Nav links set by
  `syncNavLinksFromUrl()` (immediate) and `syncNavLinks()` (after
  dataset load) — immediate sync matters for the slow alignment page.
  URL hash primary; sessionStorage backup. Gene clicks update the header
  link instead of navigating away (`target="_blank"` doesn't work in
  Simple Browser).
- **Viewer — known fixes baked in**: `Cache-Control: no-cache` on HTML;
  `loadDefaultGenomes: false` in IGV.js; BAI content inspection for
  empty-BAM filtering; skip `sanitizeFasta` for >10MB files;
  `{ samtools ... || true; }` pipes to prevent pipefail crashes on missing
  chromosomes; hidden tracks start unchecked in `buildTrackToggles`;
  multi-chromosome reference matching via FAI.
- **Test flags**: don't add `--no-viewer` by default — the test suite
  handles viewer restart. Use `--quick` for fast iteration.
- **Step 09 is Python only** (`src/l3rseq/tail_correct.py`). The bash
  version (`scripts/legacy/`) and its benchmarks were removed after v1.2.1;
  code comments written as `legacy/09_tail_correct.sh@v1.2.1:LINE` point to it
  at that tag.
- **Known issues**: `docs/testing.md` § "Known issues" tracks bugs
  (coverage ignoring min-mapq, stale file globs after rename) and test
  gaps. Consult before working on steps 07-11 or the test suite.
- **4sU runs: `repair_indel_pairs: true`** (step 09, off by default; with
  `count_pattern: "TC"`). Where an editing site neighbours a U, an edited
  molecule with that U converted is mapped with an insertion + a deletion
  instead of mismatches: the sites read as unedited, the more so the stronger
  the label (looked like "labelling slows editing" in ccmB). The option
  re-reads such pairs without gaps when editing sites and conversions explain
  every mismatch; `<sample>_indel_repair.tsv` lists the reads. Keep 4sU and
  other libraries in separate runs (the option is per run). Outputs of 4sU
  runs made without it: re-run steps 09-10. See `docs/troubleshooting.md`.
- **Chimeras with another RNA: `keep_chimeric: true`** (step 09, since
  v1.2.8, off by default; `--keep-chimeric`). A read whose 3' clip is found in the cDNA
  database is normally set aside and is in no later table. With the option
  it stays in the corrected BAM and the CSV, corrected like any other read,
  marked `TL:i:2` (`translocation` column; 1 = organelle hit as before).
  Use it when the analysis decides about chimeras itself (the 4sU analysis
  used to need a second run of steps 09-10 without BLAST for these rows).
  Step 11 then counts the kept reads too. Needs `blast_db2`.
- **Outputs made with v1.2.6 or earlier hold about a fifth fewer molecules**
  (step 04, `longread-umi`): a UMI that itself contained something like the
  5-base flank was cut short by cutadapt's linked adapter and all reads of the
  molecule were dropped. The loss depends on the UMI sequence only (yield, not
  bias). Since v1.2.7 the UMI is read by position (15 bases after the long
  flank, short flank checked behind them), vsearch clusters with `-qmask none`
  and `total_reads` in `umi_cluster_stats.tsv` is the true input count. Do not
  compare molecule counts across the fix; to recover the molecules of an old
  run, run again from step 04. See `docs/troubleshooting.md`.
- **Outputs made with v1.2.8 or earlier hold reads in UMI bins whose UMI
  they do not carry** (step 04, `longread-umi`): the bins' UMIs were mapped
  with BWA onto all extracted UMIs written one after the other, and a hit
  could begin in one read's UMI and end in the next read's (PacBio HiFi run:
  0.45% of the reads, 3.4% of the bins hold one; mostly outvoted in the
  consensus, but a small bin made of such reads is a molecule that does not
  exist). Since v1.2.9 a read joins the bin whose UMI its 15 bases equal, else
  the only bin one substitution away (same strand, no gap, also in vsearch:
  `-strand plus`); ties go to `read_binning/umi_ties.txt`; BWA is not used.
  To correct an old run, run again from step 04. Bin names (`umiN`) shift in
  a few samples: match bins of two runs by UMI sequence (`umi_ref.fa`). See
  `docs/troubleshooting.md`.
- **UMIs one substitution apart: `umi_join_ratio: 5`** (step 04,
  `longread-umi`; the default; `--umi-join-ratio`; 0 = off = the bins of
  v1.2.9). A UMI changed in some reads of a molecule (most often the base
  next to the long flank) was a bin of its own when read twice or more: the
  molecule counted twice (0.2-5.6% of the UMIs in four genes of a PacBio
  run, most in the deepest library). Now a UMI one substitution from a UMI
  with >= 5x its reads joins that bin (`read_binning/umi_joined.tsv`). The
  vsearch clustering does NOT do this (it joins a few UMIs with a run of
  one base or a repeat), and must not be made tolerant: UMIs one
  substitution apart with similar read numbers are mostly two molecules
  (chance pairs are 10x more frequent than an even base mix gives; UMIs are
  45-47% A). Outputs made
  with v1.2.9 or earlier: run again from step 04; bin names do not shift;
  do not compare molecule counts across the change. **Snakemake started
  with this version in the working folder of a run made with v1.2.9 or
  earlier plans steps 04-10 again for every sample** (the step-04 rule has
  a new parameter) and would replace the old output: for a run that must
  stay as it is, do not start Snakemake, or give `--rerun-triggers mtime`
  and look at `--dry-run` first; `umi_join_ratio: 0` in its config keeps a
  re-run identical. See `docs/troubleshooting.md`.
- **Copies and carry-over among UMI bins: `L3Rseq flag-bins`** (or
  `flag_bins: true`; tables in `12_flags/`, nothing is removed). In libraries
  where a few long molecules get hundreds of reads, such a molecule also
  appears in bins of 2-5 reads under other UMIs (copy, same sample) or under
  the same UMI in other samples (carry-over). A UMI bin is not always a
  molecule. Copy rule: same content, rare in the other samples of the barcode,
  AND the parent has >= 3x the reads of all the others together (without the
  second condition, samples of another genotype in the same barcode get
  thousands of false marks). Check `carryover_check.tsv` on new library types.
- **Copies that cannot be proven: `flag-bins --low-reads`** (or
  `flag_low_reads: true` with `flag_bins: true`; off by default; mark
  `low_reads`, nothing removed). A bin with < 1/8 of the reads typical for
  a molecule of its length in its sample (length = consensus length, so the
  same rule for every gene; typical = median of the unmarked bins nearest in
  length, at least 61; independent of the order of the bins). Five genes of
  a 4sU PacBio run: 61-86% of the testable marked bins are copies, 0.4-7% of
  the unmarked ones. Cannot act where bins have about 16 reads or fewer
  (*nad6*: 1% marked; *cob*: 69%). Read `low_reads_also_copy_or_carryover`
  in `bin_flags_summary.tsv` on a new kind of library. The rule is
  `typical_reads()` in `bin_flags.py`.
- **RPI-filter rerun**: `rm -rf` previous OUTDIR before rerunning
  `examples/run_pipeline_with_rpi_filter.sh` — leftover `03_demux_all/`
  breaks RPI filtering on the second pass.

## Pipeline modernization habits

The bash → Python modernization (Phases 0–4) is complete: step 09 + 11
run from `src/l3rseq/` under `l3rseq_py`, the Snakefile wraps all 11
steps, `config.yaml` is the single source of truth. (The phase-by-phase
history, `docs/PIPELINE_MODERNIZATION.md`, was removed after v1.2.1.)
After v1.2.3 the Python that was written as text inside two shell scripts
moved there too: step 10 (`export_csv.py`) and `L3Rseq discover-introns`
(`discover_introns.py`). Both use only the standard library and write the
same bytes as before; the shell scripts still walk the samples.

- **Pre-commit check trio for Python changes** (run before any commit
  under `src/l3rseq/` or `tests/python/`):
  ```bash
  /opt/miniforge/envs/l3rseq_py/bin/ruff check src/ tests/python/ scripts/
  /opt/miniforge/envs/l3rseq_py/bin/mypy src/l3rseq/
  /opt/miniforge/envs/l3rseq_py/bin/pytest tests/python/ -v
  ```
  CI runs the same trio. Mypy is `strict = true` — missing hints fail.
- **Algorithm modules stay pure**: `cigar.py`, `walk.py`, `variants.py`,
  `splice.py`, `tags.py`, `indel_pairs.py`, `bin_flags.py` MUST NOT `import pysam`, touch the filesystem,
  or spawn subprocesses. Only `tail_correct.py`, `count.py`, `blast.py`,
  `config.py` may. Keeps tests isolatable. `export_csv.py` and
  `discover_introns.py` read and write files only in `export_sample()` /
  `discover_sample()`; their other functions take lines and return text.
- **Config centralized in `config.yaml`**. `config.sh` holds only conda
  env names + nproc-derived defaults. Dispatcher precedence: CLI flag >
  YAML > `_fallback_defaults()` in `scripts/load_config.sh`. To add or
  change a parameter:
  1. Edit `config.yaml`
  2. Edit `_fallback_defaults` in `scripts/load_config.sh`
  3. If new key, extend `YAML_TO_BASH` in `src/l3rseq/config.py`
  4. Run `PYTHONPATH=src python3 scripts/check_config_sync.py`
  CI fails if any step is missed.
- **Dockerfile changes require a tagged release**. Firewall blocks
  PyPI/conda-forge/bioconda at runtime. Edit
  `.devcontainer/build/Dockerfile`, commit, then
  `git tag v1.X.Y && git push origin v1.X.Y` (~20 min CI), then rebuild
  devcontainer. No `pip install -e .` shortcut; `src/l3rseq/` is on
  `pythonpath = ["src"]` (pyproject) and `PYTHONPATH=src` for module entry.
- **Port shell tests verbatim** when rewriting bash → Python: every case
  of the shell test ports to pytest with the same inputs and outputs (as
  `tests/python/test_cigar.py` and `test_splice.py` did for step 09).
- **Differential test before flipping the dispatcher to Python**: prove
  byte-identical SAM/BAM output on full quick-test fixtures
  (`samtools view | sort | diff`). Document any deviation in the commit.
  Pattern: `tests/benchmarks/diff_step11.sh`, `tests/run_tests_snake.sh`.
  For step 10 and `discover-introns`, `tests/benchmarks/diff_step10.sh` and
  `diff_discover_introns.sh` run the v1.2.3 code (taken from git) and the
  module on any run folder; the outputs of v1.2.3 for small fixtures are
  kept in `tests/data/step10/` and `tests/data/discover_introns/` and
  pytest compares against them.
- **Benchmark with `date +%s.%N`**, not bash `SECONDS` (integer rounding
  hides sub-10s signal); run several iterations and report min/median/mean.

## Running the pipeline with Snakemake

The Snakefile is the modern entry point; bash dispatcher
(`L3Rseq run --start-at N --stop-at M`) still works but lacks DAG
parallelism, resume-from-failure, and `skip_correct`.

- **Per-experiment configfile, not the repo's `config.yaml`**. The shipped
  one is wired to test fixtures. For real runs, copy to
  `<run_dir>/config.yaml`, edit `input_dir` / `output_dir` / `ref` /
  `rpi_fasta`, pass via `--configfile`. Override paths with
  `--config key=val`. Co-locate a `RUN_NOTES.md` capturing experimental
  decisions — that's the durable scientific record.
- **`--configfile` is laid over the repo's `config.yaml` when Snakemake runs
  from the repo root** (checked with Snakemake 9.19, 2026-11-27: a dry run
  with a file lacking `min_frac` works there). A key missing from your file
  then silently takes the shipped test-fixture value (`ref`, `rpi_fasta`,
  `target_fwd`, `min_frac: 0.95`, ...). From any other folder (`-s
  /path/Snakefile`) only your file is used and a missing key is a
  `KeyError`. Either way: start from a verbatim copy and keep every key,
  including the `threads:` block.
- **`--config` idiom**: single flag, space-separated `key=val` pairs:
  ```
  --config output_dir=/runs/foo skip_correct=true regions=/runs/foo/regions.tsv
  ```
  Repeating `--config` overwrites previous overrides — only the last wins
  (`tests/run_tests_snake.sh:222`). Build the override string once and
  reuse for both dry-run and real run.
- **Which RPI files are samples**: those with 10 reads or more
  (`rpis_for` in the Snakefile reads the first 40 lines of each file in
  `03_demux/`; step 04 has the same rule, `STEP04_MIN_READS`). Until v1.2.9
  every line of every file was counted each time the job graph was built:
  10 s per dry run for 14 GB of demultiplexed reads, minutes for 119 GB.
- **Skip step 01 (pre-concatenated FASTQs)**: pre-stage
  `<output_dir>/01_concat/{barcode}.fastq.gz`; mtime check skips
  `rule concat`. **Still need `input_dir` with one subdir per barcode**
  because `BARCODES = sorted(os.listdir(input_dir))` runs at Snakefile
  load time (`Snakefile:101-104`); empty placeholder dirs suffice.
- **Multi-gene pool / no 5' anchor**: `target_fwd: ""` in configfile.
  Step 06 falls into the trim-rev-only branch
  (`scripts/06_extract.sh:50-62`). Snakemake-native equivalent of the bash
  `--no-target-fwd` flag.
- **No RNA editing analysis**: `skip_correct: true` (merged 2026-04-29).
  DAG resolves to
  `concat → trim → demux → umi → consensus → extract → map → count`,
  skipping `variants`/`correct`/`export_csv`. Still requires `regions:
  <path>`. `count.py:260-264` falls back from `09_correct/` to `07_map/`.
- **`--until <rule>` doesn't work at the checkpoint**. Post-checkpoint
  wildcards (`{rpi}`) are only enumerable AFTER `rule demux` materializes
  `03_demux/{barcode}/`. Workarounds:
  1. Generate seed regions.tsv from GFF alone (no `--discover-from`),
     run end-to-end with `regions=<seed>`. `rule count` as terminal target
     pulls everything through the checkpoint. Optionally re-discover with
     `--discover-from <out>/07_map --min-reads 5` post-run.
  2. Two-phase explicit-targets: phase 1 with `regions=""` runs trim+demux;
     phase 2 demands BAM paths via globbing `03_demux/`.
  Option (1) is cleaner.
- **DAG-contract dry-run before the real run**. Snakemake silently no-ops
  bad invocations:
  ```bash
  snakemake --configfile ... --cores 1 --dry-run --config $OVERRIDES \
      2>&1 | tee dryrun.log
  # for skip_correct, verify these are NOT scheduled:
  for r in variants correct export_csv; do
      grep -qE "^${r} +[0-9]+$" dryrun.log && { echo FAIL; exit 1; }
  done
  ```
  See `tests/run_tests_snake.sh:231-253`.
- **Output-tree contract assertion**. After a `skip_correct` run:
  ```bash
  for d in 08_variants 09_correct 10_csv; do
      [ -d $OUT/$d ] && { echo "FAIL: $d exists"; exit 1; }
  done
  ```
- **`pigz` is in `longread_umi`**, not on default PATH. Use
  `/opt/miniforge/envs/longread_umi/bin/pigz` or `conda run -n longread_umi pigz`.
  ~6× faster than single-threaded `gzip` at `-p 8`.
- **`--housekeeping` is per-sample**: divides each gene's count in S by
  housekeeping count in same S. Only works when housekeeping is
  co-amplified in every library. Cross-NB / cross-RPI normalization is
  downstream (R/pandas) — get raw counts via `gene_counts_all.tsv`.
- **Auto-discover regions, two modes**:
  - `L3Rseq regions --gff <f> --output regions.tsv` — every gene from GFF.
    Use as seed for end-to-end snakemake.
  - `L3Rseq regions --gff <f> --discover-from <bam_dir> --output regions.tsv --min-reads N` —
    filter to genes with ≥N reads in step-7 BAMs. Use post-run for curated list.
- **Ultra-long reads (>4 MB records) and cutadapt**: on more than one core
  cutadapt stops with `OverflowError: FASTA/FASTQ record does not fit into
  buffer`. Since v1.2.3 steps 02, 03 and 04 run cutadapt again with
  `--buffer-size=64000000`, then on one core (`cutadapt_long_reads` in
  `scripts/lib.sh`; the same loop in `umi_binning_single.sh`), so
  pre-filtering is no longer needed. Outputs made with v1.2.2 or earlier
  needed the reads removed first (the 100 kb awk filter in older notes).
- **`set -e` is ignored inside a function called in `if`, `!`, `&&` or `||`**
  (also inside a subshell there). This hid failing samples until v1.2.2
  (`callback ... || true`). `iterate_samples` now runs each sample in a
  subshell as a plain command and refuses to run in such a context; a step
  ends with `report_failed_samples NN || return 1`. In tests, capture a
  status with `set +e; ( ... ); rc=$?; set -e`, never `( ... ) || rc=$?`.
- **`min_frac=0.95` (the doc default) is wrong for whole-genome L3Rseq —
  use `min_frac=0.01`**. Reads are ~700 bp 3'-end fragments; on a 5 kb
  gene `overlap/region.length` ~14% (`count.py:195`). Symptom: every cell
  in `gene_counts_all.tsv` is 0 even though step-7 BAMs are healthy.
  Verified: forcing `min_frac=0.01` took UBE2 from 0 → 12,459 reads.
  Pass `--config min_frac=0.01` or set in configfile from start. Bash
  dispatcher has the same trap (past LibCheck used `--min-frac 0.01`,
  see `Past_runs/runs/LibCheck_sample.sh`).
- **IGV viewer + `/runs` output**: the claude-code devcontainer now sets
  `IGV_DATA_DIR=/runs` by default (`containerEnv`), so
  `L3Rseq viewer --dir /runs/<run_name>` serves `/runs` datasets with no
  extra flags. `bam.js:trackUrl()` only emits servable URLs for paths under
  `WORKSPACE` or `IGV_DATA_DIR`, so if `IGV_DATA_DIR` is unset (e.g. the
  plain Codespaces root config) or output lives outside `/runs`, set it
  explicitly — else `/api/tracks` returns "No BAM files found":
  `IGV_DATA_DIR=<dir> L3Rseq viewer --dir <dir>`.

## Project overview

L3Rseq — long-read UMI sequencing pipeline for Oxford Nanopore data.
Analyzes RNA editing, splicing, 3' end cleavage, and poly(A) tails on
single molecules.

Two execution paths produce identical output (steps 09, 11 byte-identical):
- **Snakemake (recommended)** — `snakemake --cores N --configfile config.yaml`
  from `l3rseq_py`. DAG-parallel across `{barcode, RPI}`,
  resume-from-failure. Snakefile at repo root delegates to
  `scripts/0?_*.sh` and `src/l3rseq/*.py`.
- **Bash dispatcher** — `L3Rseq` script with subcommands (`run`, `concat`,
  `regions`, `count`, `viewer`, ...). One-off invocations with CLI flags;
  no DAG parallelism (only `--umi-parallel-jobs N` for step-04).

Key tools: longread-umi (adapted) for UMI consensus, UMIC-seq for UMI
clustering, custom SAM-tag IGV visualization, BLAST for sequence ID.

## Running tests

```bash
bash tests/run_tests.sh                    # Full suite (283 checks, ~95s)
bash tests/run_tests.sh --skip-preprocess  # Steps 04-10 only (~30s)
bash tests/run_tests.sh --quick            # Smoke test (~75s, 202 checks, CI)
bash tests/run_tests.sh --no-viewer        # Skip viewer auto-start
bash tests/test_shell_functions.sh         # CIGAR/splice/BLAST helpers
bash tests/test_docker_image.sh            # Host only — NOT inside container
```
Tests are deterministic. Output goes to `tests/output/`.

**Python tests** (from `l3rseq_py`):
```bash
pytest tests/python/ -v --cov=src/l3rseq --cov-report=term-missing
ruff check src/ tests/python/ scripts/
mypy src/l3rseq/
```
All three must pass before any commit under `src/l3rseq/` or `tests/python/`.

**Viewer tests**:
```bash
cd igv_viewer && npm test                 # Puppeteer DOM checks (count depends on datasets found)
cd igv_viewer && npm run test:stress      # Real data, auto-discovers
node igv_viewer/test_stress.js runs/LibCheck   # Explicit dataset
```
Stress tests exercise track cap (>8), barcode toggles, all view modes,
gene→alignment round-trip, cross-page state. Skip cleanly if no real data.
Slash command `/stress-test` runs the full cycle.

**Curl API stress test** (no browser): see `docs/development.md` or run
`/stress-test`. Covers shared.css inclusion, JSON validity per dataset,
400/404 error handling, byte-range BAM, no-cache headers.

## IGV viewer

```bash
L3Rseq viewer --dir <output_dir>     # Start on port 8080
L3Rseq viewer --stop                  # Stop
```
Auto-starts after `tests/run_tests.sh` (unless `--no-viewer`). Three
pages share dataset via `?name=` URL parameter:
- `/` — Alignment (IGV.js BAM tracks, steps 07/09)
- `/umi` — UMI bin-size analysis (Chart.js, step 04). Modes: Overlay,
  Grid, Table. Singletons hidden by default; samples colored by barcode family.
- `/genes` — Gene counts (qPCR-style, step 11). Modes: Table, Chart,
  Isoforms, Coverage. Housekeeping selector + gene/sample filters.

API endpoints all take `?name=<dataset>`: `/api/tracks`, `/api/umi-stats`,
`/api/gene-counts`, `/api/gene-coverage`.

## Gene-level counting (qPCR-style)

Standalone post-analysis subcommands. Run AFTER the main pipeline.

```bash
# Auto-discover regions from BAMs + GFF (recommended)
L3Rseq regions --gff annotation.gff3 --discover-from out/ --output regions.tsv --min-reads 5

# Or define manually (GFF, BED, coordinates; --append for incremental)
L3Rseq regions --gff annotation.gff3 --output regions.tsv

# Count molecules per gene
L3Rseq count --input out/ --outdir out/ --regions regions.tsv \
    [--housekeeping GENE] [--min-frac 0.01] [--min-mapq 20]
```
Outputs in `11_count/`: per-sample counts, merged, per-isoform breakdown,
pooled isoform discovery, normalized ratios, per-base coverage.

**Splice-aware**: prefers `09_correct/` BAMs (intron D→N) over `07_map/`,
falls back automatically. CIGAR overlap excludes `N` (intron skip) so
spliced reads don't count toward intron regions. Header lines in regions
TSV are auto-skipped.

**Strand**: gene counting is strand-agnostic (all primary alignments).
Step 09 CIGAR-walk correction assumes + strand (3' tail = right clip);
minus-strand genes need left-clip correction (not yet implemented). Use
per-gene references for 3' tail analysis.

## Key directories

- `L3Rseq` — main entry script (bash, not a directory)
- `scripts/` — pipeline steps 01-11 + regions.sh
- `longread_umi_L3Rseq/scripts/` — UMI binning + consensus
- `igv_viewer/` — Node.js viewer (IGV.js + Chart.js)
- `src/l3rseq/` — Python algorithmic core (steps 09, 10, 11, `discover-introns`)
- `tests/` — test suite, fixtures, expected output
- `resources/` — reference FASTAs, RPI barcodes, BLAST DBs
- `docs/` — [adaptation](../docs/adaptation.md), [testing](../docs/testing.md), [development](../docs/development.md), [requirements](../docs/requirements.md), [troubleshooting](../docs/troubleshooting.md)
- `runs/` — pipeline output (gitignored, symlinked to `/runs`)

## Coding conventions

- Shell: `set -euo pipefail`
- Pipeline progress: `[Step NN]` and `[script_name]` prefixes
- Logs auto-generated as `l3rseq_YYYYMMDD_HHMMSS.log` in output dir
- Tool stderr suppressed by default; use `--verbose` to show

## Output file naming (steps 05-10)

Steps 05-10 prefix each output with `${rpi_name}_` (e.g., `barcode01_RPI_1`)
for identification outside their directory. Step 10 uses `${bname}_${rpi_name}`
in a flat dir. The IGV viewer discovers BAMs by suffix, so prefixes don't
affect discovery.

Step 11 outputs:
- `11_count/{bname}_{rpi}_gene_counts.tsv` — per-sample counts
- `11_count/gene_counts_all.tsv` — merged (gene × sample × splice pattern)
- `11_count/isoform_discovery.tsv` — pooled per barcode
- `11_count/gene_counts_normalized.tsv` — housekeeping-normalized
- `11_count/coverage/{bname}_{rpi}_{gene}.depth.tsv` — per-base
