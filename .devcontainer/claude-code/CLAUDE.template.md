# L3Rseq: instructions for Claude Code

L3Rseq is a long-read UMI sequencing pipeline. It measures RNA editing,
splicing, 3' ends and poly(A) tails on single molecules. Steps 01-10: concat,
trim, demux, umi, consensus, extract, map, variants, correct, export. Optional:
gene counts (11) and marks for doubtful UMI bins (12, `flag-bins`).

Snakemake is the recommended way to run it. The alternative is the bash script
`L3Rseq`, for quick one-off runs and single steps (`L3Rseq <subcommand> --help`).

Read these when the task touches their subject:

| File | Subject |
|---|---|
| `docs/run-folders.md` | what may be done in an output folder; what the refusals mean |
| `docs/troubleshooting.md` | symptoms and causes; optional corrections; firewall |
| `CHANGELOG.md` | what each version changed in the results |
| `config.yaml` | all parameters, with comments |
| `docs/code-overview.md` | every step, script and output file; data flow |
| `docs/development.md` | Snakemake, viewer, adding a parameter |
| `docs/testing.md` | tests and known gaps |
| `docs/auth.md` | logins of Claude, Codex and Antigravity |

## How to work

- Prefer clear, direct code in the style of the code around it. Add an option, a
  layer or a special case when the task needs it. Otherwise mention the idea
  instead of building it.
- When the code cannot tell whether a result is right, let it stop with a clear
  message.
- Keep refactoring apart from changes that alter results.
- Keep the checks that protect data and results, even if they make the code longer.
  If one seems unnecessary, say so.
- Run the checks that fit the change, stop when the evidence is sufficient, and
  report what was not tested.
- Judge what another agent writes by its evidence, and say so when you disagree.
  Work that the user has put on hold stays on hold until the user says otherwise.

## Protect data and runs

- **Other raw reads, other settings or another version of the pipeline: a fresh
  analysis from step 01 in a new output folder.** Start from the results of an
  earlier step (`--input <run> --start-at N`) only when the user wants that, and
  also into a new folder.
- A finished run is read-only unless the user says otherwise. Never start
  `L3Rseq run` or Snakemake on it with other settings or newer code: both replace
  the results of the steps concerned without asking. Do not delete a run to
  repeat it.
- When a command stops, find out why. If another job is at work in the folder, look
  at that job and do not start a second one. After an interruption or an error, fix
  the cause and give the same command again, with the same inputs, settings and
  code. When the results in the folder do not fit, use a fresh one.
- The records in `.l3rseq` are the only proof of which results belong together: do
  not edit or delete them. `L3RSEQ_UNCHECKED_INPUT=1` skips that proof, so set it
  only when the user asks for it.
- Keep real output out of `tests/output/`: the tests can empty that folder.
- `/runs`, the logins and the memory notes are Docker volumes; `docker volume rm`
  deletes them for good. Backup of `/runs`, on the host:
  `docker run --rm -v l3rseq-runs:/data -v "$PWD:/out" alpine tar czf /out/runs-backup.tar.gz -C /data .`
- Do not rename the repository folder or `.devcontainer/claude-code*`: the volumes
  with the logins and memory notes are named after these paths, so the container
  would start with empty ones.

## Running the pipeline

- Copy `config.yaml` into the run's own folder, edit the copy and keep every key.
  Snakemake takes it with `--configfile`, `L3Rseq` with `--config-file`. In the
  shipped file `input_dir`, `output_dir`, `ref`, `rpi_fasta` and the primers are
  those of the test data, and Snakemake uses them silently for a key that is
  missing in yours. Check these before the start.
- Follow the user's instructions and the settings agreed for the experiment.
  `config.yaml` and the docs explain the options. Record the values in the
  experiment's config and the reasons for scientific choices in its
  `RUN_NOTES.md`, not in this file or the defaults. Ask only about open choices
  that could change the interpretation. All groups get the same settings, except
  for a difference that is being tested.
- Snakemake: give `--config` once, with all `key=value` pairs behind it, because a
  second one replaces the first. Do a `--dry-run` with the same words and read
  which jobs are planned.
- Start from committed code (`git status` shows no edits). Write into
  `RUN_NOTES.md` the commit, the container image, the working folder and the exact
  command with its overrides. The version number is not enough: code between two
  releases shows the earlier one.
- Exit status 0 does not prove that a run is complete. Snakemake can end without
  having planned anything, and single commands (`L3Rseq export`, `count`,
  `flag-bins`) do not notice missing tables of other steps. Check that the expected
  files exist for every sample. Samples with fewer than 10 reads are left out.
- `min_frac` is the part of a region that a read must cover to be counted. Check
  that it suits the read lengths and the regions: if it is too high, all counts are
  0 without an error.
- `skip_correct: true` counts the mapped reads (needs `regions`) and leaves out
  steps 08-10 and 12, so there are no molecule CSVs and no flags. Pool of genes
  without a common 5' primer: `target_fwd: ""`.
- Step 09 corrects 3' ends of plus-strand alignments only: use a reference per
  gene, in the direction of the transcript. Step 11 counts both strands.

## Comparing and interpreting results

- Before comparing two runs, compare their code (commit), settings (config and
  overrides) and tools (container image). If one differs or is unknown, say so
  before giving a result.
- After a change of version, look up in `CHANGELOG.md` what changed for the result
  in question between the two versions, `[Unreleased]` included. If it is affected,
  offer to analyse all groups again with one version and the same settings. Runs of
  v1.2.10 or earlier differ from later code in UMI bins, molecule counts, tail
  lengths, mapped short molecules and editing sites.

These mistakes give no error message:

- UMI bins of two runs are matched by sequence (`umi_ref.fa`), never by the name
  `umiN`, which can shift.
- A UMI bin is not always one molecule. `flag-bins` marks PCR copies and
  carry-over between samples, and removes nothing. On a new kind of library read
  `carryover_check.tsv` and the column `low_reads_also_copy_or_carryover` of
  `bin_flags_summary.tsv` before using the marks. `low_reads` cannot work where
  bins have about 16 reads or fewer.
- In a UMI bin of two reads no error can be outvoted (`umi_size_thresh`).
- Tails listed in `runs_left_open.tsv` (step 05) keep racon's length, which is
  often too long. Do not use them as measured lengths.
- Reads that step 09 sets aside as chimeras are in no later table unless
  `keep_chimeric: true`.
- A filter can remove one kind of molecule more than others; mapping quality, for
  example, removes many short ones. Compare with and without it.
- `--housekeeping` is valid only if that gene was amplified in every library. It
  divides within a sample; normalise across samples later, from
  `gene_counts_all.tsv`.
- Every CSV has a header line: count molecules with a CSV reader, not `wc -l`.

## Git and releases

- Work on the branch that is checked out. Run `git fetch` before pipeline work and
  say if the branch is behind. Do not pull or switch branch unasked: jobs run
  from this checkout.
- When a fix is confirmed, offer to commit and push it. Unpushed work exists only
  on this computer. Ask before every push, merge or tag: a push to `main` goes
  online without test or review, and every version tag publishes an image.
- The repository is public, this text included: no personal details and no study
  data. Personal details belong in the memory notes.
- `.gitignore` ignores everything and lists exceptions with `!`: git does not see
  a new file until its path is allowed there. A new binary file type also needs a
  line in `.gitattributes`.
- Many files modified that nobody changed can be a matter of line endings. Look at
  `git diff` for real edits first, then check with
  `git ls-files --eol | awk '$1 ~ /crlf/'`. `git add --renormalize <path>` repairs
  them, and also stages the content of the file.
- Release: `bash scripts/bump-version.sh X.Y.Z`, review and commit what it changed,
  then tag that commit `vX.Y.Z`. A tag with a hyphen (`vX.Y.Z-rc1`) is also
  published but never becomes `:latest`: use one after a change of the Dockerfile,
  which cannot be built in this container. When the image is published, review
  `L3RSEQ_IMAGE_TAG` of the Bayes container (`.devcontainer/claude-code-bayes/README.md`).
- This file is a copy of the template in `.devcontainer/claude-code/`, made when
  the container is created, so that only Claude inside the container reads it. A
  change made only in the copy is lost at the next rebuild. Put no CLAUDE.md at
  the top of the repository: Claude on the host would read it too. Keep this file
  short, but keep its warnings about data loss, repository changes and misleading
  results. What a version changed belongs in `CHANGELOG.md`.

## Changing and testing the code

- Shared default: `config.yaml`, `_fallback_defaults` in `scripts/load_config.sh`
  and `YAML_TO_BASH` in `src/l3rseq/config.py`; then run
  `PYTHONPATH=src python3 scripts/check_config_sync.py`. Setting of a single run:
  `config.yaml` and `RUN_SCOPED_KEYS` in `config.py`.
- A setting or file that decides the output of a step also goes into the entry of
  that step in `STEPS` (`src/l3rseq/records.py`). Without it, old results pass as
  up to date.
- `cigar.py`, `walk.py`, `variants.py`, `splice.py`, `tags.py`, `indel_pairs.py`
  and `bin_flags.py` only calculate, without `pysam`, subprocesses or files (except
  the list of introns in `splice.py`), so that they can be tested on their own.
- When a change must not alter results, run old and new code on the same data and
  compare the files. Name every difference in the commit message.
- Bash ignores `set -e` in a function called in `if`, `!`, `&&` or `||`. Call
  `iterate_samples` as a plain command and end the step with
  `report_failed_samples NN || return 1`; without that line a step reports success
  after losing samples.

```bash
export PATH="/opt/miniforge/condabin:$PATH"      # without it the tests stop part-way, status 127
bash tests/run_tests.sh --quick --no-viewer      # small suite
bash tests/run_tests.sh --no-viewer              # full suite
bash tests/run_tests.sh --test 1h --no-viewer    # one block; list in docs/testing.md
```

- One test run at a time in a checkout: they share `tests/output/`. The suites take
  several minutes, longer than the time limit of the Bash tool: run them in the
  background. A wrong `--test` name passes with 0 checks, so read the number.
- Python files changed: `ruff check src/ tests/python/ scripts/`, `mypy src/l3rseq/`
  and `pytest tests/python/`, all from `/opt/miniforge/envs/l3rseq_py/bin/`, must
  pass before the commit. Launchers, step scripts or `records.py` changed: also the
  tests of run folders (`docs/testing.md`).
- Both suites and block 6 stop every running viewer, also with `--no-viewer`. Note
  its port and folder first and start it again afterwards.

## Container

- A firewall lets through GitHub, npm, Anthropic and the hosts in
  `.devcontainer/claude-code/egress-allow.txt`. `apt-get`, `pip install`,
  `conda install` and most `curl` calls fail; SSH goes to GitHub only. WebSearch
  works for any subject, WebFetch only for allowed hosts.
- A missing package needs a change of `.devcontainer/build/Dockerfile`, a release
  and a rebuild of the container. Say so before starting the work.
- `/workspace` (a folder of the host) and `/runs` (a volume) survive a rebuild.
  `/workspace/runs` is a link to `/runs`: use the path that starts with `/runs`.
- Conda envs are read-only. The launchers activate them. In your own commands use
  `/opt/miniforge/envs/<env>/bin/<tool>`: `l3rseq_py` has snakemake, pysam, pandas,
  scipy, pytest, ruff and mypy; `longread_umi` samtools, minimap2, racon, cutadapt,
  vsearch and pigz; `analysis` matplotlib. `docs/requirements.md` lists the others.

## Viewer (`igv_viewer/`)

- `L3Rseq viewer --dir /runs/<run>` starts it on port 8080, `--stop` stops it. It
  also starts with the container.
- Restart it after a change. `css/shared.css` and `js/shared.js` serve all three
  pages (`/`, `/umi`, `/genes`): check all of them when a shared file changed. After
  a change of the navigation try the main route: gene counts, click a gene,
  alignment viewer, switch barcode groups, back, another gene. Position and dataset
  should be kept.
- Check layout in a Puppeteer screenshot (`igv_viewer/node_modules`, `--no-sandbox`,
  `LD_LIBRARY_PATH=/opt/miniforge/envs/analysis/lib`). Tracks stay blank there:
  check them through `window.browser.trackViews`, or ask the user to look.
