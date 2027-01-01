# L3Rseq pipeline — Snakemake orchestration
#
# Each rule calls the function of its step (scripts/0?_*.sh, src/l3rseq/*.py) for one
# barcode or sample: resume-from-failure and parallel jobs across {barcode, rpi}.
#
# Every finished result has a record in <output_dir>/.l3rseq/ (src/l3rseq/records.py),
# which is an output of its rule beside the files. Its name holds a key of the settings,
# lists, reference and code of the step and of all steps before it. With another setting the
# record of that name is not there, so the step is run again, also in a copied run folder.
# What Snakemake cannot see by names and times (files that were exchanged or edited, results
# of another run) is refused before it makes its plan, with a sentence on what to do.
#
# Use a fresh output folder for other raw reads or another version of the pipeline.
#
# Usage (from repo root):
#   conda activate l3rseq_py
#   snakemake --cores 4 --configfile config.yaml
#
# Dry-run the DAG without executing:
#   snakemake --cores 1 --configfile config.yaml --dry-run -p
#
# Resume an interrupted run: the same command again.

import json
import os
import re
import shlex
import sys
from pathlib import Path

from snakemake.exceptions import IncompleteCheckpointException

configfile: "config.yaml"

REPO_DIR    = Path(workflow.basedir).resolve()
SCRIPTS_DIR = REPO_DIR / "scripts"
SRC_DIR     = REPO_DIR / "src"
sys.path.insert(0, str(SRC_DIR))
from l3rseq import records
from l3rseq.config import normalize_options

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
# Keys that a config file written for an earlier version may not have.
for _key, _value in {
    "concat_prefix": "", "demux_drop_ambiguous": False,
    "umi_probe": "", "umi_join_ratio": 5, "umi_join_length_tol": 20, "umi_flank_errors": 3,
    "consensus_racon_args": "", "consensus_window": "auto", "consensus_run_vote": True,
    "map_second_pass": "-k11 -w5 -n2 -m20 -s40", "lofreq_args": "", "lofreq_strand_filter": False,
    "count_pattern": "", "introns": "", "repair_indel_pairs": False, "restore_clipped_ends": False,
    "keep_chimeric": False, "exclude_conversions": "", "blast_db": "", "blast_db2": "",
    "skip_correct": False, "flag_bins": False, "flag_low_reads": False, "low_reads_span": 25,
    "regions": "", "housekeeping": "",
}.items():
    config.setdefault(_key, _value)
config.update({_key: "" for _key, _value in config.items() if _value is None})
config.update(normalize_options(config))

INPUT_DIR    = config["input_dir"]
OUTPUT_DIR   = config["output_dir"]
REF          = config["ref"]
RPI_FASTA    = config["rpi_fasta"]
SKIP_CORRECT = config["skip_correct"]
FLAG_BINS    = config["flag_bins"] and not SKIP_CORRECT

# Prefix is part of the output barcode, never part of the input directory.
PREFIX = config["concat_prefix"]
if PREFIX and not re.fullmatch(r"[A-Za-z0-9_-]+", PREFIX):
    raise ValueError("Invalid concat_prefix")
LEAD = PREFIX + "_" if PREFIX else ""
BARCODE_RE = re.escape(LEAD) + r"barcode[0-9]+"
SAMPLE_RE = BARCODE_RE + r"_[A-Za-z0-9_.-]+"

wildcard_constraints:
    barcode=BARCODE_RE,
    rpi=SAMPLE_RE,

if config["umi_method"] not in ("longread-umi", "umic-seq"):
    raise ValueError("Unknown umi_method")
if config["umi_method"] == "umic-seq" and not config["umi_probe"]:
    raise ValueError("umic-seq requires umi_probe")
for _word in f"{config['map_preset']} {config['map_second_pass']}".split():
    if _word in ("--eqx", "--sam-hit-only"):
        raise ValueError(f"{_word} is incompatible with molecule counting or end correction")
if SKIP_CORRECT and not config["regions"]:
    raise ValueError("skip_correct requires a regions file")
if SKIP_CORRECT and any((Path(OUTPUT_DIR) / name).exists() for name in ("09_correct", "10_csv", "12_flags")):
    raise ValueError(f"{OUTPUT_DIR} has results of steps 9 to 12, which skip_correct would leave "
                     "there beside counts of the mapped reads. Use a fresh output folder.")

# Conda env name map — mirrors config.sh ENV_*. The environments are in the image
# (/opt/miniforge/envs/<name>), not created from an environment.yml at runtime.
ENVS = {
    "cutadapt":     "cutadaptenv",
    "umic-seq":     "UMIC-seq",
    "longread-umi": "longread_umi",
    "map":          "NanoporeMap",
    "lofreq":       "LoFreq",
    "python":       "l3rseq_py",
}
# Thousands of test runs take a faster one (tests/light_conda).
CONDA_SH = os.environ.get("L3RSEQ_CONDA_SH", "/opt/miniforge/etc/profile.d/conda.sh")

def _threads(rule_name, default):
    """Threads of a rule: `threads: <rule_name>:` of the configfile, else
    `default`. Configfiles written for v1.2.10 or earlier have no `trim` and
    `demux` there (some have no block at all for these two rules)."""
    return int((config.get("threads") or {}).get(rule_name, default))

# ---------------------------------------------------------------------------
# The records of this run
# ---------------------------------------------------------------------------
STEPS = ["01", "02", "03", "04", "05", "06", "07"]
STEPS += [] if SKIP_CORRECT else ["08", "09", "10"]
STEPS += ["11"] if config["regions"] else []
STEPS += ["12"] if FLAG_BINS else []

# Until this process and all of its jobs have ended. The jobs of a killed Snakemake go on,
# and would put their results into those of the next command.
records.refuse_space(OUTPUT_DIR, STEPS)
if not workflow.output_settings.dryrun:
    if (_lock := records.lock(OUTPUT_DIR)) is not None:
        shell._process_args["pass_fds"] = (_lock,)
    records.forget(Path(OUTPUT_DIR))

# Reads of steps 01 to 03 without a record were put there by the user (joined, trimmed or
# demultiplexed elsewhere). They are taken as they are, and the step is not run.
READS = {step: records.Stage(step, f"{OUTPUT_DIR}/{records.STEPS[step].folder}") for step in ("01", "02", "03")}
GIVEN = {step: records.reads_of_user(stage) for step, stage in READS.items()}

def raw_files(barcode):
    return records.visible(Path(INPUT_DIR) / barcode[len(LEAD):], "*fastq.gz")

def _barcodes():
    """The folders of input_dir with reads, or whose reads are (or were) in the run folder."""
    found, there = [], set().union(*GIVEN.values(), *(stage.known for stage in READS.values()))
    for folder in records.folders(Path(INPUT_DIR)):
        barcode = LEAD + folder.name
        if folder.name == "01_concat":
            continue  # the raw reads lie in the run folder itself
        if records.unassigned_folder(folder.name):
            print(f"WARNING: {folder} is not the folder of a barcode, left out", file=sys.stderr)
        elif not raw_files(barcode) and barcode not in there:
            print(f"WARNING: no *fastq.gz file in {folder}, skipped", file=sys.stderr)
        else:
            found.append(barcode)
    return found

BARCODES = _barcodes()

def _made(step):
    """Not for steps 01 to 03 when the user brought the reads of all barcodes at that step or later."""
    given = set().union(*(names for name, names in GIVEN.items() if name >= step))
    return not BARCODES or bool(set(BARCODES) - given)

def _plan(step):
    """What a step of this run is made with, as in its records."""
    given = {**config, "reference": REF, "variants": "", "flag_options": ""}
    return records.entry(step, {name: given[name] for name in records.STEPS[step].settings})

PLAN = {step: _plan(step) for step in STEPS if _made(step)}
RECORD = {step: records.record_path(
              OUTPUT_DIR, step, {"{b}": "{barcode}", "all": "all"}.get(records.STEPS[step].unit, "{barcode}/{rpi}"), PLAN)
          for step in STEPS}
records.check_plan(Path(OUTPUT_DIR), PLAN)
records.check_raw(Path(OUTPUT_DIR), INPUT_DIR, PREFIX)
records.refuse_stale(Path(OUTPUT_DIR), "01", BARCODES)

# Read once: a job of this run can make the reads again, but not other samples.
SAMPLES = {b: record["samples"] for b, record in READS["03"].records.items() if records.fits(PLAN, "03", record)}

def samples_of(barcode):
    """The samples <barcode>/<sample> with enough reads. Known when step 03 has run."""
    if barcode in GIVEN["03"]:
        found = records.samples_in(Path(OUTPUT_DIR) / "03_demux" / barcode)
    elif barcode in SAMPLES:
        found = SAMPLES[barcode]
    else:
        record = checkpoints.demux.get(barcode=barcode).output.record
        found = json.loads(Path(record).read_text())["samples"]
    for name in found:
        if not re.fullmatch(SAMPLE_RE, name.partition("/")[2]) or not name.startswith(f"{barcode}/{barcode}_"):
            raise ValueError(f"Unexpected sample name {name} in {OUTPUT_DIR}/03_demux")
    return found

def samples():
    found, waiting = [], None
    for barcode in BARCODES:
        try:
            found += samples_of(barcode)
        except IncompleteCheckpointException as exc:
            # Not raised at once: what is wrong with a barcode that has its reads is said
            # before the jobs of this one have changed the run folder.
            waiting = waiting or exc
    if waiting:
        raise waiting
    if not found:
        raise ValueError("No sample has enough reads for UMI binning")
    records.refuse_stale(Path(OUTPUT_DIR), "04", found)
    return found

def every(*names):
    """These files for every sample of the run."""
    pairs = [name.split("/") for name in samples()]
    return [name.format(barcode=b, rpi=r) for b, r in pairs for name in names]

# ---------------------------------------------------------------------------
# Rules: what they have in common
# ---------------------------------------------------------------------------
# input:  the files of the step before as ancient(), because their times say nothing, and its
#         record. Snakemake compares small files by content: a step that was run again starts
#         the next one, a file that was only touched does not. Between two rules there is
#         always a file that is not ancient(): behind a job that it runs, Snakemake does not
#         look for other reasons, and with ancient() files alone it leaves the next job out.
# output: the files that show the result is there, and its record.
def record_of(step):
    """The record of a step for a rule that reads it. Reads of the user have none."""
    return lambda wc: [] if wc.barcode in GIVEN[step] else RECORD[step]

def _not(names):
    """Barcodes that a rule does not make."""
    return "".join(rf"(?!{re.escape(name)}\b)" for name in sorted(names)) + BARCODE_RE

def _args(*keys):
    """Values of the configuration, each as one word for the shell, also an empty one."""
    values = [config[key] for key in keys]
    return " ".join(shlex.quote(str(int(v) if isinstance(v, bool) else v)) for v in values)

def _flags(**keys):
    """As --<flag> <value>, without the empty ones. A switch has no value."""
    words = []
    for flag, key in keys.items():
        if config[key] is True:
            words.append("--" + flag.replace("_", "-"))
        elif config[key] != "" and config[key] is not False:
            words += ["--" + flag.replace("_", "-"), shlex.quote(str(config[key]))]
    return " ".join(words)

def _in(env, command):
    """A shell command in an environment.

    (Braces are doubled so that Snakemake's {}-format pass leaves them. The summary table is
    written by `L3Rseq run` only: jobs at the same time would mix their lines.)
    """
    return (
        "set -euo pipefail; _summary_append() {{ :; }}; export -f _summary_append; "
        f"source {shlex.quote(CONDA_SH)}; conda activate {ENVS[env]}; {command}"
    )

def _job(step, env, unit, command):
    """The shell command of a step for one barcode, one sample or all of them."""
    return _in(env, f"export L3RSEQ_ONLY={unit} L3RSEQ_KEY={records.key(step, PLAN)}; {command}")

BARCODE, SAMPLE = "{wildcards.barcode}", "{wildcards.barcode}/{wildcards.rpi}"

# ---------------------------------------------------------------------------
# Top-level target
# ---------------------------------------------------------------------------
STAGED_REF = f"{OUTPUT_DIR}/reference/l3rseq-{PLAN['07']['reference']}.fa"
if Path(STAGED_REF).exists() and records.digest(STAGED_REF, fasta=True) != PLAN["07"]["reference"]:
    raise ValueError(f"{STAGED_REF} was changed. Delete the folder and start again.")
_MAPPED = f"{OUTPUT_DIR}/07_map/{{barcode}}/{{rpi}}/{{rpi}}_"
MAPPED = [_MAPPED + name for name in ("primary.sort.bam", "primary.sort.bam.bai", "mapped_only.sam", "mapping_counts.tsv")]
MAPPED += [_MAPPED + "second_pass.tsv"] if config["map_second_pass"] else []
TABLES = [f"{OUTPUT_DIR}/12_flags/{name}.tsv" for name in ("bin_flags", "bin_flags_summary", "carryover_check", "library_check")]

def all_targets(wildcards):
    """The results of the steps from 05 on. (Reads and bins may be deleted when these are there.)"""
    targets = every(rules.consensus.output.data, RECORD["05"], rules.extract.output.data, RECORD["06"],
                    *MAPPED, RECORD["07"])
    if not SKIP_CORRECT:
        targets += every(rules.variants.output.data, RECORD["08"], rules.export_csv.output.data, RECORD["10"])
        targets += [rules.correct.output.data, RECORD["09"]]
    if config["regions"]:
        targets += [rules.count.output.data, RECORD["11"]]
    if FLAG_BINS:
        targets += [*TABLES, RECORD["12"]]
    return targets

rule all:
    input:
        # Force demux to run for every barcode up front. This lets all demux
        # checkpoints be scheduled in parallel rather than sequentially
        # discovered (Snakemake's `checkpoints.X.get()` short-circuits the
        # first time it hits an unresolved checkpoint in a list comprehension).
        [RECORD["03"].format(barcode=b) for b in BARCODES if b not in GIVEN["03"] and b not in SAMPLES],
        # Then the actual terminal targets — these defer through the
        # checkpoints that just ran above.
        all_targets,

# ---------------------------------------------------------------------------
# Reference preparation
# ---------------------------------------------------------------------------
# One private copy and index shared by map, variants and correct. Its name holds the checksum of
# the reference, so the time and the path of the user's file say nothing: it is not named as input.
rule stage_reference:
    output: fa=STAGED_REF, fai=STAGED_REF + ".fai"
    shell:
        _in("map", r"""
        source {SCRIPTS_DIR}/07_map.sh
        cp -- {REF:q} {output.fa:q}
        chmod u+w {output.fa:q}
        sanitize_fasta {output.fa:q}
        """)

# ---------------------------------------------------------------------------
# Step 01 — concat per-barcode fastq.gz
# ---------------------------------------------------------------------------
rule concat:
    input:
        lambda wc: ancient(raw_files(wc.barcode)),
    output:
        data=f"{OUTPUT_DIR}/01_concat/{{barcode}}.fastq.gz",
        record=RECORD["01"],
    wildcard_constraints:
        # Not planned where the raw reads are gone and the joined file is there: Snakemake
        # removes the old output first, and there would be nothing to make the new one from.
        barcode=_not(GIVEN["01"] | {b for b in BARCODES if not raw_files(b)}),
    shell:
        _job("01", "python", BARCODE, "source {SCRIPTS_DIR}/01_concat.sh; "
             'run_step_01 {INPUT_DIR:q} "{OUTPUT_DIR}" "{PREFIX}"')

# ---------------------------------------------------------------------------
# Step 02 — 3-pass cutadapt adapter trimming
# ---------------------------------------------------------------------------
rule trim:
    input:
        data=ancient(rules.concat.output.data),
        record=record_of("01"),
    output:
        data=f"{OUTPUT_DIR}/02_trim/{{barcode}}/{{barcode}}_trim3.fastq.gz",
        record=RECORD["02"],
    params:
        args=_args("adapter_fwd", "adapter_rev", "adapter_trim3", "error_rate"),
    wildcard_constraints:
        barcode=_not(GIVEN["02"]),
    threads: _threads("trim", 8)
    shell:
        _job("02", "cutadapt", BARCODE, "source {SCRIPTS_DIR}/02_trim.sh; "
             'run_step_02 "{OUTPUT_DIR}/01_concat" "{OUTPUT_DIR}" {params.args}')

# ---------------------------------------------------------------------------
# Step 03 — RPI demultiplexing (CHECKPOINT — fans out {rpi} wildcard)
# ---------------------------------------------------------------------------
checkpoint demux:
    input:
        data=ancient(rules.trim.output.data),
        record=record_of("02"),
    output:
        data=directory(f"{OUTPUT_DIR}/03_demux/{{barcode}}"),
        record=RECORD["03"],
    params:
        args=_args("rpi_fasta", "demux_error_rate", "demux_min_overlap", "demux_drop_ambiguous"),
    wildcard_constraints:
        barcode=_not(GIVEN["03"]),
    threads: _threads("demux", 8)
    shell:
        _job("03", "cutadapt", BARCODE, "source {SCRIPTS_DIR}/03_demultiplex.sh; "
             'run_step_03 "{OUTPUT_DIR}/02_trim" "{OUTPUT_DIR}" {params.args}')

# ---------------------------------------------------------------------------
# Step 04 — UMI extraction and clustering
# ---------------------------------------------------------------------------
# A sample without UMI bins is an empty sample (no_umi_bins.txt), not an error of its job:
# rule correct (or count) stops the run if every sample is empty.
rule umi:
    input:
        data=ancient(rules.demux.output.data),
        record=record_of("03"),
    output:
        data=directory(f"{OUTPUT_DIR}/04_umi/{{barcode}}/{{rpi}}/UMIclusterfull"),
        record=RECORD["04"],
    params:
        args=_args("umi_probe", "umi_len", "umi_loc", "umi_min_probe_score", "umi_aln_thresh",
                   "umi_size_thresh", "umi_cluster_steps", "umi_sample_size", "umi_method",
                   "umi_flank5", "umi_flank3", "umi_join_ratio", "umi_join_length_tol",
                   "umi_flank_errors"),
    threads: config["threads"]["umi"]
    shell:
        _job("04", config["umi_method"], SAMPLE, "source {SCRIPTS_DIR}/04_umi.sh; "
             'run_step_04 "{OUTPUT_DIR}/03_demux" "{OUTPUT_DIR}" {params.args}')

# ---------------------------------------------------------------------------
# Step 05 — racon consensus calling
# ---------------------------------------------------------------------------
# When a tool fails for a bin the job fails with the reasons. Snakemake then removes the
# folder of the sample, with the full list (bins_failed.tsv): --keep-incomplete keeps it.
rule consensus:
    input:
        data=ancient(rules.umi.output.data),
        record=RECORD["04"],
    output:
        data=directory(f"{OUTPUT_DIR}/05_consensus/{{barcode}}/{{rpi}}"),
        record=RECORD["05"],
    params:
        polish=_args("consensus_rounds", "consensus_preset"),
        more=_args("consensus_racon_args", "consensus_window", "consensus_run_vote"),
    threads: config["threads"]["consensus"]
    shell:
        _job("05", "longread-umi", SAMPLE, "source {SCRIPTS_DIR}/05_consensus.sh; "
             'run_step_05 "{OUTPUT_DIR}/04_umi" "{OUTPUT_DIR}" {threads} {params.polish} 0 {params.more}')

# ---------------------------------------------------------------------------
# Step 06 — target sequence extraction
# ---------------------------------------------------------------------------
rule extract:
    input:
        data=ancient(rules.consensus.output.data),
        record=RECORD["05"],
    output:
        data=f"{OUTPUT_DIR}/06_extract/{{barcode}}/{{rpi}}/{{rpi}}_extracted_trimmed.fa",
        record=RECORD["06"],
    params:
        args=_args("target_fwd", "target_rev", "error_rate", "target_min_overlap"),
    shell:
        _job("06", "cutadapt", SAMPLE, "source {SCRIPTS_DIR}/06_extract.sh; "
             'run_step_06 "{OUTPUT_DIR}/05_consensus" "{OUTPUT_DIR}" {params.args}')

# ---------------------------------------------------------------------------
# Step 07 — minimap2 mapping
# ---------------------------------------------------------------------------
rule map:
    input:
        data=ancient(rules.extract.output.data),
        record=RECORD["06"],
        ref=rules.stage_reference.output,
    output:
        data=MAPPED,
        record=RECORD["07"],
    params:
        args=_args("map_preset", "map_second_pass"),
    threads: config["threads"]["map"]
    shell:
        _job("07", "map", SAMPLE, "source {SCRIPTS_DIR}/07_map.sh; "
             'run_step_07 "{OUTPUT_DIR}/06_extract" "{OUTPUT_DIR}" "{STAGED_REF}" {params.args}')

# ---------------------------------------------------------------------------
# Step 08 — LoFreq variant calling
# ---------------------------------------------------------------------------
rule variants:
    input:
        data=ancient(rules.map.output.data),
        record=RECORD["07"],
        ref=rules.stage_reference.output,
    output:
        data=f"{OUTPUT_DIR}/08_variants/{{barcode}}/{{rpi}}/observed_variants.txt",
        record=RECORD.get("08", []),
    params:
        args=_args("min_af", "pattern", "lofreq_args", "lofreq_strand_filter"),
    shell:
        _job("08", "lofreq", SAMPLE, "source {SCRIPTS_DIR}/08_variants.sh; "
             'run_step_08 "{OUTPUT_DIR}/07_map" "{OUTPUT_DIR}" "{STAGED_REF}" {params.args}')

# ---------------------------------------------------------------------------
# Step 09 — tail correction
# ---------------------------------------------------------------------------
rule correct:
    # Whole-run aggregation rule. Step 09's tail_correct.py is designed to process every
    # sample in one invocation: some editing sites are shared among the samples.
    input:
        data=lambda wc: ancient(every(*MAPPED, rules.variants.output.data)),
        record=lambda wc: every(RECORD["07"], RECORD["08"]),
        ref=rules.stage_reference.output,
    output:
        data=directory(f"{OUTPUT_DIR}/09_correct"),
        record=RECORD.get("09", []),
    params:
        args=_flags(pattern="pattern", clip_thresh="clip_thresh", count_pattern="count_pattern",
                    repair_indel_pairs="repair_indel_pairs", restore_clipped_ends="restore_clipped_ends",
                    exclude_conversions="exclude_conversions", keep_chimeric="keep_chimeric",
                    introns="introns", blast_db="blast_db", blast_db2="blast_db2"),
    threads: config["threads"]["correct"]
    shell:
        _job("09", "python", "all", r"""
        source {SCRIPTS_DIR}/lib.sh
        check_not_all_empty "{OUTPUT_DIR}"
        PYTHONPATH={SRC_DIR} python -m l3rseq.tail_correct \
            --input "{OUTPUT_DIR}/07_map" \
            --variants-dir "{OUTPUT_DIR}/08_variants" \
            --outdir "{OUTPUT_DIR}" \
            --ref "{STAGED_REF}" \
            --threads {threads} {params.args}
        """)

# ---------------------------------------------------------------------------
# Step 10 — CSV export
# ---------------------------------------------------------------------------
rule export_csv:
    input:
        data=ancient(rules.correct.output.data),
        record=RECORD.get("09", []),
    output:
        data=f"{OUTPUT_DIR}/10_csv/{{barcode}}_{{rpi}}.csv",
        record=RECORD.get("10", []),
    params:
        # for the header of a CSV without rows (see _process_sample_10)
        args=_args("count_pattern", "introns", "restore_clipped_ends"),
    shell:
        _job("10", "python", SAMPLE, "source {SCRIPTS_DIR}/10_export_csv.sh; "
             'run_step_10 "{OUTPUT_DIR}/09_correct" "{OUTPUT_DIR}" {params.args}')

# ---------------------------------------------------------------------------
# Step 11 — gene counting (aggregation; single rule, no per-sample wildcards)
# ---------------------------------------------------------------------------
# From the corrected BAMs of step 09, with skip_correct: true from those of step 07.
rule count:
    input:
        data=(lambda wc: ancient(every(*MAPPED))) if SKIP_CORRECT else ancient(rules.correct.output.data),
        record=(lambda wc: every(RECORD["07"])) if SKIP_CORRECT else RECORD["09"],
    output:
        data=f"{OUTPUT_DIR}/11_count/gene_counts_all.tsv",
        record=RECORD.get("11", []),
    params:
        source="07_map" if SKIP_CORRECT else "09_correct",
        args=_flags(regions="regions", housekeeping="housekeeping", min_frac="min_frac", min_mapq="min_mapq"),
    shell:
        _job("11", "python", "all", r"""
        source {SCRIPTS_DIR}/lib.sh
        check_not_all_empty "{OUTPUT_DIR}"
        PYTHONPATH={SRC_DIR} python -m l3rseq.count \
            --input "{OUTPUT_DIR}" \
            --outdir "{OUTPUT_DIR}" \
            --source {params.source} \
            --scripts-dir "{SCRIPTS_DIR}" {params.args}
        """)

# ---------------------------------------------------------------------------
# Step 12 — marks for UMI bins that are copies or carry-over (flag_bins: true)
# ---------------------------------------------------------------------------
rule flag_bins:
    # Run-wide: carry-over is searched among all samples of the run, and a
    # copy is judged against the other samples of its barcode. Reads the
    # step-09 SAM files and the UMI sequences of step 04; writes tables only.
    input:
        data=ancient(rules.correct.output.data),
        record=RECORD.get("09", []),
    output:
        data=TABLES,
        record=RECORD.get("12", []),
    params:
        args=_flags(low_reads="flag_low_reads", low_reads_span="low_reads_span"),
    shell:
        _job("12", "python", "all", "PYTHONPATH={SRC_DIR} python -m l3rseq.flag_bins "
             '--input "{OUTPUT_DIR}" {params.args}')
