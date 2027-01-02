#!/usr/bin/env python3
"""Does every setting of the config file reach its step, with both launchers?

    /opt/miniforge/envs/l3rseq_py/bin/python tests/test_settings.py <new folder>

The test data goes through steps 01-12 with other settings than the shipped ones. Every step writes
the settings that it was given into its records (.l3rseq); they must be those of the config file.
What a step makes of a setting is a matter for the other tests.
"""
import json
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import yaml

TREE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TREE / "src"))
from l3rseq.records import _setting as in_a_record  # noqa: E402  (for a file: its checksum)

STEPS = {f"{n:02}" for n in range(1, 13)}
OTHER = {
    "adapter_fwd": "CAAGCAGAAGACGGCATACGAGATNNNNNNGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA;min_overlap=62",
    "adapter_rev": "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACNNNNNNATCTCGTATGCCGTCTTCTGCTTG;min_overlap=62",
    "error_rate": 0.15,
    "demux_error_rate": 0, "demux_min_overlap": 18, "demux_drop_ambiguous": True,
    # Without the switch this 3' flank, the default until v1.2.10, is read as ...GGA
    "umi_len": 14, "umi_flank5": "TGAC",
    "umi_flank3": "TGGAATTCTCGGGTGCCAAGGC", "umi_flank3_literal": True,
    "umi_flank_errors": 2, "umi_size_thresh": 2, "umi_join_ratio": 7, "umi_join_length_tol": 15,
    "consensus_rounds": 3, "consensus_preset": "lr:hq -f 40", "consensus_racon_args": "-m 5",
    "consensus_window": 900, "consensus_run_vote": False,
    "target_fwd": "TACGCGCAAATTCTCATTGG", "target_min_overlap": 50,
    "map_preset": "map-ont", "map_second_pass": "-k11 -w5 -n2 -m20 -s45",
    "pattern": "CT,AG", "min_af": 0.02, "lofreq_args": "--no-baq", "lofreq_strand_filter": True,
    "count_pattern": "TC", "introns": "100-300", "clip_thresh": 45, "repair_indel_pairs": True,
    "restore_clipped_ends": True, "keep_chimeric": True, "exclude_conversions": "excluded.tsv",
    "blast_db": "resources/blast/mock_chrm/mock_chrm_db",
    "blast_db2": "resources/blast/mock_cdna/mock_cdna_db",
    "flag_bins": True, "flag_low_reads": True, "low_reads_span": 20,
    "regions": "tests/data/test_regions.tsv", "housekeeping": "test_gene",
    "min_frac": 0.5, "min_mapq": 5,
}
SWITCHES = {"umi_flank3_literal", "flag_bins"}     # not in a record: seen in umi_flank3 and step 12
# These keep the shipped value here. test_run_folders.py changes them
AS_SHIPPED = set("input_dir output_dir ref rpi_fasta concat_prefix threads adapter_trim3 target_rev"
                 " skip_correct".split())
# Not tested: the other UMI method and its settings
UMIC_SEQ = set("umi_method umi_probe umi_loc umi_min_probe_score umi_aln_thresh umi_cluster_steps"
               " umi_sample_size".split())


def differences(run, cfg):
    """What the records have and the config file does not, or the other way round."""
    wrong, seen = set(), set()
    for record in (run / ".l3rseq").rglob("*.json"):
        for step, entry in json.loads(record.read_text())["chain"].items():
            for name, value in entry.items() if isinstance(entry, dict) else ():
                if name in cfg and name not in UMIC_SEQ:
                    seen.add(name)
                    if value != in_a_record(name, cfg[name]):
                        wrong.add(f"step {step} was given {name} = {value!r}, "
                                  f"the config file has {cfg[name]!r}")
    steps = {path.name[:2] for path in (run / ".l3rseq").iterdir()}
    if steps != STEPS:
        wrong.add(f"records of the steps {' '.join(sorted(steps))}")
    if unseen := set(OTHER) - seen - SWITCHES:
        wrong.add(f"in no record: {', '.join(sorted(unseen))}")
    return sorted(wrong)


def one_run(launcher, command, folder, cfg):
    run = folder / launcher
    with open(folder / f"{launcher}.log", "w") as log:
        status = subprocess.run([*command, *(
            ["--config", f"output_dir={run}", "--directory", folder / "snakemake", "--cores", "4"]
            if launcher == "Snakemake" else ["--outdir", run, "--threads", "4"])],
            cwd=TREE, stdout=log, stderr=subprocess.STDOUT,
            env=os.environ | {"XDG_CACHE_HOME": str(folder / "cache")}).returncode
    if status:
        last = Path(log.name).read_text().split("\n")[-8:]
        return [f"  [FAIL] Settings, {launcher}: exit status {status}, see {log.name}", *last]
    if wrong := differences(run, cfg):
        return [f"  [FAIL] Settings, {launcher}: {len(wrong)} things are wrong", *(
            f"         {text}" for text in wrong)]
    shutil.rmtree(run)          # with these settings the results mean nothing
    return [f"  [PASS] Settings, {launcher}: {len(OTHER)} changed settings reach their step"]


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    folder = Path(sys.argv[1]).resolve()
    (folder / "snakemake").mkdir(parents=True)
    shipped = yaml.safe_load((TREE / "config.yaml").read_text())
    if new := set(shipped) ^ set(OTHER) ^ AS_SHIPPED ^ UMIC_SEQ:
        sys.exit(f"Add to OTHER in {__file__}: {', '.join(sorted(new))}")
    (folder / OTHER["exclude_conversions"]).write_text("test_gene\t584TC\n")
    cfg = shipped | OTHER
    for name in "input_dir", "ref", "rpi_fasta", "regions", "blast_db", "blast_db2":
        cfg[name] = str(TREE / cfg[name])
    cfg["exclude_conversions"] = str(folder / cfg["exclude_conversions"])
    (folder / "cfg.yaml").write_text(yaml.safe_dump(cfg))
    commands = {
        "Snakemake": [Path(sys.executable).with_name("snakemake"), "-s", TREE / "Snakefile",
                      "--configfile", folder / "cfg.yaml"],
        "L3Rseq": [TREE / "L3Rseq", "--config-file", folder / "cfg.yaml", "run",
                   "--input", cfg["input_dir"]],
    }
    with ThreadPoolExecutor() as pool:
        reports = list(pool.map(lambda item: one_run(*item, folder, cfg), commands.items()))
    for lines in reports:
        print(*lines, sep="\n")
    return any("[FAIL]" in lines[0] for lines in reports)


if __name__ == "__main__":
    sys.exit(main())
