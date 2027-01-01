#!/usr/bin/env python3
"""Send a library of known molecules through the whole pipeline and look at every one of them.

    /opt/miniforge/envs/l3rseq_py/bin/python tests/known_molecules/run.py <new folder> [run ...]

library.py makes the molecules and their reads, check.py compares them with the results. Each run
gets a folder with the library (in/, ref.fa, cfg.yaml, truth.json), the results (run/), run.log
and, if something is wrong, wrong.txt. docs/testing.md lists the kinds of molecules.
"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import check
import library

TREE = Path(__file__).resolve().parents[2]
SNAKEMAKE = Path(sys.executable).with_name("snakemake")
BLAST = TREE / "resources/blast"

RUNS = {
    "labelling": ("Snakemake", "Settings for a labelling experiment, with all that is optional", {
        "pattern": "CT", "count_pattern": "TC", "umi_size_thresh": 2, "demux_drop_ambiguous": True,
        "lofreq_args": "--no-baq", "repair_indel_pairs": True, "restore_clipped_ends": True,
        "flag_bins": True, "flag_low_reads": True, "keep_chimeric": True,
        "blast_db": str(BLAST / "mock_chrm/mock_chrm_db"),
        "blast_db2": str(BLAST / "mock_cdna/mock_cdna_db"),
    }),
    "as_shipped": ("L3Rseq", "The shipped settings, with a second kind of editing", {
        "pattern": "CT,AG", "count_pattern": "TC",
    }),
    "no_5_primer": ("L3Rseq", "A pool of genes without a common 5' primer", {
        "pattern": "CT,AG", "count_pattern": "TC", "target_fwd": "",
    }),
    "intron": ("L3Rseq", "nad5 with its first intron", {
        "pattern": "CT", "count_pattern": "TC", "map_preset": "splice:hq",
        "lofreq_args": "--no-baq", "introns": "260-1091",
    }),
}


def one_run(name, folder):
    """Returns the lines to print. The first begins with [PASS] or [FAIL]."""
    launcher, what, settings = RUNS[name]
    results = folder / "run"
    results.mkdir(parents=True)
    (results / "description.txt").write_text(f"Known molecules: {what}\n\ntests/known_molecules\n")
    library.make(folder, TREE, settings, intron=name == "intron")
    if launcher == "Snakemake":     # its own files go into the folder, not the checkout or home
        command = [SNAKEMAKE, "-s", TREE / "Snakefile", "--directory", folder,
                   "--configfile", folder / "cfg.yaml", "--cores", "4"]
    else:
        command = [TREE / "L3Rseq", "--config-file", folder / "cfg.yaml", "run",
                   "--input", folder / "in", "--outdir", results, "--threads", "4"]
    env = os.environ | {"XDG_CACHE_HOME": str(folder / "cache")}
    with open(folder / "run.log", "w") as log:
        status = subprocess.run(
            command, cwd=TREE, stdout=log, stderr=subprocess.STDOUT, env=env).returncode
    title = f"{name} ({launcher})"
    if status:
        last = (folder / "run.log").read_text().split("\n")[-8:]
        return [f"  [FAIL] {title} stopped with exit status {status}, see {folder}/run.log", *last]
    found = check.Check(folder)
    if not found.wrong:
        return [f"  [PASS] {title}: {found.in_short()}"]
    (folder / "wrong.txt").write_text("\n".join(found.wrong) + "\n")
    return [f"  [FAIL] {title}: {found.in_short()}; {len(found.wrong)} things are wrong, "
            f"see {folder}/wrong.txt", *(f"         {text[:300]}" for text in found.wrong[:5])]


def main():
    if len(sys.argv) < 2 or not set(sys.argv[2:]) <= set(RUNS):
        sys.exit(f"{__doc__}\nRuns: {' '.join(RUNS)}")
    folder = Path(sys.argv[1]).resolve()
    names = sys.argv[2:] or list(RUNS)
    with ThreadPoolExecutor(len(names)) as pool:
        reports = list(pool.map(lambda name: one_run(name, folder / name), names))
    for lines in reports:
        print(*lines, sep="\n")
    return any("[FAIL]" in lines[0] for lines in reports)


if __name__ == "__main__":
    sys.exit(main())
