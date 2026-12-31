#!/usr/bin/env python3
"""Run from l3rseq_py in a checkout with the named pipeline environments."""
import gzip
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import yaml

TREE = Path(os.environ.get("L3R_TEST_TREE", Path(__file__).resolve().parents[1]))
SNAKE = shutil.which("snakemake") or "/opt/miniforge/envs/l3rseq_py/bin/snakemake"


class Launchers(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.d = d = Path(temp.name)
        cfg = yaml.safe_load((TREE / "tests/config_synthetic.yaml").read_text())
        cfg.update(input_dir=str(d / "in"), output_dir=str(d / "out"), consensus_rounds=1,
                   threads=dict.fromkeys(["trim", "demux", "umi", "consensus", "map", "correct"], 1))
        for k in ["regions", "ref", "rpi_fasta"]:
            cfg[k] = shutil.copyfile(TREE / cfg[k], str(d / k))
        self.cfg = cfg
        self.out = d / "out"
        folder = d / "in/barcode01"
        folder.mkdir(parents=True)
        seq = "".join((d / "ref").read_text().upper().splitlines()[1:])
        for i, tag in enumerate(("CGTGAT", "ACATCG")):
            adapter = cfg["adapter_fwd"].split(";")[0].replace("NNNNNN", tag)
            read = cfg["target_fwd"] + seq[71:600] + "CTGACTATCGAGTTCTCTAT"
            read += adapter.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            tile = d / str(i) / "tile.fastq.gz"
            tile.parent.mkdir()
            with gzip.open(tile, "wt") as stream:
                for n in range(10):
                    stream.write(f"@r{i}x{n}\n{read}\n+\n{'I' * len(read)}\n")
            part = folder / f"part{i}.fastq.gz"
            if self._testMethodName == "test_aliases":
                part.symlink_to(tile)
            else:
                shutil.copyfile(tile, part)

    def launch(self, *args, fail=False):
        cfg = self.d / "cfg.yaml"
        cfg.write_text(yaml.safe_dump(self.cfg))
        if args:
            cmd = [TREE / "L3Rseq", "run", "--config-file", cfg, "--threads", "1", *args]
        else:
            cmd = [SNAKE, "-s", TREE / "Snakefile", "--directory", self.d, "--cores", "1",
                   "--configfile", cfg]
        run = subprocess.run(cmd, cwd=TREE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             text=True, env=dict(os.environ, THREADS="1", UMI_PARALLEL_JOBS="1"))
        self.assertEqual(run.returncode != 0, fail, run.stdout[-2000:])

    def rows(self):
        return sum(len(p.read_text().splitlines()) - 1 for p in self.out.glob("10_csv/*.csv"))

    def test_aliases(self):
        self.launch()
        self.assertEqual(self.rows(), 2)

    def test_nonnumeric(self):
        panel = self.d / "rpi_fasta"
        panel.write_text(panel.read_text().replace(">RPI_2\n", ">RPI_X\n"))
        self.launch()
        self.assertEqual(self.rows(), 2)

    def test_unclassified_in_a_name(self):
        """Only the two files of unassigned reads are left out and cleaned up."""
        panel = self.d / "rpi_fasta"
        panel.write_text(panel.read_text().replace(">RPI_2\n", ">my_unclassified\n"))
        self.launch("--stop-at", "10")
        self.assertEqual(self.rows(), 2)
        self.assertEqual([p.name for p in self.out.glob("03_demux/*/*_unclassified.fastq")],
                         ["barcode01_my_unclassified.fastq"])

    def test_cache(self):
        self.launch()
        self.assertEqual(self.rows(), 2)
        for pat in ("04*/*/*/read_binning/umi_bin_size_dist.tsv", "05*/*/*/consensus*.fa",
                    "09*/*/*/*corrected.sort.bam", "10*/*.csv"):
            with self.subTest(pat=pat):
                item = next(self.out.glob(pat))
                saved = self.d / "saved"
                item.rename(saved)
                try:
                    if item.suffix != ".bam":
                        item.write_bytes(b"")
                    self.launch(fail=True)
                finally:
                    saved.replace(item)
        self.launch()

    def test_changed_reference(self):
        self.launch()
        ref = self.d / "ref"
        stamp = ref.stat()
        ref.write_text(">test_gene\n" + "N" * 1520 + "\n")
        os.utime(ref, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
        self.launch()
        self.assertEqual(self.rows(), 0)

    def test_copied(self):
        self.launch()
        (self.d / ".snakemake").rename(self.d / "metadata")
        self.cfg["min_mapq"] = 61
        self.launch()
        data = (self.out / "11_count/gene_counts_all.tsv").read_text().splitlines()
        self.assertEqual([x.split("\t")[2] for x in data[1:]], ["0", "0"])

    def test_restart(self):
        self.launch("--keep-intermediates")
        wrong = self.d / "wrong"
        (wrong / "08_variants").mkdir(parents=True)
        with self.subTest("missing stage"):
            self.launch("--start-at", "7", "--input", wrong, fail=True)
        self.launch("--start-at", "4", "--stop-at", "4", "--input", self.out)
        self.launch("--start-at", "6", "--input", self.out)
        self.assertEqual(self.rows(), 2)

    def test_misspelled_method(self):
        self.cfg.update(umi_method="umic_seq", umi_sample_size=10,
                        umi_probe=str(TREE / "resources/probes/RPI_probe_bottom_20nt.fasta"))
        self.launch("--stop-at", "4", fail=True)


if __name__ == "__main__":
    unittest.main(verbosity=2)
