#!/usr/bin/env python3
"""Direct integration checks for steps 01–03. Needs Bash and cutadapt on PATH."""
import gzip
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

SCRIPTS = Path(os.environ.get("L3R_TEST_TREE", Path(__file__).resolve().parents[1])) / "scripts"
R1 = "ACGAGATCGTGATGTGACTG"
R9 = "ACGAGATCTGATCGTGACTG"
TIE = "ACGAGATCTGATGTGACTG"
TAIL = "GAGTTCCTTGGCACCCGAGAATTCCA"


def fastq(path, *reads):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as out:
        for name, rpi in reads:
            seq = "AGCT" * 16 + rpi + TAIL
            out.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")


def names(path):
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as fp:
        return [line.split()[0][1:] for line in fp.readlines()[::4]]


class Inputs(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.raw = self.root / "raw"
        self.out = self.root / "out"
        self.concat = self.out / "01_concat"
        self.trim = self.out / "02_trim"
        self.trim3 = self.trim / "barcode02/barcode02_trim3.fastq.gz"
        self.demux = self.out / "03_demux/barcode02"
        self.fasta = self.root / "panel.fasta"
        self.fasta.write_text(f">RPI_1\n{R1}\n>RPI_9\n{R9}\n")
        self.env = dict(os.environ, THREADS="1")

    def step(self, n, *args, success=True):
        if n > 1 and not shutil.which("cutadapt"):
            self.skipTest("requires cutadapt")
        script, = SCRIPTS.glob(f"{n:02d}_*.sh")
        cmd = ['bash', '-c', f'source "$0"; _summary_append() {{ :; }}; run_step_{n:02d} "$@"',
               str(script), *map(str, args)]
        p = subprocess.run(cmd, env=self.env, capture_output=True, text=True, timeout=20)
        if os.environ.get("L3R_TEST_TRACE"):
            print(self._testMethodName, cmd, "rc", p.returncode, p.stdout, p.stderr, flush=True)
        self.stdout = p.stdout
        self.assertEqual(p.returncode == 0, success, p.stdout + p.stderr)
        return p.returncode

    def trimming(self, success=True):
        return self.step(2, self.concat, self.out, "AAAAAAAAAA;min_overlap=10",
                         "TTTTTTTTTT;min_overlap=10", TAIL + "$", 0, success=success)

    def demultiplex(self, panel=None, drop=0, success=True):
        return self.step(3, self.trim, self.out, panel or self.fasta, 1, 20, drop, success=success)

    def stub(self, tool, body):
        path = self.root / tool
        path.write_text("#!/bin/bash\n" + body + "\n")
        path.chmod(0o755)
        self.env["PATH"] = str(self.root) + os.pathsep + os.environ["PATH"]

    def test_linked_barcode_refresh(self):
        fastq(self.raw / "barcode01/a.fastq.gz", ("a", R1))
        fastq(self.raw / "barcode02/b.fastq.gz", ("old", R9))
        self.step(1, self.raw, self.out)
        (self.raw / "barcode02").rename(self.root / "linked")
        (self.raw / "barcode02").symlink_to(self.root / "linked")
        self.step(1, self.raw, self.out)  # the same reads
        fastq(self.root / "linked/b.fastq.gz", ("new", R9))
        self.step(1, self.raw, self.out, success=False)
        self.assertEqual(names(self.concat / "barcode02.fastq.gz"), ["old"])
        self.step(1, self.raw, self.root / "new")
        self.assertEqual(names(self.root / "new/01_concat/barcode02.fastq.gz"), ["new"])

    def test_interrupted_concat(self):
        fastq(self.raw / "barcode02/a.fastq.gz", ("a", R1))
        fastq(self.raw / "barcode02/b.fastq.gz", ("b", R9))
        self.stub("cat", '/bin/cat "$1"; kill -TERM "$$"')
        self.step(1, self.raw, self.out, success=False)
        fq = self.concat / "barcode02.fastq.gz"
        partial = names(fq) if fq.exists() else None
        self.env["PATH"] = os.environ["PATH"]
        self.trimming(success=False)
        self.step(1, self.raw, self.out)
        self.assertEqual(names(fq), ["a", "b"])
        self.assertIsNone(partial)

    def test_concat_symlink_canary(self):
        fastq(self.raw / "barcode02/a.fastq.gz", ("a", R1))
        canary = self.root / "canary"
        canary.write_bytes(b"preserve")
        self.concat.mkdir(parents=True)
        (self.concat / "barcode02.fastq.gz").symlink_to(canary)
        self.step(1, self.raw, self.out, success=False)
        self.assertEqual(canary.read_bytes(), b"preserve")

    def test_truncated_retry_vs_clean(self):
        fastq(self.raw / "barcode02/1.fastq.gz", ("a", R1))
        b = self.raw / "barcode02/2.fastq.gz"
        fastq(b, ("b", R9))
        saved = b.read_bytes()
        b.write_bytes(saved[:-6])
        self.step(1, self.raw, self.out)
        self.trimming(success=False)
        b.write_bytes(saved)
        self.step(1, self.raw, self.out, success=False)  # these are other raw reads
        shutil.rmtree(self.out)
        self.step(1, self.raw, self.out)
        self.trimming()
        self.demultiplex()
        for n in (1, 2, 3):
            self.assertEqual(names(self.trim3.with_name(f"barcode02_trim{n}.fastq.gz")), ["a", "b"])
        self.assertEqual(names(self.demux / "barcode02_RPI_1.fastq"), ["a"])
        self.assertEqual(names(self.demux / "barcode02_RPI_9.fastq"), ["b"])

    def test_cutadapt_failure_and_empty_file(self):
        fastq(self.concat / "barcode02.fastq.gz")
        self.stub("cutadapt", "exit 29")
        self.assertEqual(self.trimming(success=False), 29)
        self.env["PATH"] = os.environ["PATH"]
        self.trimming()
        self.demultiplex()
        self.assertEqual(names(self.trim3), [])
        self.assertEqual(names(self.demux / "barcode02_RPI_1.fastq"), [])

    def test_mixed_empty_member(self):
        fastq(self.raw / "barcode01/a.fastq.gz", ("a", R1))
        (self.raw / "barcode01/b.fastq.gz").touch()
        self.step(1, self.raw, self.out, success=False)

    def test_bad_prefix(self):
        fastq(self.raw / "barcode01/a.fastq.gz", ("a", R1))
        self.step(1, self.raw, self.out, "../escaped", success=False)
        self.assertFalse((self.out / "escaped_barcode01.fastq.gz").exists())

    def test_trim_output_link(self):
        fastq(self.concat / "barcode02.fastq.gz", ("a", R1))
        canary = self.root / "canary"
        canary.write_bytes(b"preserve")
        self.trim3.parent.mkdir(parents=True)
        self.trim3.symlink_to(canary)
        self.trimming(success=False)
        self.assertEqual(canary.read_bytes(), b"preserve")

    def test_demux_output_link(self):
        fastq(self.trim3, ("a", R1))
        canary = self.root / "canary"
        canary.mkdir()
        self.demux.parent.mkdir(parents=True)
        self.demux.symlink_to(canary)
        self.demultiplex(success=False)
        self.assertEqual(list(canary.iterdir()), [])

    def test_demux_reclassification(self):
        fastq(self.trim3, ("a", R1))
        self.demultiplex()
        self.fasta.write_text(f">RPI_1\n{R9}\n>RPI_9\n{R1}\n")
        self.demultiplex()
        self.assertEqual(names(self.demux / "barcode02_RPI_1.fastq"), [])
        self.assertEqual(names(self.demux / "barcode02_RPI_9.fastq"), ["a"])
        fastq(self.trim3, ("b", R9))
        self.demultiplex(success=False)  # other reads

    def test_empty_summary(self):
        fastq(self.trim3)
        self.demultiplex()
        self.assertIn("0 RPIs assigned", self.stdout)

    def test_reserved_name(self):
        fastq(self.trim3, ("a", R1), ("b", R9))
        self.fasta.write_text(f">RPI_1\n{R1}\n>unclassified\n{R9}\n")
        self.demultiplex(success=False)

    def test_trim_retry_failure(self):
        fastq(self.concat / "barcode02.fastq.gz", ("b", R9))
        self.stub("cutadapt", "exit 29")
        self.assertEqual(self.trimming(success=False), 29)
        self.env["PATH"] = os.environ["PATH"]
        self.demultiplex(success=False)
        self.trimming()
        self.demultiplex()
        self.assertEqual(names(self.demux / "barcode02_RPI_9.fastq"), ["b"])

    def test_broken_barcode(self):
        fastq(self.raw / "barcode01/a.fastq.gz", ("a", R1))
        (self.raw / "barcode02").symlink_to(self.root / "missing")
        self.step(1, self.raw, self.out, success=False)

    def test_stale_concat(self):
        fastq(self.raw / "barcode01/a.fastq.gz", ("a", R1))
        fastq(self.raw / "barcode02/b.fastq.gz", ("b", R9))
        self.step(1, self.raw, self.out)
        (self.raw / "barcode02").rename(self.root / "retired")
        self.step(1, self.raw, self.out, success=False)

    def test_stale_demux_alias(self):
        fastq(self.trim3, ("a", R1))
        self.demultiplex()
        sample = self.demux / "barcode02_RPI_1.fastq"
        (self.demux / "RPI_1.fastq").write_bytes(sample.read_bytes())
        self.demultiplex(drop=1)
        self.assertFalse((self.demux / "RPI_1.fastq").exists())

    def test_silent_trim(self):
        fastq(self.concat / "barcode02.fastq.gz", ("a", R1))
        self.stub("cutadapt", "exit 0")
        self.trimming(success=False)

    def test_silent_demux(self):
        fastq(self.trim3, ("a", R1))
        self.demultiplex()
        self.stub("cutadapt", "exit 0")
        self.demultiplex(drop=1, success=False)

    def test_missing_demux_product(self):
        fastq(self.trim3, ("a", R1), ("b", R9))
        executable = shutil.which("cutadapt")
        self.stub("cutadapt", f'"{executable}" "$@" || exit $?\n'
                  f'unlink "{self.demux}/barcode02_RPI_9.fastq"')
        self.demultiplex(success=False)

    def test_trim_output_hardlink(self):
        fastq(self.concat / "barcode02.fastq.gz", ("a", R1))
        canary = self.root / "canary"
        canary.write_bytes(b"preserve")
        self.trim3.parent.mkdir(parents=True)
        os.link(canary, self.trim3)
        self.trimming(success=False)
        self.assertEqual(canary.read_bytes(), b"preserve")

    def test_gzip_panel_restart(self):
        fastq(self.trim3, ("a", R1), ("tie", TIE))
        panel = self.fasta.with_suffix(".fasta.gz")
        panel.write_bytes(gzip.compress(self.fasta.read_bytes()))
        self.demultiplex(panel)
        self.demultiplex(panel)
        self.assertEqual(names(self.demux / "barcode02_RPI_1.fastq"), ["a", "tie"])
        self.demultiplex(panel, drop=1)
        self.assertEqual(names(self.demux / "barcode02_RPI_1.fastq"), ["a"])

    def test_crlf_panel_restart(self):
        fastq(self.trim3, ("a", R1))
        self.fasta.write_bytes(f">RPI_1\r\n{R1}\r\n".encode())
        self.demultiplex()
        self.demultiplex()
        self.assertEqual(names(self.demux / "barcode02_RPI_1.fastq"), ["a"])

    def test_demux_broken_barcode(self):
        fastq(self.trim3, ("a", R1))
        (self.trim / "barcode01").symlink_to(self.root / "missing")
        self.demultiplex(success=False)

    def test_trim_missing_all(self):
        self.concat.mkdir(parents=True)
        self.trimming(success=False)

    def test_demux_missing_all(self):
        self.trim.mkdir(parents=True)
        self.demultiplex(success=False)

    def test_demux_missing_one(self):
        fastq(self.trim3, ("b", R1))
        (self.trim / "barcode01").mkdir()
        self.demultiplex(success=False)

    def test_wrong_sibling(self):
        fastq(self.trim3, ("b", R1))
        panel = self.root / "study_B01.fasta"
        panel.write_text(f">RPI_1\n{R1}\n")
        (self.root / "other_B02.fasta").write_text(f">RPI_9\n{R1}\n")
        (self.root / "study_B02.fasta").write_text(f">RPI_1\n{R1}\n")
        self.demultiplex(panel)
        self.assertEqual({p.name: names(p) for p in self.demux.glob("*_RPI_*.fastq")},
                         {"barcode02_RPI_1.fastq": ["b"]})

    def test_missing_sibling(self):
        fastq(self.trim3, ("b", R1))
        panel = self.root / "study_B01.fasta"
        panel.write_text(f">RPI_1\n{R1}\n")
        self.demultiplex(panel, success=False)

    def test_drop_then_keep(self):
        fastq(self.trim3, ("a", R1), ("tie", TIE))
        self.demultiplex(drop=1)
        self.assertEqual(names(self.demux / "barcode02_RPI_1.fastq"), ["a"])
        amb = self.demux / "barcode02_unclassified_ambiguous.fastq"
        self.assertEqual(names(amb), ["tie"])
        self.demultiplex(drop=0)
        self.assertEqual(names(self.demux / "barcode02_RPI_1.fastq"), ["a", "tie"])
        self.assertEqual(list(self.demux.glob("*ambiguous*")), [])

    def test_missing_file_of_ambiguous_reads(self):
        """The second RPI's result is missing: the first one's must not count again."""
        fastq(self.trim3, ("a", R1), ("tie", TIE), ("b", R9))
        executable = shutil.which("cutadapt")
        # from the second RPI on: the file of ambiguous reads is not written,
        # whatever was at that place before stays there
        self.stub("cutadapt", 'for a; do [ "$last" = -o ] && out=$a; last=$a; done\n'
                  f'mark="{self.root}/second"\n'
                  'case "$out" in */ambiguous.fastq) ;; *) mark=/nonexistent/x;; esac\n'
                  'old=; [ -e "$out" ] && { cp "$out" "$mark.old"; old=1; } 2>/dev/null\n'
                  f'"{executable}" "$@" || exit $?\n'
                  'if [ -e "$mark" ]; then rm -f "$out"; [ -z "$old" ] || cp "$mark.old" "$out"; fi\n'
                  '[ "$mark" = /nonexistent/x ] || touch "$mark"')
        self.demultiplex(drop=1, success=False)
        self.env["PATH"] = os.environ["PATH"]
        self.demultiplex(drop=1)
        kept = [n for p in self.demux.glob("*.fastq") for n in names(p)]
        self.assertEqual(sorted(kept), ["a", "b", "tie"])

    def test_name_with_unclassified_in_it(self):
        fastq(self.trim3, ("a", R1), ("b", R9))
        self.fasta.write_text(f">RPI_1\n{R1}\n>RPI_unclassified_X\n{R9}\n")
        self.demultiplex()
        self.assertEqual(names(self.demux / "barcode02_RPI_unclassified_X.fastq"), ["b"])
        self.assertIn("2 RPIs assigned", self.stdout)

    def test_duplicate_rpi(self):
        fastq(self.trim3, ("a", R1), ("b", R9))
        self.fasta.write_text(f">RPI_1\n{R1}\n>RPI_1\n{R9}\n")
        self.demultiplex(success=False)


if __name__ == "__main__":
    unittest.main(verbosity=2)
