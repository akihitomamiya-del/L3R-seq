#!/usr/bin/env python3
"""A run folder in its supported uses, and what is refused (docs/run-folders.md).

One small run with a known result is made once: a library with two samples of 18 and 12
molecules; 6 of the first sample end at the base after an edited site. Every test copies it or
starts anew, through `L3Rseq run`, the single commands and Snakemake. Wanted are the same
tables, or a refusal that says what to do: never other tables and exit status 0.

    Fresh     1. an analysis in a new output folder
    Again     2. the same command once more: after a stop, after folders were deleted
    Changed   3. other settings, another version, other raw reads
    Late      4. a start from finished steps or from files from elsewhere; single commands
    Refused   5. changed, missing, unfinished and mixed results, links, two commands at a time

From l3rseq_py in a checkout, with the named conda environments:
    python tests/test_run_folders.py [-j 8] [words in the names of the tests]
L3R_TEST_TREE=<checkout> tests another checkout.
"""
import contextlib
import fcntl
import gzip
import json
import os
import random
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import yaml

TREE = Path(os.environ.get("L3R_TEST_TREE", Path(__file__).resolve().parents[1]))
SNAKE = shutil.which("snakemake") or "/opt/miniforge/envs/l3rseq_py/bin/snakemake"
COMP = str.maketrans("ACGT", "TGCA")
BOTH = ("cli", "snake")
BC, ONE, TWO = "barcode01", "barcode01/barcode01_RPI_1", "barcode01/barcode01_RPI_2"
FOLDERS = ("01_concat", "02_trim", "03_demux", "04_umi", "05_consensus", "06_extract", "07_map",
           "08_variants", "09_correct", "10_csv", "11_count", "12_flags")
#: What a late start reads, and a file of it.
INPUTS = {
    "2": f"01_concat/{BC}.fastq.gz", "3": f"02_trim/{BC}/{BC}_trim3.fastq.gz",
    "4": f"03_demux/{ONE}.fastq", "5": f"04_umi/{ONE}/UMIclusterfull/*/umi1bins.fastq",
    "6": f"05_consensus/{ONE}/consensus_*.fa", "7": f"06_extract/{ONE}/*_extracted_trimmed.fa",
    "8": f"07_map/{ONE}/*_primary.sort.bam", "9": f"08_variants/{ONE}/observed_variants.txt",
    "10": f"09_correct/{ONE}/*_corrected.sam",
}
FRESH = "se a fresh output folder"
# A function is found before the program of its name.
FAILS = {"BASH_FUNC_vsearch%%": '() { [[ "$*" != *RPI_2* ]] || return 1; command vsearch "$@"; }'}
CHANGES = """() { command %s "$@"; local rc=$?; printf '\\n' >> "$CHANGES"; return $rc; }"""
WAITS = """() {
    if [[ "$*" == $WHEN && ! -e "$PLACE/there" ]]; then
        touch "$PLACE/there"
        while [ ! -e "$PLACE/go" ]; do sleep 0.05; done
    fi
    command %s "$@"
}"""


def read_all(folder, skip=()):
    """The files in a folder with their content, without logs."""
    return {str(p.relative_to(folder)): p.read_bytes() for p in sorted(folder.rglob("*"))
            if p.is_file() and p.suffix != ".log" and p.name not in skip}


def visible(folder):
    """What is there for the user. (Snakemake does not write the summary.)"""
    return {name: text for name, text in read_all(folder, ("pipeline_summary.tsv",)).items()
            if not re.search(r"(^|/)[.]|^reference/", name)}


def parts(number):
    """A long test: with -j each process takes its share of what `self.part` is given."""
    def mark(test):
        test.parts = number
        return test
    return mark


class Run(unittest.TestCase):
    base, text, log = None, "", ""

    @classmethod
    def setUpClass(cls):
        if "L3R_TEST_BASE" in os.environ:
            cls.base = Path(os.environ["L3R_TEST_BASE"])
        elif cls.base is None:
            temp = tempfile.TemporaryDirectory()
            unittest.addModuleCleanup(temp.cleanup)
            Run.base = Path(temp.name)
        if not (cls.base / "good").exists():
            cls.make_base()
        cls.good = cls.base / "good"
        cls.cfg = yaml.safe_load((cls.base / "cfg.yaml").read_text())
        cls.want = cls.tables(cls.good)

    @classmethod
    def make_base(cls):
        d, rng = cls.base, random.Random(1482)
        cfg = yaml.safe_load((TREE / "tests/config_synthetic.yaml").read_text())
        for key in ("ref", "rpi_fasta"):
            cfg[key] = shutil.copyfile(TREE / cfg[key], str(d / f"{key}.fa"))
        name, *ref = (d / "ref.fa").read_text().upper().splitlines()
        ref = "".join(ref)
        site = ref.index("C", 598)
        (d / "regions.tsv").write_text(f"geneA\t{name.split()[0][1:].lower()}\t1\t700\t+\ttest\n")
        cfg.update(input_dir=str(d / "in"), consensus_rounds=1, min_af=0.05, min_frac=0.1,
                   regions=str(d / "regions.tsv"), housekeeping="geneA", flag_bins=True,
                   threads=dict.fromkeys(("trim", "demux", "umi", "consensus", "map", "correct"), 1))
        indices = (d / "rpi_fasta.fa").read_text().splitlines()[1::2]
        (d / "in" / BC).mkdir(parents=True)
        for file, index, molecules, edited in (("a", 0, 18, 6), ("b", 1, 12, 0)):
            tag = indices[index][7:13]
            adapter = cfg["adapter_fwd"].split(";")[0].replace("NNNNNN", tag)
            with gzip.open(d / f"in/{BC}/{file}.fastq.gz", "wt") as out:
                for i in range(molecules):
                    umi = "".join(rng.choices("ACGT", k=15))
                    gene = ref[71:site] + "T" + ref[site + 1:site + 1 if i < edited else 700]
                    read = cfg["target_fwd"] + gene + "A" * 15 + "CTGAC" + umi
                    read += adapter.translate(COMP)[::-1]
                    for j in range(4 if i == molecules - 1 else 6):
                        out.write(f"@{file}{i}x{j}\n{read}\n+\n{'I' * len(read)}\n")
        (d / "cfg.yaml").write_text(yaml.safe_dump(cfg))
        cls.cfg = cfg
        assert cls.start(d / "good", "snake") == 0, cls.log
        rows = [text.count("\n") - 1 for name, text in cls.tables(d / "good").items()
                if name.startswith("10")]
        assert rows == [18, 12], rows

    def setUp(self):
        self.d = Path(tempfile.mkdtemp(prefix=f"{self._testMethodName}_", dir=self.base))
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)

    @staticmethod
    def part(items):
        first, of = map(int, os.environ.get("L3R_TEST_PART", "0/1").split("/"))
        return list(items)[first::of]

    # ------------------------------------------------------------------ commands
    @classmethod
    def words(cls, out, how, *args, tree=TREE, work=None, **settings):
        """The command line of a run, with a config file and a working folder of its own."""
        work = work or out.parent / f"work_{out.name}"
        work.mkdir(exist_ok=True)
        cfg = work / "cfg.yaml"
        cfg.write_text(yaml.safe_dump(dict(cls.cfg, output_dir=str(out), **settings)))
        if how == "cli":
            return [tree / "L3Rseq", "run", "--config-file", cfg, "--threads", "1",
                    "--keep-intermediates", *args]
        return [SNAKE, "-s", tree / "Snakefile", "--directory", work, "--cores", "2",
                "--configfile", cfg, *args]

    @classmethod
    def call(cls, words, cwd=TREE, env=()):
        run = subprocess.run([str(w) for w in words], cwd=cwd, text=True, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT,
                             env=dict(os.environ, THREADS="1", UMI_PARALLEL_JOBS="1", **dict(env)))
        cls.text, cls.log = run.stdout, run.stdout[-3000:]
        return run.returncode

    @classmethod
    def start(cls, out, how, *args, env=(), tree=TREE, **settings):
        return cls.call(cls.words(out, how, *args, tree=tree, **settings), tree, env)

    def command(self, name, *words, env=(), cwd=TREE, **settings):
        """A single command, with the settings of the same config file."""
        cfg = self.d / "single.yaml"
        cfg.write_text(yaml.safe_dump(dict(self.cfg, **settings)))
        return self.call((TREE / "L3Rseq", "--config-file", cfg, name, *words), cwd, env)

    def at_work(self, words, program, when="*"):
        """Start a command. It stops to wait at its first call of a program with such words."""
        place = Path(tempfile.mkdtemp(prefix="wait", dir=self.d))
        env = {"PLACE": str(place), "WHEN": when, f"BASH_FUNC_{program}%%": WAITS % program}
        with (place / "log.txt").open("w") as log:
            started = subprocess.Popen(
                [str(w) for w in words], cwd=TREE, stdout=log, stderr=subprocess.STDOUT,
                start_new_session=True,
                env=dict(os.environ, THREADS="1", UMI_PARALLEL_JOBS="1", **env))
        self.addCleanup(self.kill, started)
        while started.poll() is None and not (place / "there").exists():
            time.sleep(0.05)
        self.assertIsNone(started.poll(), (place / "log.txt").read_text()[-3000:])
        return started, place

    @staticmethod
    def kill(started):
        """All processes of a command, at once."""
        with contextlib.suppress(ProcessLookupError):
            os.killpg(started.pid, signal.SIGKILL)
        started.wait()

    # ------------------------------------------------------------------- results
    @staticmethod
    def tables(out):
        return {str(p.relative_to(out)): p.read_text() for pattern in
                ("10_csv/*.csv", "11_count/**/*.tsv", "12_flags/*.tsv") for p in sorted(out.glob(pattern))}

    @staticmethod
    def settings_of(out):
        """The names of the records: they hold a checksum of all settings."""
        return sorted(str(p.relative_to(out)) for p in (out / ".l3rseq").rglob("*.json"))

    def same(self, rc, out, want=None):
        self.assertEqual(rc, 0, self.log)
        found, want = self.tables(out), want or self.want
        self.assertEqual(sorted(found), sorted(want))
        self.assertEqual([name for name in want if found[name] != want[name]], [])

    def refused(self, rc, *words):
        self.assertNotEqual(rc, 0, self.log)
        for word in words:
            self.assertIn(word, self.text)

    @contextlib.contextmanager
    def untouched(self, *folders):
        before = [read_all(folder) for folder in folders]
        yield
        for folder, files in zip(folders, before, strict=True):
            self.assertEqual(files, read_all(folder), folder)

    def copy(self, name="run", without=()):
        out = self.d / name
        shutil.copytree(self.good, out, symlinks=True)
        for folder in without:
            shutil.rmtree(out / folder)
        return out

    def one(self, out, pattern):
        found = list(out.glob(pattern))
        self.assertEqual(len(found), 1, pattern)
        return found[0]

    @staticmethod
    def shorten(path):
        """Other content under the old time stamp."""
        stat = path.stat()
        text = path.read_bytes()
        path.write_bytes(text[: len(text) * 2 // 3])
        os.utime(path, ns=(stat.st_atime_ns, stat.st_mtime_ns))

    def raw(self, name="raw"):
        """A second folder of raw reads."""
        return Path(shutil.copytree(self.base / "in", self.d / name))

    def fewer(self, raw):
        """Take the last molecule of the first sample away."""
        part = raw / BC / "a.fastq.gz"
        lines = gzip.decompress(part.read_bytes()).splitlines(True)
        part.write_bytes(gzip.compress(b"".join(lines[:-16])))

    def other_run(self, **settings):
        """A finished run on reads without the last molecule of the first sample."""
        raw, out = self.raw("raw_other"), self.d / "other"
        self.fewer(raw)
        self.assertEqual(self.start(out, "cli", input_dir=str(raw), **settings), 0, self.log)
        self.assertNotEqual(self.tables(out), self.want)
        return out

    def unfinished(self, out, folder, unit):
        """As a step leaves a result when it is killed."""
        record, = (p for p in (out / ".l3rseq" / folder).rglob("*.json")
                   if p.name.startswith(f"{unit.split('/')[-1]}."))
        record.rename(record.with_name(f"{unit.split('/')[-1]}.unfinished"))


class Fresh(Run):
    """1. An analysis in a new output folder."""

    def test_both_launchers_write_the_same_files(self):
        """The good run is one of Snakemake. Also where a decimal comma is usual."""
        german = self.d / "de_DE.UTF-8"
        made = subprocess.run(["localedef", "-i", "de_DE", "-f", "UTF-8", german],
                              capture_output=True, check=False).returncode == 0
        env = {"LOCPATH": str(self.d), "LC_ALL": german.name} if made else {}
        for how in ("cli", "snake") if made else ("cli",):
            out = self.d / how
            self.same(self.start(out, how, env=env), out)
            one, two = visible(out), visible(self.good)
            self.assertEqual([n for n in one if n[:2] > "05"], [n for n in two if n[:2] > "05"])
            self.assertEqual([n for n in one.keys() & two.keys() if one[n] != two[n]
                              and not n.endswith((".gz", ".bam", ".bai", ".sam", ".vcf", ".err"))], [])

    @parts(2)
    def test_things_beside_the_raw_reads(self):
        """No barcode is made of them, and none is lost."""
        raw = self.raw()
        (raw / BC / "._a.fastq.gz").write_bytes(b"macOS")
        shutil.copytree(raw / BC, raw / "unclassified")  # of MinKNOW
        (raw / "barcode07").mkdir()
        shutil.copy(self.cfg["ref"], raw)
        for how in self.part(BOTH):
            for out in (self.d / how, raw):  # also in the folder of the raw reads itself
                with self.subTest(how=how, out=out.name):
                    self.same(self.start(out, how, input_dir=str(raw)), out)
                    self.same(self.start(out, how, input_dir=str(raw)), out)
            for folder in (*FOLDERS, ".l3rseq", "reference"):
                shutil.rmtree(raw / folder, ignore_errors=True)
        for name, make in (("barcode02", lambda p: p.symlink_to(self.d / "nowhere")),
                           (f"{BC}/c.fastq.gz", lambda p: p.write_bytes(b""))):
            make(raw / name)
            for how in self.part(BOTH):
                with self.subTest(how=how, name=name):
                    out = self.d / f"none_{how}"
                    self.refused(self.start(out, how, input_dir=str(raw)), name.split("/")[-1])
                    self.assertFalse(list(out.glob("10_csv/*")))
            (raw / name).unlink()

    def test_wrong_words_are_refused_before_anything_is_done(self):
        out, panel, words = self.d / "never", self.d / "study_B07.fasta", "--start-at"
        shutil.copy(self.cfg["rpi_fasta"], panel)
        for how, args, settings, said in (
            ("cli", (words, "13"), {}, "is after"), ("cli", (words, "x"), {}, "step numbers"),
            ("cli", (words, "9", "--stop-at", "8"), {}, "is after"),
            ("cli", (words, "5", "--prefilter"), {}, "--prefilter belongs to step 4"),
            ("cli", ("--umi-join-ratio", "0.5"), {}, "umi_join_ratio"),
            ("cli", ("--ref", self.d / "none.fa"), {}, "not found"),
            ("cli", (), {"umi_method": "umic_seq"}, "umic_seq"), ("snake", (), {"umi_method": "umic_seq"}, "umi_method"),
            ("cli", (), {"map_preset": "lr:hq --eqx"}, "--eqx"), ("snake", (), {"map_preset": "lr:hq --eqx"}, "--eqx"),
            ("cli", (), {"rpi_fasta": str(panel)}, "Missing RPI panel"),
            ("snake", (), {"concat_prefix": "../x"}, "concat_prefix"),
            ("cli", (), {"regions": str(self.d / "none.tsv")}, "not found"),
            ("snake", (), {"regions": str(self.d / "none.tsv")}, "none.tsv"),
        ):
            with self.subTest(how=how, args=args, settings=settings):
                self.refused(self.start(out, how, *args, **settings), said)
                self.assertFalse([p for p in out.rglob("*") if p.is_file() and p.suffix != ".log"])
        for how in ("cli", "snake"):
            self.refused(self.start(self.d / "my run", how), "must not have a space")
            self.assertFalse((self.d / "my run").exists())
        pipe = f'exec "$0" map --input "$1" --outdir "$2" --ref <(cat "{self.cfg["ref"]}")'
        run = ("bash", "-c", pipe, TREE / "L3Rseq", self.good / "06_extract", out)
        self.refused(self.call(run), "is a pipe, which can be read only once")

    @parts(2)
    def test_output_folder_reached_by_links(self):
        """`link/../run`: the folder that the system opens, not the one of the text."""
        store, here = self.d / "store", self.d / "here"
        (store / "in").mkdir(parents=True)
        here.mkdir()
        (here / "link").symlink_to(store / "in")
        other = self.other_run().rename(here / "run")  # the folder of the text
        (here / "disk").symlink_to(self.d / "disk")
        (self.d / "disk").mkdir()
        with self.untouched(other):
            for how in self.part(BOTH):
                for out, real in ((here / "link/../run", store / "run"), (here / "disk", self.d / "disk")):
                    with self.subTest(how=how, out=out.name):
                        self.same(self.start(out, how), real)
                        self.same(self.start(out, "cli", "--start-at", "10"), real)
                        rc = self.command("export", "--input", f"{out}/09_correct", "--outdir", self.d / how)
                        self.assertEqual(rc, 0, self.log)
                        self.assertEqual(read_all(self.d / how / "10_csv"), read_all(real / "10_csv"))
                        for path in (*real.iterdir(), self.d / how):
                            shutil.rmtree(path) if path.is_dir() else path.unlink()

    def test_without_correction(self):
        """`skip_correct`: genes are counted from the mapped reads."""
        for how in ("cli", "snake"):
            with self.subTest(how=how):
                out = self.d / how
                for _ in range(2):
                    self.assertEqual(self.start(out, how, skip_correct=True), 0, self.log)
                self.assertFalse([f for f in FOLDERS[7:10] + FOLDERS[11:] if (out / f).exists()])
                count = [line.split("\t") for line in
                         (out / "11_count/gene_counts_all.tsv").read_text().splitlines()]
                self.assertEqual(sum(int(row[2]) for row in count[1:]), 30)
                self.refused(self.start(self.copy(how + "2"), how, skip_correct=True), FRESH)

    def test_the_other_umi_method(self):
        use = {"umi_method": "umic-seq", "umi_sample_size": 10, "umi_size_thresh": 3,
               "umi_probe": str(TREE / "resources/probes/RPI_probe_bottom_20nt.fasta")}
        for how in ("cli", "snake"):
            out = self.d / how
            self.assertEqual(self.start(out, how, **use), 0, self.log)
        self.assertGreater(sum(t.count("\n") for t in self.tables(self.d / "cli").values()), 25)
        self.same(0, self.d / "cli", self.tables(self.d / "snake"))

    @parts(2)
    def test_a_sample_without_editing_sites_or_bins(self):
        """An empty list is a result, and so is a sample whose reads give no UMI bin."""
        raw = self.raw()
        lines = gzip.decompress((raw / BC / "b.fastq.gz").read_bytes()).splitlines()
        with gzip.open(raw / BC / "b.fastq.gz", "wb") as out:  # one read of each molecule
            for i in range(0, len(lines), 24):
                out.write(b"\n".join(lines[i:i + 4]) + b"\n")
        for how in self.part(BOTH):
            with self.subTest(how=how):
                out = self.d / how
                for _ in range(2):
                    rc = self.start(out, how, min_af=1, input_dir=str(raw))
                    self.assertEqual(rc, 0, self.log)
                    csv = [t.count("\n") - 1 for n, t in self.tables(out).items() if n[:2] == "10"]
                    self.assertEqual(csv, [18, 0])
                self.assertEqual((out / f"08_variants/{ONE}/observed_variants.txt").read_text(), "")
                self.assertTrue((out / f"04_umi/{TWO}/no_umi_bins.txt").exists())


class Again(Run):
    """2. The same command once more continues the run."""

    def test_nothing_is_made_twice(self):
        def stamps(out):
            return {p: p.stat().st_mtime_ns for p in out.rglob("*") if p.is_file() and p.suffix != ".log"}

        (self.d / "empty" / BC).mkdir(parents=True)
        for how in ("cli", "snake"):
            with self.subTest(how=how):
                out = self.copy(how)
                before = stamps(out)
                self.same(self.start(out, how), out)
                self.assertEqual(stamps(out), before)
                # The raw reads were moved away, reads and bins were deleted.
                for folder in FOLDERS[:4]:
                    shutil.rmtree(out / folder)
                before = stamps(out)
                self.same(self.start(out, "snake", input_dir=str(self.d / "empty")), out)
                self.same(self.start(out, "cli", "--start-at", "10"), out)
                self.assertEqual(stamps(out), before)
        self.same(self.start(out, "cli"), out)  # it makes the bins again, and finds them the same

    @parts(2)
    def test_folders_that_were_deleted(self):
        for how in self.part(BOTH):
            for gone in (FOLDERS[4:], FOLDERS[8:9], FOLDERS):
                with self.subTest(how=how, gone=gone):
                    out = self.copy(f"{how}{len(gone)}", without=gone)
                    self.same(self.start(out, how), out)

    def stopped(self, program, when="*"):
        """Killed at the first call of a program. Then the same command, and nothing else."""
        for how in ("cli", "snake"):
            with self.subTest(how=how):
                out = self.d / how
                started, _ = self.at_work(self.words(out, how), program, when)
                self.kill(started)
                if how == "snake":
                    self.assertEqual(self.start(out, how, "--unlock"), 0, self.log)
                    self.same(self.start(out, how, "--rerun-incomplete"), out)
                else:
                    self.same(self.start(out, how), out)

    def test_stopped_in_step_02(self):
        self.stopped("cutadapt")

    def test_stopped_in_step_04(self):
        self.stopped("vsearch", "*RPI_2*")

    def test_stopped_in_step_05(self):
        self.stopped("minimap2", "*RPI_2*")

    def test_stopped_in_step_09(self):
        self.stopped("python", "*tail_correct*")

    def test_stopped_in_step_10(self):
        """One table is there, the other one is not."""
        self.stopped("python3", "*export_csv*RPI_2*")

    def test_a_tool_fails_for_one_sample(self):
        for how in ("cli", "snake"):
            with self.subTest(how=how):
                out = self.d / how
                self.refused(self.start(out, how, env=FAILS), "barcode01_RPI_2")
                self.assertTrue((out / f"04_umi/{ONE}/UMIclusterfull").exists())
                self.refused(self.start(out, "cli", "--start-at", "5"), "Start again at step 4")
                self.same(self.start(out, how), out)

    def test_the_jobs_of_a_killed_snakemake(self):
        """They go on, and would put their results into those of the next command."""
        out = self.d / "jobs"
        started, place = self.at_work(self.words(out, "snake"), "vsearch")
        os.kill(started.pid, signal.SIGKILL)  # Snakemake alone
        for how in ("cli", "snake"):
            self.refused(self.start(out, how), "another L3Rseq command is at work")
        (place / "go").touch()
        handle = os.open(out, os.O_RDONLY)
        self.addCleanup(os.close, handle)
        fcntl.flock(handle, fcntl.LOCK_EX)  # when the jobs have ended
        fcntl.flock(handle, fcntl.LOCK_UN)
        self.assertEqual(self.start(out, "snake", "--unlock"), 0, self.log)
        self.same(self.start(out, "snake", "--rerun-incomplete"), out)

    def test_a_library_that_came_later(self):
        for how in ("cli", "snake"):
            with self.subTest(how=how):
                raw, out = self.raw(f"raw_{how}"), self.copy(how, without=("02_trim", "06_extract"))
                shutil.copytree(raw / BC, raw / "barcode02")
                self.assertEqual(self.start(out, how, input_dir=str(raw)), 0, self.log)
                self.assertEqual([t.count("\n") - 1 for n, t in self.tables(out).items()
                                  if n[:2] == "10"], [18, 12, 18, 12])

    def test_a_copied_run_folder(self):
        """Without its time stamps; and with `cp -al`, where the files are those of the other run."""
        plain, linked = self.d / "plain", self.d / "linked"
        shutil.copytree(self.good, plain, copy_function=shutil.copyfile)
        subprocess.run(["cp", "-al", self.good, linked], check=True)
        with self.untouched(self.good):
            for how in BOTH:
                self.same(self.start(linked, how), linked)
                self.assertEqual(self.start(linked, how, umi_size_thresh=5), 0, self.log)
                self.assertNotEqual(self.tables(linked), self.want)
        for more in ((), ("--touch",), ()):
            self.same(self.start(plain, "snake", *more), plain)


class Changed(Run):
    """3. Other settings, another version, other raw reads."""

    def changed(self, *settings):
        """In the same folder: the steps concerned are run again, and give what a new run gives.

        Snakemake made the run where it is: a copy has no part in what Snakemake remembers of it.
        """
        kept, use = {how: self.d / how for how in self.part(BOTH)}, {}
        for how, out in kept.items():
            self.same(self.start(out, how), out)
        for number, more in enumerate(settings):
            use |= more
            new = self.d / f"new{number}"
            self.assertEqual(self.start(new, "snake", **use), 0, self.log)
            for how, out in kept.items():
                with self.subTest(how=how, use=use):
                    self.same(self.start(out, how, **use), out, self.tables(new))
                    self.assertEqual(self.settings_of(out), self.settings_of(new))
                    self.same(self.start(out, "snake", "--dry-run", **use), out, self.tables(new))
                    self.assertIn("Nothing to be done", self.text)

    @parts(2)
    def test_settings_of_the_reads_and_bins(self):
        self.changed({"adapter_trim3": self.cfg["adapter_trim3"][1:]},
                     {"demux_min_overlap": 19, "umi_size_thresh": 5})

    @parts(2)
    def test_settings_of_the_molecules(self):
        self.changed({"consensus_rounds": 2, "target_rev": self.cfg["target_rev"][:-1]},
                     {"map_preset": "map-ont", "min_af": 0.2})

    @parts(2)
    def test_settings_of_the_tables(self):
        self.changed({"count_pattern": "TC", "clip_thresh": 20}, {"min_frac": 0.9, "flag_low_reads": True})

    def test_the_plan_of_snakemake(self):
        """Another value for one setting at a time: the step concerned and those after it are planned.

        Also when the reference was written again or moved, or its copy in the run was deleted."""
        out, ref = self.d / "run", shutil.copy(self.cfg["ref"], self.d / "ref.fa")
        self.same(self.start(out, "snake", ref=str(ref)), out)
        rules = ["umi", "consensus", "extract", "map", "variants", "correct", "export_csv", "count", "flag_bins"]
        want = {"error_rate=0.1": ["trim", "demux"], "demux_error_rate=0": ["demux"],  # samples not known yet
                "umi_size_thresh=5": rules, "consensus_rounds=2": rules[1:], "target_min_overlap=50": rules[2:],
                "map_preset=asm5": rules[3:], "min_af=0.6": rules[4:], "clip_thresh=20": rules[5:],
                "min_frac=0.9": ["count"], "flag_low_reads=true": ["flag_bins"], "pattern=CT": []}
        for what in ("as it was", "written again", "moved", "copy deleted"):
            if what == "written again":
                ref.write_text(ref.read_text())
            elif what == "moved":
                ref = ref.rename(self.d / "moved.fa")
            elif what == "copy deleted":
                shutil.rmtree(out / "reference")
            words = [str(w) for w in self.words(out, "snake", "--dry-run", "--nolock", ref=str(ref))]
            self.assertEqual(self.call(words), 0, self.log)
            self.assertIn("Nothing to be done", self.text)
            jobs = {use: subprocess.Popen([*words, "--config", use], cwd=TREE, text=True,
                                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT) for use in want}
            for use, job in jobs.items():
                with self.subTest(reference=what, use=use):
                    text = job.communicate()[0]
                    self.assertEqual(job.returncode, 0, text[-2000:])
                    plan = re.findall(r"^(\w+) +[0-9]+$", text.partition("Job stats:")[2].partition("total")[0], re.M)
                    more = {"all", "stage_reference"}
                    if what == "copy deleted" and "correct" in want[use]:
                        more |= set(rules[3:])  # made for one, it is new for all of them
                    self.assertEqual(set(plan) - more, set(want[use]) - more)

    @parts(4)
    def test_a_reference_or_a_list_that_was_edited(self):
        """Under its old name, with its old time stamp or a new one."""
        ref, rpi, regions = (self.d / n for n in ("ref.fa", "rpi.fa", "regions.tsv"))
        shutil.copy(self.cfg["ref"], ref)
        shutil.copy(self.cfg["rpi_fasta"], rpi)
        shutil.copy(self.cfg["regions"], regions)
        use = {"ref": str(ref), "rpi_fasta": str(rpi), "regions": str(regions)}
        out = self.d / "run"
        self.same(self.start(out, "snake", **use), out)
        end = ref.read_text()[-5:]
        for path, old, new in self.part(((ref, end, end[::-1].strip() + "\n"), (rpi, ">RPI_2\n", ">RPI_X\n"),
                                         (regions, "geneA", "geneB"), (ref, end, "\n"))):
            with self.subTest(file=path.name, new=new):
                stamp = path.stat().st_mtime_ns
                path.write_text(new.join(path.read_text().rsplit(old, 1)))
                if new != "\n":
                    os.utime(path, ns=(stamp, stamp))
                fresh = self.d / f"new_{path.name}_{len(new)}"
                self.assertEqual(self.start(fresh, "cli", **use), 0, self.log)
                if path == rpi:  # a sample of another name: the old one would stay
                    self.refused(self.start(out, "snake", **use), "barcode01_RPI_2", FRESH)
                else:
                    self.same(self.start(out, "snake", **use), out, self.tables(fresh))
                path.write_text(old.join(path.read_text().rsplit(new, 1)))

    def test_a_blast_database(self):
        """Replaced under its name, and moved away."""
        rng, use = random.Random(3), {"blast_db": str(self.d / "db")}

        def database():
            fasta = self.d / "db.fa"
            fasta.write_text(">x\n" + "".join(rng.choices("ACGT", k=400)) + "\n")
            tool = shutil.which("makeblastdb") or f"{Path(sys.executable).parent}/makeblastdb"
            subprocess.run([tool, "-in", fasta, "-dbtype", "nucl", "-out", self.d / "db"],
                           check=True, stdout=subprocess.DEVNULL)

        database()
        out = self.d / "run"
        self.same(self.start(out, "snake", **use), out)
        self.same(self.start(out, "snake", **use), out)
        self.assertIn("Nothing to be done", self.text)
        database()
        self.refused(self.start(out, "cli", "--start-at", "10", **use), "another blast_db", "step 9")
        self.same(self.start(out, "snake", **use), out)
        self.assertNotIn("Nothing to be done", self.text)
        for part in self.d.glob("db.*"):
            part.unlink()
        with self.untouched(out):
            self.same(self.start(out, "cli", "--start-at", "10", **use), out)
            self.assertIn("NOTE: blast_db is not compared", self.text)
            self.refused(self.start(out, "snake", **use), "blast_db")

    def test_another_version(self):
        """One changed line in the code of step 05. A changed comment is no other version."""
        tree, code = self.d / "tree", "src/l3rseq/homopolymer_vote.py"
        shutil.copytree(TREE, tree, symlinks=True, ignore=shutil.ignore_patterns(
            ".git", "output", "node_modules", "__pycache__", ".snakemake"))
        text = (tree / code).read_text()
        self.assertEqual(text.count("MIN_RUN = 10"), 1)
        (tree / code).write_text(f"# another comment\n{text}")
        out = self.copy()
        self.same(self.start(out, "snake", tree=tree), out)
        self.assertIn("Nothing to be done", self.text)
        (tree / code).write_text(text.replace("MIN_RUN = 10", "MIN_RUN = 1000"))
        gone = self.copy("gone", without=FOLDERS[:5])  # nothing of step 05 is left
        for run in (out, gone):
            for start in ("7", "10"):
                with self.subTest(run=run.name, start=start), self.untouched(run):
                    rc = self.start(run, "cli", "--start-at", start, tree=tree)
                    self.refused(rc, "another version of step 5", "Start again at step 5")
        self.same(self.start(gone, "cli", "--start-at", "10", tree=tree,
                             env={"L3RSEQ_UNCHECKED_INPUT": "1"}), gone)
        for how, run in (("snake", out), ("cli", gone)):
            self.assertEqual(self.start(run, how, tree=tree), 0, self.log)
            self.assertIn("runs_set_to_read_median.tsv", str(list(run.glob(f"05_consensus/{ONE}/*"))))
            self.assertEqual(len(list((run / ".l3rseq/05_consensus" / BC).iterdir())), 2)

    def test_other_raw_reads(self):
        """In a finished run and in one that was stopped after step 01, 02 or 03."""
        raw, more = self.raw(), self.raw("raw_more")
        shutil.copy(more / BC / "a.fastq.gz", more / BC / "c.fastq.gz")
        self.fewer(raw)
        os.utime(raw / BC / "a.fastq.gz", (1e9, 1e9))
        for stop in ("1", "2", "3", ""):
            out = self.copy(f"run{stop}")
            if stop:
                shutil.rmtree(out)
                self.assertEqual(self.start(out, "cli", "--stop-at", stop), 0, self.log)
            for other in (raw, more):
                for how in ("cli", "snake"):
                    with self.subTest(stop=stop, other=other.name, how=how), self.untouched(out):
                        rc = self.start(out, how, input_dir=str(other))
                        self.refused(rc, BC, FRESH)
        with self.untouched(out):
            self.refused(self.command("concat", "--input", raw, "--outdir", out), FRESH)
            for start in ("2", "4", "10"):
                rc = self.start(out, "cli", "--start-at", start, input_dir=str(raw))
                self.refused(rc, "The raw reads", FRESH)
        for how in ("cli", "snake"):
            self.same(self.start(self.d / f"run{stop}", how), out)

    def test_raw_reads_of_the_same_size_and_time(self):
        """Files of another library in the place of the first ones: the content counts."""
        raw, out = self.raw(), self.d / "run"
        part = raw / BC / "a.fastq.gz"
        reads = gzip.decompress(part.read_bytes())
        part.write_bytes(gzip.compress(reads, compresslevel=0, mtime=0))
        self.same(self.start(out, "cli", input_dir=str(raw)), out)
        lines, stat = reads.splitlines(), part.stat()
        one, two = (lines[4 * 6 * i + 1] for i in (15, 16))  # two molecules
        other = reads.replace(two, one[:-len(two)] + one[-len(two):])
        self.assertEqual((len(other), other == reads), (len(reads), False))
        part.write_bytes(gzip.compress(other, compresslevel=0, mtime=0))
        os.utime(part, ns=(stat.st_atime_ns, stat.st_mtime_ns))
        self.assertEqual(part.stat().st_size, stat.st_size)
        for how in ("cli", "snake"):
            self.refused(self.start(out, how, input_dir=str(raw)), BC, FRESH)


class Late(Run):
    """4. A start from finished steps or from files from elsewhere; single commands."""

    @parts(3)
    def test_in_a_new_folder(self):
        """The steps before are links to the first run, which is only read."""
        with self.untouched(self.good):
            for step in self.part(range(2, 11)):
                with self.subTest(step=step):
                    out = self.d / f"from{step}"
                    for _ in range(1 + (step in (4, 9))):  # also once more, through its own links
                        rc = self.start(out, "cli", "--start-at", str(step), "--input", self.good)
                        self.same(rc, out)
                    self.assertTrue((out / FOLDERS[step - 2]).is_symlink())
                    self.assertFalse((out / FOLDERS[step - 1]).is_symlink())

    def test_another_setting_of_a_late_step(self):
        """In a new folder, with the steps before of the first run."""
        use, new, out = {"count_pattern": "TC", "min_frac": 0.9}, self.d / "new", self.d / "out"
        self.assertEqual(self.start(new, "snake", **use), 0, self.log)
        with self.untouched(self.good):
            rc = self.start(out, "cli", "--start-at", "9", "--input", self.good, **use)
            self.same(rc, out, self.tables(new))

    @parts(2)
    def test_in_the_run_folder(self):
        """All that follows was deleted; or nothing was."""
        for step in self.part(range(2, 11)):
            with self.subTest(step=step):
                out = self.copy(f"run{step}", without=FOLDERS[step - 1:] if step % 2 else ())
                self.same(self.start(out, "cli", "--start-at", f"{step:02}"), out)

    def test_a_first_run_that_was_repeated(self):
        """The results that were made from its former ones are no longer its results."""
        first, second = self.copy("first"), self.d / "second"
        self.same(self.start(second, "cli", "--start-at", "5", "--input", first), second)
        self.assertEqual(self.start(first, "cli", umi_size_thresh=5), 0, self.log)
        with self.untouched(second):
            for words in (("--start-at", "5"), ("--start-at", "10")):
                self.refused(self.start(second, "cli", *words), "umi_size_thresh")
            for name, source in (("export", "09_correct"), ("flag-bins", "")):
                rc = self.command(name, "--input", second / source, "--outdir", self.d / "new")
                self.refused(rc, "was not made from the present results")

    @parts(2)
    def test_reads_of_the_user(self):
        """Joined or demultiplexed elsewhere: taken as they are, and it is said."""
        names, demux = self.d / "names", self.d / "reads"
        (names / BC).mkdir(parents=True)
        shutil.copytree(self.good / "03_demux", demux)
        for path in demux.rglob("*unclassified*"):
            path.unlink()
        for step, stage in self.part((("4", "03_demux"), ("2", "01_concat"))):
            source = demux if step == "4" else self.good / stage
            out = self.d / f"cli{step}"
            if step == "2":
                shutil.copytree(source, self.d / "joined")
                source = self.d / "joined"
            self.same(self.start(out, "cli", "--start-at", step, "--input", source), out)
            self.assertIn("has no records of this pipeline", self.text)
            staged = self.d / f"snake{step}"
            shutil.copytree(source, staged / stage)
            for how, words in (("snake", ()), ("snake", ()), ("cli", ("--start-at", step))):
                self.same(self.start(staged, how, *words, input_dir=str(names)), staged)
                self.assertIn("has no records of this pipeline", self.text)
            self.shorten(self.one(staged, INPUTS[step]))
            for how, words in (("snake", ()), ("cli", ("--start-at", step))):
                with self.untouched(staged):
                    self.refused(self.start(staged, how, *words, input_dir=str(names)), FRESH)

    def test_reads_of_the_user_for_one_barcode(self):
        """Steps 01 to 03 are run for the other one."""
        raw, out = self.raw(), self.d / "run"
        (raw / BC).rename(raw / "barcode02")
        (raw / BC).mkdir()
        shutil.copytree(self.good / "03_demux" / BC, out / "03_demux" / BC)
        for how, words in (("snake", ()), ("cli", ("--start-at", "4")), ("snake", ("--dry-run",))):
            self.assertEqual(self.start(out, how, *words, input_dir=str(raw)), 0, self.log)
            self.assertIn("03_demux has no records of this pipeline for barcode01.", self.text)
            self.assertEqual([t.count("\n") - 1 for n, t in self.tables(out).items()
                              if n[:2] == "10"], [18, 12, 18, 12])
        self.assertIn("Nothing to be done", self.text)

    @parts(2)
    def test_results_without_records(self):
        """Of v1.2.10 or of another program: only with the switch, on one's own responsibility."""
        old, switch = self.copy("old"), {"L3RSEQ_UNCHECKED_INPUT": "1"}
        shutil.rmtree(old / ".l3rseq")
        with self.untouched(old):
            self.refused(self.start(old, "snake"), "without a record", FRESH)
            self.refused(self.start(old, "cli"), "without a record", FRESH)
            for step in self.part(("5", "6", "7", "8", "9", "10")):
                with self.subTest(step=step):
                    out, words = self.d / f"new{step}", ("--start-at", step, "--input", old)
                    self.refused(self.start(out, "cli", *words), "L3RSEQ_UNCHECKED_INPUT=1")
                    self.assertFalse([p for p in out.iterdir() if p.suffix != ".log"])
                    self.same(self.start(out, "cli", *words, env=switch), out)
            for name, source in (("count", old), ("flag-bins", old), ("export", old / "09_correct")):
                words = ("--input", source, "--outdir", self.d / "tables")
                words += ("--regions", self.cfg["regions"]) if name == "count" else ()
                self.refused(self.command(name, *words), "L3RSEQ_UNCHECKED_INPUT=1")
                self.assertEqual(self.command(name, *words, env=switch), 0, self.log)
        self.same(0, self.d / "tables")

    def test_settings_of_the_steps_before(self):
        """They are those that the results were made with, or the first step to repeat is named."""
        other = self.d / "other.fa"
        other.write_text(Path(self.cfg["ref"]).read_text() + "ACGT\n")
        rpi = self.d / "rpi.fa"
        rpi.write_text(Path(self.cfg["rpi_fasta"]).read_text().replace(">", ">x", 1))
        out, part = self.copy(), self.copy("part", without=FOLDERS[:8])
        for step, use in (("2", {"adapter_trim3": "ACGT"}), ("3", {"rpi_fasta": str(rpi)}),
                          ("4", {"umi_size_thresh": 5}), ("5", {"consensus_rounds": 3}),
                          ("6", {"target_fwd": "ACGT"}), ("7", {"ref": str(other)}),
                          ("8", {"min_af": 0.5}), ("9", {"count_pattern": "TC"})):
            for run in (out, part):
                with self.subTest(step=step, use=use, run=run.name), self.untouched(run):
                    rc = self.start(run, "cli", "--start-at", "10", **use)
                    self.refused(rc, f"results of step {step} with", f"Start again at step {step},")
        with self.untouched(out):
            self.refused(self.start(out, "cli", "--start-at", "9", min_af=0.5), "step 8 with min_af")
            self.refused(self.start(out, "cli", "--start-at", "9", "--pattern", "AG"), "pattern")

    def test_editing_sites(self):
        out, sites, ref = self.d / "run", self.d / "sites.txt", ("--ref", self.cfg["ref"])
        shutil.copy(self.good / f"08_variants/{ONE}/observed_variants.txt", sites)
        words = ("--start-at", "9", "--input", self.good, "--var", sites)
        self.assertEqual(self.start(out, "cli", *words, min_af=0.5), 0, self.log)
        first = self.tables(out)["10_csv/barcode01_barcode01_RPI_1.csv"]
        self.assertEqual(first, self.want["10_csv/barcode01_barcode01_RPI_1.csv"])
        # Found beside the mapped reads, else asked for.
        new, alone = self.d / "new", self.d / "alone"
        rc = self.command("correct", "--input", self.good / "07_map", "--outdir", new, *ref)
        self.assertEqual(rc, 0, self.log)
        sams = [{n: re.sub(b"(?m)^@.*\n", b"", t) for n, t in read_all(run / "09_correct").items()
                 if n.endswith(".sam")} for run in (new, self.good)]
        self.assertEqual(sams[0], sams[1])
        shutil.copytree(self.good, alone)
        shutil.rmtree(alone / "08_variants")
        shutil.rmtree(alone / "09_correct")
        self.refused(self.start(alone, "cli", "--start-at", "9"), "No list of editing sites")
        # Those of other molecules.
        other = self.other_run()
        shutil.rmtree(other / "09_correct")
        shutil.rmtree(other / "08_variants")
        shutil.copytree(self.good / "08_variants", other / "08_variants")
        shutil.copytree(self.good / ".l3rseq/08_variants", other / ".l3rseq/08_variants", dirs_exist_ok=True)
        rc = self.command("correct", "--input", other / "07_map", "--outdir", other, *ref)
        self.refused(rc, "08_variants")

    def test_input_dir_of_the_config_file(self):
        """A late start takes it for the raw reads. When it is something else, it is asked for."""
        out, other = self.copy(), self.other_run()
        for step, place in (("4", other / "03_demux"), ("9", other), ("7", other / "06_extract")):
            with self.subTest(step=step, place=place.name), self.untouched(out):
                rc = self.start(out, "cli", "--start-at", step, input_dir=str(place))
                self.refused(rc, "Say with --input where to start from")
        for place in ("gone", "names"):
            (self.d / "names/barcode08").mkdir(parents=True, exist_ok=True)
            self.same(self.start(out, "cli", "--start-at", "6", input_dir=str(self.d / place)), out)

    def test_a_wrong_start_changes_nothing(self):
        out, empty = self.copy("run", without=FOLDERS[5:]), self.d / "empty"
        empty.mkdir()
        with self.untouched(out):
            for words in ((), ("--input", out)):
                self.refused(self.start(out, "cli", "--start-at", "9", *words),
                             "a run folder without 07_map. Start at step 6.")
            self.refused(self.start(out, "cli", "--start-at", "7", "--input", empty), "nothing for step 7")
            rc = self.start(out, "cli", "--start-at", "7", "--input", self.good / "07_map")
            self.refused(rc, "is not the folder of step 6")
        self.assertEqual([p.name for p in out.iterdir() if p.is_symlink()], [])
        self.same(self.start(out, "cli", "--start-at", "6"), out)
        ref = ("--ref", self.cfg["ref"])
        for i, (name, words) in enumerate((
                            ("concat", ()), ("trim", ()), ("demux", ("--rpi-fasta", self.cfg["rpi_fasta"])),
                            ("filter", ref), ("umi", ()), ("consensus", ()), ("extract", ()), ("map", ref),
                            ("variants", ref), ("correct", (*ref, "--var", self.cfg["ref"])), ("export", ()),
                            ("count", ("--regions", self.cfg["regions"])), ("flag-bins", ()))):
            with self.subTest(name=name):
                folder = (empty, self.d / "misspelled")[i % 2]
                self.refused(self.command(name, "--input", folder, "--outdir", self.d / "new", *words), "ERROR")
                self.assertFalse(list((self.d / "new").glob("*/*")))

    @parts(2)
    def test_the_single_commands(self):
        """One after the other they give what `run` gives, also with the filter in between."""
        out, ref = self.d / "run", ("--ref", self.cfg["ref"])
        for name, source, *words in () if self.part((0, 1))[0] else (
            ("concat", self.cfg["input_dir"]), ("trim", "01_concat"),
            ("demux", "02_trim", "--rpi-fasta", self.cfg["rpi_fasta"]), ("filter", "03_demux", *ref),
            ("umi", "filter"), ("consensus", "04_umi"), ("extract", "05_consensus"),
            ("map", "06_extract", *ref), ("variants", "07_map", *ref), ("correct", "07_map", *ref),
            ("export", "09_correct"), ("count", "", "--regions", self.cfg["regions"]), ("flag-bins", ""),
        ):
            words = ("--input", out / source, *words) + (() if name == "flag-bins" else ("--outdir", out))
            self.assertEqual(self.command(name, *words), 0, f"{name} {self.log}")
        if 0 in self.part((0, 1)):
            self.same(0, out)
        if 1 not in self.part((0, 1)):
            return
        filtered = self.d / "filtered"
        self.same(self.start(filtered, "cli", "--prefilter"), filtered)
        self.assertTrue((filtered / "filter" / f"{ONE}.fastq").exists())
        for folder in ("filter", "04_umi"):
            self.same(self.start(filtered, "cli", "--start-at", "9"), filtered)
            shutil.rmtree(filtered / folder)
        self.same(self.start(filtered, "cli", "--start-at", "9"), filtered)
        self.same(self.start(filtered, "snake"), filtered)  # it knows no filter: bins of all reads

    def test_the_config_file_of_a_single_command(self):
        words, new = ("umi", "--input", self.good / "03_demux", "--outdir", self.d / "umi"), self.d / "flags"
        self.refused(self.command(*words, umi_method="umic-seq"), "--probe is required")
        self.refused(self.command(*words, umi_method="longread_umi"), "unknown umi_method")
        words = ("flag-bins", "--input", self.good, "--outdir", new)
        for more, marked in (((), True), (("--no-low-reads",), False)):
            self.assertEqual(self.command(*words, *more, flag_low_reads=True), 0, self.log)
            self.assertEqual("low_reads" in (new / "12_flags/bin_flags_summary.tsv").read_text(), marked)

    def test_tables_in_a_folder_of_their_own(self):
        """Tables of two runs in one folder are refused."""
        other, new = self.other_run(), self.d / "new"
        def make(name, run):
            source = run / ("09_correct" if name == "export" else "")
            words = ("--regions", self.cfg["regions"]) if name == "count" else ()
            return self.command(name, "--input", source, "--outdir", new, *words)
        for name in ("export", "count", "flag-bins"):
            self.assertEqual(make(name, self.good), 0, self.log)
        self.same(0, new)
        for prepare in (lambda: None, (new / "07_map").mkdir, lambda: shutil.rmtree(new / "11_count")):
            prepare()
            for name in ("export", "count", "flag-bins"):
                with self.subTest(name=name), self.untouched(new):
                    self.refused(make(name, other), FRESH)

    def test_a_space_in_the_path(self):
        """Steps 04 and 08 cannot work there and say so. The others can."""
        run, ref = self.copy("my run"), ("--ref", self.cfg["ref"])
        for name, source, *words in (
            ("umi", "03_demux"), ("extract", "05_consensus"), ("map", "06_extract", *ref),
            ("variants", "07_map", *ref), ("correct", "07_map", *ref), ("export", "09_correct"),
            ("count", "", "--regions", self.cfg["regions"]), ("flag-bins", ""),
        ):
            with self.subTest(name=name), self.untouched(run):
                new = self.d / f"my {name}"
                rc = self.command(name, "--input", run / source, "--outdir", new, *words)
                if name in ("umi", "variants"):
                    self.refused(rc, "must not have a space")
                    continue
                self.assertEqual(rc, 0, self.log)
                for table, text in self.tables(new).items():
                    self.assertEqual(text, self.want[table], table)

    def test_tools_that_only_look(self):
        """Candidate introns and gene regions from the mapped reads."""
        kept, bed = self.d / "kept.bed", self.d / "out" / f"{ONE.replace('/', '_')}_candidate_introns.bed"
        name = Path(self.cfg["regions"]).read_text().split("\t")[1]
        (self.d / "a.gff").write_text(f"{name}\tx\tgene\t1\t700\t.\t+\t.\tID=g;Name=g\n")
        out = self.copy()
        introns = ("discover-introns", "--input", out / "07_map", "--outdir", bed.parent)
        regions = ("regions", "--gff", self.d / "a.gff", "--discover-from", out, "--output", self.d / "found.tsv")
        for how in ("symlink", "link"):  # the file of another run is not written through
            shutil.rmtree(bed.parent, ignore_errors=True)
            bed.parent.mkdir()
            kept.write_text("another run\n")
            getattr(os, how)(kept, bed)
            self.assertEqual(self.command(*introns), 0, self.log)
            self.assertEqual(kept.read_text(), "another run\n")
            self.assertNotEqual(bed.read_text(), "another run\n")
        self.assertEqual(self.command(*regions), 0, self.log)
        self.shorten(self.one(out, INPUTS["8"]))
        self.refused(self.command(*regions), "was changed")
        self.unfinished(out, "05_consensus", TWO)
        self.refused(self.command(*introns), "step 5 was not finished")
        rc = self.command("regions", "--coordinates", "geneA:chr1:10-500", "--output", "/dev/stdout")
        self.assertEqual(rc, 0, self.log)
        self.assertIn("\ngeneA\tchr1\t10\t500", self.text)


class Refused(Run):
    """5. Everything else."""

    @parts(3)
    def test_a_result_that_was_changed(self):
        """By hand, or cut short by a full disk. The advice leads to the end."""
        for step, name in self.part(INPUTS.items()):
            with self.subTest(step=step):
                out = self.copy(f"run{step}", without=FOLDERS[int(step) - 1:])
                path = self.one(out, name)
                self.shorten(path)
                with self.untouched(out):
                    rc = self.start(out, "cli", "--start-at", step)
                    self.refused(rc, path.parts[-1] if step != "5" else "UMIclusterfull")
                    before = "8" if step == "9" else str(int(step) - 1)
                    self.assertIn(f"Start again at step {before}", self.text)
                    self.refused(self.start(out, "snake"), "Delete ") if step != "5" else None
                self.same(self.start(out, "cli", "--start-at", before if before != "1" else "1"), out)

    def test_the_tables(self):
        """Changed or deleted ones, in a finished run."""
        for name in ("10_csv/barcode01_barcode01_RPI_1.csv", "11_count/gene_counts_all.tsv",
                     "11_count/isoform_discovery.tsv", "12_flags/carryover_check.tsv"):
            with self.subTest(name=name):
                out = self.copy(name.replace("/", "_"))
                self.shorten(out / name)
                with self.untouched(out):
                    self.refused(self.start(out, "snake"), name, "Delete ")
                self.same(self.start(out, "cli", "--start-at", "10"), out)
                (out / name).unlink()
                self.same(self.start(out, "cli", "--start-at", "10"), out)
                shutil.rmtree(out / name.split("/")[0])
                self.same(self.start(out, "snake"), out)

    def test_the_copy_of_the_reference(self):
        """Snakemake maps to a copy that has its checksum in its name."""
        out = self.copy()
        self.shorten(self.one(out, "reference/*.fa"))
        with self.untouched(out):
            self.refused(self.start(out, "snake"), "was changed. Delete the folder")
        shutil.rmtree(out / "reference")
        self.same(self.start(out, "snake"), out)

    @parts(3)
    def test_an_unfinished_step(self):
        """Every reader names the first step to repeat. Snakemake repeats it."""
        ref, new = ("--ref", self.cfg["ref"]), self.d / "new"
        for step, unit in self.part((*((i, BC) for i in (1, 2, 3)), *((i, TWO) for i in (4, 5, 6, 7, 8)),
                                     (9, "all"))):
            with self.subTest(step=step):
                out = self.copy(f"run{step}")
                self.unfinished(out, FOLDERS[step - 1], unit)
                with self.untouched(out):
                    for name, last, *words in (
                        ("export", 9), ("count", 9, "--regions", self.cfg["regions"]), ("flag-bins", 9),
                        ("map", 6, *ref), ("filter", 3, *ref),
                    ):
                        if last < step:
                            continue
                        source = out if name in ("count", "flag-bins") else out / FOLDERS[last - 1]
                        rc = self.command(name, "--input", source, "--outdir", new, *words)
                        self.refused(rc, f"step {step} was not finished", f"Start again at step {step},")
                    self.refused(self.start(out, "cli", "--start-at", "10"), f"Start again at step {step},")
                self.assertFalse(list(new.glob("*/*")))
                self.same(self.start(out, "snake" if step % 2 else "cli"), out)

    @parts(2)
    def test_a_sample_that_is_gone(self):
        """Tables are made of all samples that are there: none may be left out in silence."""
        for step in self.part(range(3, 10)):
            with self.subTest(step=step):
                out = self.copy(f"run{step}", without=FOLDERS[step:])
                gone = out / FOLDERS[step - 1] / TWO
                shutil.rmtree(gone) if step > 3 else gone.with_suffix(".fastq").unlink()
                with self.untouched(out):
                    rc = self.start(out, "cli", "--start-at", str(min(step + 1, 10)))
                    self.refused(rc, "barcode01_RPI_2", "Start again at step")
                if step not in (4, 8):
                    self.assertIn(f"step {step}", self.text)
                self.same(self.start(out, "cli"), out)

    def test_a_barcode_or_sample_that_is_not_in_the_run(self):
        """It would stay in every table."""
        prefixed, names = self.d / "P", self.d / "names"
        self.assertEqual(self.start(prefixed, "cli", concat_prefix="P"), 0, self.log)
        (names / "barcode02").mkdir(parents=True)
        shutil.copy(self.base / f"in/{BC}/a.fastq.gz", names / "barcode02")
        for how in ("cli", "snake"):
            with self.untouched(prefixed), self.subTest(how=how):
                self.refused(self.start(prefixed, how), f"P_{BC}", FRESH)
            out = self.copy(how)
            with self.untouched(out):
                self.refused(self.start(out, how, input_dir=str(names)), BC, FRESH)
        self.same(self.start(prefixed, "snake", concat_prefix="P"), prefixed,
                  {n.replace(f"/{BC}", f"/P_{BC}").replace(f"_{BC}", f"_P_{BC}")
                   if "/barcode" in n else n: t for n, t in self.tables(prefixed).items()})

    def test_reads_put_among_those_of_step_03(self):
        for how, words in (("cli", ("--start-at", "4")), ("snake", ())):
            with self.subTest(how=how):
                out = self.copy(how, without=FOLDERS[3:])
                empty, mine = (out / f"03_demux/{BC}/{BC}_{s}.fastq" for s in ("RPI_9", "mine"))
                self.assertEqual(empty.read_text(), "")  # an RPI that is not in the library
                for path, said in ((empty, "was changed"), (mine, "Take it away")):
                    shutil.copy(out / f"03_demux/{ONE}.fastq", path)
                    with self.untouched(out):
                        self.refused(self.start(out, how, *words), path.name, said)
                    empty.write_text("")
                mine.unlink()
                self.same(self.start(out, how, *words), out)

    def test_bins_exchanged_or_with_odd_names(self):
        """Two bins of one sample under each other's name, names with a space or a semicolon."""
        for how in ("cli", "snake"):
            out = self.copy(how, without=FOLDERS[4:])
            one, two = (self.one(out, f"04_umi/{ONE}/UMIclusterfull/*/umi{i}bins.fastq") for i in (1, 2))
            stats, texts = [p.stat() for p in (one, two)], [p.read_bytes() for p in (one, two)]
            for path, text, stat in zip((two, one), texts, stats, strict=True):
                path.write_bytes(text)
                os.utime(path, ns=(stat.st_atime_ns, stat.st_mtime_ns))
            words = ("--start-at", "5") if how == "cli" else ()
            with self.subTest(how=how):
                rc = self.start(out, how, *words)
                self.refused(rc, "UMIclusterfull", "Start again at step 4")
                self.assertFalse(list(out.glob(f"05_consensus/{ONE}/*")))
        plain = self.d / "plain/04_umi"
        shutil.copytree(self.good / "04_umi", plain)
        path = self.one(plain, f"{ONE}/UMIclusterfull/*/umi1bins.fastq")
        for name in ("umi 1bins.fastq", "umi;1bins.fastq"):
            path = path.rename(path.with_name(name))
            with self.subTest(name=name):
                rc = self.command("consensus", "--input", plain, "--outdir", self.d / "new",
                                  env={"L3RSEQ_UNCHECKED_INPUT": "1"})
                self.refused(rc, "umi")

    @parts(2)
    def test_results_of_two_runs(self):
        """Folders of another run, with and without its records, in the place of those of this one."""
        other = self.other_run()
        for step in self.part((3, 4, 5, 6, 7, 9)):
            for known in (True, False):
                for gone in ((), FOLDERS[:step - 1]):
                    with self.subTest(step=step, known=known, gone=len(gone)):
                        out = self.copy(f"mix{step}{known}{len(gone)}", without=(*gone, FOLDERS[step - 1]))
                        shutil.copytree(other / FOLDERS[step - 1], out / FOLDERS[step - 1])
                        if known:
                            shutil.rmtree(out / ".l3rseq" / FOLDERS[step - 1])
                            shutil.copytree(other / ".l3rseq" / FOLDERS[step - 1], out / ".l3rseq" / FOLDERS[step - 1])
                        with self.untouched(out):
                            rc = self.start(out, "cli", "--start-at", "10")
                            if rc == 0:  # the tables of this run are finished and stay
                                self.same(rc, out)
                            shutil.rmtree(self.d / "new", ignore_errors=True)
                            rc = self.start(self.d / "new", "cli", "--start-at", str(step + 1), "--input", out)
                            self.refused(rc, FRESH)

    def test_one_sample_of_another_run(self):
        """After the reads were deleted nothing but the records tells it; unrecorded reads."""
        other = self.other_run()
        for known in (True, False):
            out = self.copy(f"mix{known}", without=FOLDERS[:3])
            for folder in FOLDERS[3:8]:
                for place in (folder, f".l3rseq/{folder}") if known else (folder,):
                    for path in list((out / place / BC).glob("barcode01_RPI_1*")):
                        shutil.rmtree(path) if path.is_dir() else path.unlink()
                    for path in (other / place / BC).glob("barcode01_RPI_1*"):
                        target = out / place / BC / path.name
                        shutil.copytree(path, target) if path.is_dir() else shutil.copy2(path, target)
            for how, words in (("cli", ("--start-at", "9")), ("cli", ("--start-at", "5")), ("snake", ())):
                shutil.rmtree(out / "09_correct", ignore_errors=True)
                with self.subTest(known=known, how=how, words=words), self.untouched(out):
                    self.refused(self.start(out, how, *words))
        reads = Path(shutil.copytree(other / "03_demux", self.d / "elsewhere"))
        for how, words in (("cli", ("--start-at", "10")), ("snake", ())):
            for known in (True, False):
                for put in (shutil.copytree, os.symlink):
                    out = self.copy(f"reads_{how}{known}{put.__name__}", without=("03_demux", "10_csv"))
                    for folder in () if known else FOLDERS[:3]:
                        shutil.rmtree(out / folder, ignore_errors=True)
                        shutil.rmtree(out / ".l3rseq" / folder)
                    put(reads, out / "03_demux")
                    with self.subTest(how=how, known=known, put=put.__name__), self.untouched(out):
                        self.refused(self.start(out, how, *words), "03_demux")
        out = self.copy("reads")  # a single command with reads from elsewhere
        with self.untouched(out):
            self.refused(self.command("umi", "--input", reads, "--outdir", out), FRESH)

    def test_a_damaged_record(self):
        for text in ("", "[]", "{}", '{"format": 99}'):
            with self.subTest(text=text):
                out = self.copy(f"run{text[:2]}")
                self.one(out, ".l3rseq/11_count/all.*.json").write_text(text)
                with self.untouched(out):
                    self.refused(self.start(out, "snake"), "cannot be read", FRESH)
                    self.refused(self.start(out, "cli", "--start-at", "10"), "cannot be read", FRESH)

    def test_files_of_the_user(self):
        """Notes, notebooks and own tables stay, and are in nobody's way."""
        out = self.copy()
        for folder in FOLDERS[2:9]:
            (out / folder / BC / ".ipynb_checkpoints").mkdir()
            (out / folder / ".ipynb_checkpoints/x").mkdir(parents=True)
        mine = [out / name for name in ("10_csv/all_samples.csv", "11_count/all_gene_counts.tsv", "notes.txt",
                                        "10_csv/barcode01_barcode01_RPI_1_filtered.csv", "12_flags/mine.tsv")]
        for path in mine:
            path.write_text("mine\n")
        for how, words in (("snake", ()), ("cli", ()), ("cli", ("--start-at", "4"))):
            self.assertEqual(self.start(out, how, *words), 0, self.log)
        self.assertEqual(self.start(out, "snake", umi_size_thresh=5), 0, self.log)  # all is made again
        self.assertEqual({path.read_text() for path in mine}, {"mine\n"})

    def test_an_input_that_changes_meanwhile(self):
        """The record names what was read: the files must be the same after the work."""
        ref = Path(shutil.copy(self.cfg["ref"], self.d / "ref.fa"))
        name = {"1": f"{BC}/a.fastq.gz"} | {k: v.split("/", 1)[1] for k, v in INPUTS.items()}
        for step, command, program, words in (
            ("1", "concat", "cat", ()), ("2", "trim", "cutadapt", ()),
            ("3", "demux", "cutadapt", ("--rpi-fasta", self.cfg["rpi_fasta"])),
            ("4", "filter", "minimap2", ("--ref", ref)), ("4", "umi", "vsearch", ()),
            ("6", "extract", "cutadapt", ()), ("7", "map", "minimap2", ("--ref", ref)),
            ("8", "variants", "lofreq", ("--ref", ref)),
        ):
            for what in ("input", "reference") if "--ref" in words else ("input",):
                with self.subTest(command=command, what=what):
                    source, out = self.d / f"in_{command}_{what}", self.d / f"out_{command}_{what}"
                    shutil.copytree(self.base / "in" if step == "1" else self.good / FOLDERS[int(step) - 2], source)
                    file = ref if what == "reference" else self.one(source, name[step])
                    env = {"CHANGES": str(file), f"BASH_FUNC_{program}%%": CHANGES % program,
                           "L3RSEQ_UNCHECKED_INPUT": "1"}
                    text = file.read_bytes()
                    rc = self.command(command, "--input", source, "--outdir", out, *words, env=env)
                    said = file.name
                    if what == "reference":
                        said = "prefilter_ref" if command == "filter" else "reference"
                    self.refused(rc, f"{said} was changed while")
                    self.assertEqual([p.name for p in out.glob(".l3rseq/*/**/*.json")
                                      if "RPI_2" not in p.name], [])
                    file.write_bytes(text)
                    del env[f"BASH_FUNC_{program}%%"]
                    rc = self.command(command, "--input", source, "--outdir", out, *words, env=env)
                    self.assertEqual(rc, 0, self.log)

    def test_no_command_writes_through_a_link(self):
        """Results may be replaced, links are not followed: they lead into another run."""
        ref, rpi = ("--ref", self.cfg["ref"]), ("--rpi-fasta", self.cfg["rpi_fasta"])
        regions, number = ("--regions", self.cfg["regions"]), 0
        for name, source, stage, places, *words in (
            ("concat", self.cfg["input_dir"], "01_concat", ("", f"{BC}.fastq.gz")),
            ("concat", self.cfg["input_dir"], ".", ("pipeline_summary.tsv", ".l3rseq")),
            ("trim", "01_concat", ".", ("pipeline_summary.tsv",)), ("trim", "01_concat", "02_trim", ("", BC)),
            ("demux", "02_trim", "03_demux", ("", BC, f"{ONE}.fastq"), *rpi),
            ("filter", "03_demux", "filter", ("", BC, f"{ONE}.fastq"), *ref),
            ("umi", "03_demux", "04_umi", ("", BC, ONE)), ("consensus", "04_umi", "05_consensus", ("", BC, ONE)),
            ("extract", "05_consensus", "06_extract", ("", BC, ONE)), ("map", "06_extract", "07_map", ("", BC, ONE), *ref),
            ("variants", "07_map", "08_variants", ("", BC, ONE), *ref),
            ("correct", "07_map", "09_correct", ("", BC, ONE), *ref),
            ("export", "09_correct", "10_csv", ("", f"{ONE.replace('/', '_')}.csv")),
            ("count", "", "11_count", ("", "coverage"), *regions), ("flag-bins", "", "12_flags", ("", "bin_flags.tsv")),
        ):
            for inside in places:
                with self.subTest(name=name, inside=inside):
                    number += 1
                    far, link = self.d / f"far{number}/x", self.d / f"out{number}" / stage / inside
                    far.mkdir(parents=True)
                    (far / "keep.txt").write_text("of another run\n")
                    if Path(inside).suffix in (".gz", ".tsv", ".fastq", ".csv"):
                        far = far / "keep.txt"
                    link.parent.mkdir(parents=True, exist_ok=True)
                    link.symlink_to(far)
                    with self.untouched(self.d / f"far{number}"):
                        rc = self.command(name, "--input", self.good / source, "--outdir", self.d / f"out{number}", *words)
                        if rc:
                            self.refused(rc, "link" if link.is_dir() else "without a record", FRESH)

    @parts(2)
    def test_one_command_at_a_time(self):
        """A step at work would read half of the old and half of the new files."""
        for how, program in self.part((("cli", "cutadapt"), ("snake", "vsearch"))):
            with self.subTest(at_work=how):
                out, link = self.d / how, self.d / f"link_{how}"
                more = ("--cores", "1") if how == "snake" else ()  # only the job that waits
                started, place = self.at_work(self.words(out, how, *more), program)
                link.symlink_to(out)
                with self.untouched(out):
                    for folder in (out, link):
                        words = ("--input", self.good / "01_concat", "--outdir", folder)
                        self.refused(self.command("trim", *words), "another L3Rseq command is at work")
                    self.refused(self.start(out, "cli"), "another L3Rseq command is at work")
                    # another working folder: Snakemake's own lock does not see it
                    words = self.words(out, "snake", work=self.d / f"elsewhere_{how}")
                    self.refused(self.call(words), "another L3Rseq command is at work")
                (place / "go").touch()
                self.same(started.wait(), out)

    def test_every_command_keeps_out(self):
        """Started together, because each of them waits for a while."""
        out, ref, calls = self.d / "run", ("--ref", self.cfg["ref"]), {}
        started, place = self.at_work(self.words(out, "cli"), "cutadapt")
        for name, source, *words in (
            ("concat", self.cfg["input_dir"]), ("trim", "01_concat"),
            ("demux", "02_trim", "--rpi-fasta", self.cfg["rpi_fasta"]), ("filter", "03_demux", *ref),
            ("umi", "03_demux"), ("consensus", "04_umi"), ("extract", "05_consensus"),
            ("map", "06_extract", *ref), ("variants", "07_map", *ref), ("correct", "07_map", *ref),
            ("export", "09_correct"), ("count", "", "--regions", self.cfg["regions"]), ("flag-bins", ""),
        ):
            words = ("--input", self.good / source, "--outdir", out, *words)
            calls[name] = subprocess.Popen([TREE / "L3Rseq", name, *words], cwd=TREE, text=True,
                                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        for name, call in calls.items():
            with self.subTest(name=name):
                self.assertIn("another L3Rseq command is at work", call.communicate()[0])
                self.assertNotEqual(call.returncode, 0)
        (place / "go").touch()
        self.same(started.wait(), out)

    def test_the_next_command_waits_for_a_short_time(self):
        out = self.copy(without=("10_csv", "11_count", "12_flags"))
        started, place = self.at_work(self.words(out, "cli", "--start-at", "10"), "python3", "*export_csv*")
        subprocess.Popen(["bash", "-c", f"sleep 3; touch '{place}/go'"])
        self.same(self.start(out, "cli", "--start-at", "10"), out)
        self.assertEqual(started.wait(), 0)


def side_by_side(jobs, words):
    """Each test in a process of its own, long ones in several; all with the same good run."""
    tests = {f"{c.__name__}.{m}": getattr(getattr(c, m), "parts", 1)
             for c in (Fresh, Again, Changed, Late, Refused)
             for m in unittest.TestLoader().getTestCaseNames(c)}
    todo = [(name, f"{i}/{n}") for name, n in sorted(tests.items(), key=lambda t: -t[1])
            for i in range(n) if not words or any(w in name for w in words)]
    with tempfile.TemporaryDirectory() as base:
        def run(what):
            begin, (name, part) = time.time(), what
            done = subprocess.run([sys.executable, __file__, name], text=True, capture_output=True,
                                  env=dict(os.environ, L3R_TEST_BASE=base, L3R_TEST_PART=part))
            result = "FAIL" if done.returncode else "ok"
            print(f"{result:4} {time.time() - begin:4.0f} s  {name} {part}", flush=True)
            if not done.returncode:
                return ""
            return done.stderr or f"{name} {part}: status {done.returncode}"  # killed: no message

        Run.base = Path(base)
        Run.make_base()
        with ThreadPoolExecutor(jobs) as pool:
            failed = [text for text in pool.map(run, todo) if text]
    print(*failed, f"{len({n for n, _ in todo})} tests, {len(failed)} failed", sep="\n")
    return bool(failed)


if __name__ == "__main__":
    if sys.argv[1:2] == ["-j"]:
        sys.exit(side_by_side(int(sys.argv[2]), sys.argv[3:]))
    unittest.main(verbosity=2)
