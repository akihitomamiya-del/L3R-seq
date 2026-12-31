"""What each step read and wrote: one record for each result.

A run folder holds one run: one set of raw reads, one configuration, one version of the
pipeline. Every step leaves a record of each finished result in the hidden folder ``.l3rseq``
of the run::

    .l3rseq/<folder of the step>/<unit>.<key>.json

The unit is a barcode (steps 01 to 03 and the filter), a sample ``<barcode>/<sample>`` (steps 04
to 08 and 10) or ``all`` (steps 09, 11 and 12). The key is a checksum of the settings and code of
all steps up to this one, so with any other setting Snakemake finds no result. A record holds

* ``chain``: an entry for each step up to this one, with its settings, the identity of its code
  and checksums of the files that its settings name (reference, primers, lists). For what came
  from outside, ``<unit> from <step before> for <step>`` with its checksum, and for each barcode
  ``<barcode> from``: the first step that was not made in this run (``raw``: all were);
* ``read`` and ``wrote``: the files that the step took from the steps before, and those that
  later steps or the user take from it, each with checksum, size, times and inode.

:func:`begin` is called before the first change of a step, :func:`finish` when a result is
complete. In between a file ``<unit>.unfinished`` says that the step is at work. ``begin`` goes on
only with finished and unchanged results of one run; everything else is refused with a sentence
on what to do. It also tells which results are there already, so that the same command again
continues an interrupted run. :func:`check_run` compares the finished steps of a run with each
other: for ``begin``, and for Snakemake before it makes its plan.

Only the standard library is used: the step scripts call this file with the ``python3`` of their
own environments.
"""

from __future__ import annotations

import fcntl
import functools
import hashlib
import json
import os
import re
import shutil
import sys
import tempfile
import time
from collections.abc import Container, Iterable, Iterator, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from dataclasses import dataclass, field
from fnmatch import fnmatchcase
from itertools import islice
from pathlib import Path
from typing import Any, TextIO

FORMAT = 1
NAME = ".l3rseq"
UNFINISHED = ".unfinished"
ONLY = "L3RSEQ_ONLY"  # one barcode or sample, or "all": a job of Snakemake
KEY = "L3RSEQ_KEY"  # (with ONLY) the key for the name of the record
MAKES = "L3RSEQ_STEPS"  # the steps that this command makes, separated by spaces
LINK = "L3RSEQ_LINK"  # 1: link the steps before the first one into the output folder
UNCHECKED = "L3RSEQ_UNCHECKED_INPUT"  # 1: use results without a record or of another version
MIN_READS = 10  # a sample with fewer reads is left out from step 04 on
ROOT = Path(__file__).resolve().parents[2]
FRESH = "Use a fresh output folder."

State = list[Any]  # checksum, size, time of the content, time of the last change, inode
Chain = dict[str, Any]
Record = dict[str, Any]


class RecordError(ValueError):
    """A result that must not be used, or not be replaced."""


@dataclass(frozen=True)
class Step:
    """A step. In the names of files: ``{b}`` barcode, ``{s}`` sample, ``?`` need not be there."""

    folder: str
    unit: str
    reads: Mapping[str, tuple[str, ...]]  # step before -> its files that this one uses
    writes: tuple[str, ...]  # the main result first
    settings: tuple[str, ...] = ()  # keys of config.yaml
    code: tuple[str, ...] = ()  # the files whose change makes a result obsolete
    own_folder: bool = True  # each unit has a folder, which is emptied before the work


_SAMPLE = "{b}/{s}"
_FILE = "{b}/{s}/{s}_"
_UMI = "longread_umi_L3Rseq/scripts/"
STEPS: dict[str, Step] = {
    "01": Step(
        "01_concat", "{b}", {"raw": ("{b}/*fastq.gz",)}, ("{b}.fastq.gz",),
        code=("scripts/01_concat.sh",), own_folder=False,
    ),
    "02": Step(
        "02_trim", "{b}", {"01": ("{b}.fastq.gz",)}, ("{b}/{b}_trim3.fastq.gz",),
        ("adapter_fwd", "adapter_rev", "adapter_trim3", "error_rate"), ("scripts/02_trim.sh",),
    ),
    "03": Step(
        "03_demux", "{b}", {"02": ("{b}/{b}_trim3.fastq.gz",)}, ("{b}/*.fastq",),
        ("rpi_fasta", "demux_error_rate", "demux_min_overlap", "demux_drop_ambiguous"),
        ("scripts/03_demultiplex.sh",),
    ),
    "filter": Step(
        "filter", "{b}", {"03": ("{b}/*.fastq?",)}, ("{b}/*.fastq?",),
        ("prefilter_ref", "prefilter_preset"), ("scripts/filter.sh",),
    ),
    "04": Step(
        "04_umi", _SAMPLE, {"03": ("{b}/{s}.fastq",), "filter": ("{b}/{s}.fastq",)},
        (
            f"{_SAMPLE}/UMIclusterfull",
            f"{_SAMPLE}/read_binning/umi_bin_size_dist.tsv?",
            f"{_SAMPLE}/umi_ref/umi_ref.fa?",
        ),
        (
            "umi_method", "umi_len", "umi_size_thresh", "umi_flank5", "umi_flank3",
            "umi_flank_errors", "umi_join_ratio", "umi_join_length_tol", "umi_probe", "umi_loc",
            "umi_min_probe_score", "umi_aln_thresh", "umi_cluster_steps", "umi_sample_size",
        ),
        (
            "scripts/04_umi.sh", _UMI + "umi_binning_single.sh", _UMI + "umi_write_bins.py",
            _UMI + "dependencies.sh", "UMIC-seq_L3Rseq/UMIC-seq_fastq_v2.py",
        ),
    ),
    "05": Step(
        "05_consensus", _SAMPLE,
        {"04": (f"{_SAMPLE}/UMIclusterfull", f"{_SAMPLE}/read_binning/umi_bin_size_dist.tsv?")},
        (
            f"{_SAMPLE}/consensus*.fa",
            *(f"{_SAMPLE}/{n}?" for n in ("bins_no_consensus.tsv", "runs_set_to_read_median.tsv",
                                          "runs_left_open.tsv", "ends_set_to_reads.tsv")),
        ),
        ("consensus_rounds", "consensus_preset", "consensus_racon_args", "consensus_window",
         "consensus_run_vote"),
        (
            "scripts/05_consensus.sh", "scripts/consensus_manifest.py",
            _UMI + "consensus_racon.sh", _UMI + "dependencies.sh",
            "src/l3rseq/homopolymer_vote.py",
        ),
    ),
    "06": Step(
        "06_extract", _SAMPLE, {"05": (f"{_SAMPLE}/consensus*.fa",)},
        (_FILE + "extracted_trimmed.fa",),
        ("target_fwd", "target_rev", "target_min_overlap", "error_rate"),
        ("scripts/06_extract.sh",),
    ),
    "07": Step(
        "07_map", _SAMPLE, {"06": (_FILE + "extracted_trimmed.fa",)},
        (
            _FILE + "mapped_only.sam", _FILE + "primary.sort.bam", _FILE + "primary.sort.bam.bai",
            _FILE + "mapping_counts.tsv", _FILE + "second_pass.tsv?",
        ),
        ("reference", "map_preset", "map_second_pass"),
        ("scripts/07_map.sh", "src/l3rseq/map_second_pass.py"),
    ),
    "08": Step(
        "08_variants", _SAMPLE,
        # (of another program: all alignments, step 08 takes the primary ones)
        {"07": (f"{_FILE}primary.sort.bam|{_FILE}aligned.sort.bam",)},
        (f"{_SAMPLE}/observed_variants.txt",),
        ("reference", "pattern", "min_af", "lofreq_args", "lofreq_strand_filter"),
        ("scripts/08_variants.sh",),
    ),
    "09": Step(
        "09_correct", "all",
        {"07": (_FILE + "mapped_only.sam",), "08": (f"{_SAMPLE}/observed_variants.txt",)},
        (
            _FILE + "corrected.sam", _FILE + "corrected.sort.bam", _FILE + "corrected.sort.bam.bai",
            _FILE + "corrected.schema.json",
            *(_FILE + f"chimeric_rightclip.{end}?" for end in ("sam", "sort.bam", "sort.bam.bai")),
            _FILE + "indel_repair.tsv?", _FILE + "restored_ends.tsv?",
            "indel_repair_run_sites.txt?", "restored_ends_run_sites.txt?",
        ),
        (
            "reference", "pattern", "count_pattern", "clip_thresh", "introns",
            "repair_indel_pairs", "keep_chimeric", "restore_clipped_ends", "exclude_conversions",
            "blast_db", "blast_db2", "variants",
        ),
        tuple(f"src/l3rseq/{n}.py" for n in ("tail_correct", "blast", "cigar", "indel_pairs",
                                             "splice", "tags", "variants", "walk")),
    ),
    "10": Step(
        "10_csv", _SAMPLE, {"09": (_FILE + "corrected.sam", _FILE + "corrected.schema.json?")},
        ("{b}_{s}.csv", "{b}_{s}_quality_report.txt"),
        ("count_pattern", "introns", "restore_clipped_ends"),
        ("scripts/10_export_csv.sh", "src/l3rseq/export_csv.py"), own_folder=False,
    ),
    "11": Step(
        "11_count", "all",
        {"09": (_FILE + "corrected.sort.bam", _FILE + "corrected.sort.bam.bai"),
         "07": (_FILE + "primary.sort.bam", _FILE + "primary.sort.bam.bai")},
        ("gene_counts_all.tsv",), ("regions", "housekeeping", "min_frac", "min_mapq"),
        ("scripts/11_count.sh", "src/l3rseq/count.py"), own_folder=False,
    ),
    "12": Step(
        "12_flags", "all",
        {"09": (_FILE + "corrected.sam",), "04": (f"{_SAMPLE}/umi_ref/umi_ref.fa?",)},
        tuple(f"{n}.tsv" for n in ("bin_flags", "bin_flags_summary", "carryover_check",
                                   "library_check")),
        ("flag_low_reads", "low_reads_span", "flag_options"),
        ("src/l3rseq/bin_flags.py", "src/l3rseq/flag_bins.py"), own_folder=False,
    ),
}
ORDER = tuple(STEPS)
#: These hold reads, which may come from the user.
READS = ("raw", "01", "02", "03", "filter")
#: Reads and bins may be deleted when the consensus sequences are there.
SPACE = (*READS, "04")


# ---------------------------------------------------------------------------
# Files
# ---------------------------------------------------------------------------


def digest(path: str | Path, fasta: bool = False) -> str:
    """SHA-256 of a file.

    ``fasta``: of a reference as sanitize_fasta (07_map.sh) leaves it, without carriage returns and
    with a final newline. The user's file and the cleaned copy are the same.
    """
    h, last = hashlib.sha256(), b"\n"
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            text = block.replace(b"\r", b"") if fasta else block
            h.update(text)
            last = text[-1:] or last
    if fasta and last != b"\n":
        h.update(b"\n")
    return h.hexdigest()


def _hash(value: object) -> str:
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def _tree(folder: str | Path) -> list[str]:
    """All files below a folder (the bins of a sample), sorted. Not hidden ones: Snakemake leaves a
    ``.snakemake_timestamp`` in a folder that is an output of a rule."""
    return sorted(os.path.relpath(os.path.join(root, name), folder)
                  for root, _, names in os.walk(folder) for name in names if name[0] != ".")


def _signature(path: str | Path) -> State:
    """Size, times and inode. While they are the same, so is the content."""
    if os.path.isdir(path):
        files = [[name, *_signature(os.path.join(path, name))] for name in _tree(path)]
        return [len(files), _hash(files)]
    s = os.stat(path)
    return [s.st_size, s.st_mtime_ns, s.st_ctime_ns, s.st_ino]


def state(path: str | Path, known: State | None = None) -> State:
    """Checksum and signature of a file or of a folder of bins.

    ``known``: an earlier state. With the same signature nothing is read again.
    """
    now = _signature(path)
    if known is not None and known[1:] == now:
        return known
    if os.path.isdir(path):
        return [_hash([[n, digest(os.path.join(path, n))] for n in _tree(path)]), *now]
    return [digest(path), *now]


def _states(paths: Iterable[Path], known: Mapping[str, State]) -> dict[str, State]:
    """Of several files at once (hashlib lets other threads run)."""
    names = [str(p) for p in paths]
    workers = max(1, min(8, len(names), len(os.sched_getaffinity(0))))
    with ThreadPoolExecutor(workers) as pool:
        return dict(zip(names, pool.map(state, names, map(known.get, names)), strict=True))


@contextmanager
def replacing(
    path: str | Path, encoding: str = "utf-8", errors: str = "strict"
) -> Iterator[TextIO]:
    """Write a text file that appears under its name only when it is complete.

    The unfinished file has a name nobody else has, in the same folder. With a fixed name
    (``<file>.tmp``) a link left there was written through, into a file of another run.
    """
    path = Path(path)
    handle, name = tempfile.mkstemp(".tmp", f".{path.name}.", path.parent.resolve())
    try:
        with open(handle, "w", encoding=encoding, errors=errors, newline="\n") as out:
            yield out
        mask = os.umask(0)
        os.umask(mask)
        os.chmod(name, 0o666 & ~mask)  # mkstemp gives 0600
        os.replace(name, path)
    except BaseException:
        Path(name).unlink(missing_ok=True)
        raise


def _write(path: Path, record: Record) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with replacing(path) as out:
        out.write(json.dumps(record, sort_keys=True) + "\n")


def _remove(path: Path) -> None:
    """Take a file or folder away. A link is removed, not what it leads to.

    Results are removed and made new, never overwritten: in a run that was copied with
    ``cp -al`` the files are those of the other run, too.
    """
    if path.is_dir() and not path.is_symlink():
        shutil.rmtree(path)
    else:
        path.unlink(missing_ok=True)


def lock(folder: str | Path) -> int | None:
    """Keep other commands out of a run folder, as long as this process runs.

    The launcher ``L3Rseq`` does the same with ``flock`` (``_lock_output``). The lock is on the
    folder itself, so no file is left behind. It ends with the open file that is returned, and
    with those of the programs that were given it. ``None``: a file system without locks.
    """
    os.makedirs(folder, exist_ok=True)
    handle = os.open(folder, os.O_RDONLY)
    try:
        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        os.close(handle)
        raise RecordError(
            f"another L3Rseq command is at work in {folder} (or a program that a stopped one left "
            "behind). Start again when it has ended."
        ) from None
    except OSError:
        os.close(handle)
        return None
    return handle


# ---------------------------------------------------------------------------
# Names of barcodes and samples
# ---------------------------------------------------------------------------


def folders(place: Path) -> list[Path]:
    """The folders in a folder, sorted. Not hidden ones (Jupyter leaves ``.ipynb_checkpoints``).

    A link that leads nowhere is an error, not a library that is left out.
    """
    if not place.is_dir():
        return []
    names = sorted(p for p in place.iterdir() if not p.name.startswith("."))
    for path in names:
        if path.is_symlink() and not path.exists():
            raise RecordError(f"Broken link {path}")
    return [p for p in names if p.is_dir()]


def sample_folders(stage: Path) -> list[Path]:
    """The sample folders ``<barcode>/<sample>`` of a step, sorted."""
    return [sample for barcode in folders(stage) for sample in folders(barcode)]


def visible(folder: Path, pattern: str) -> list[Path]:
    """Files as bash lists them: not ``._x.fastq.gz`` (macOS leaves these on other disks)."""
    return sorted(p for p in folder.glob(pattern) if not p.name.startswith("."))


def unassigned(barcode: str, stem: str) -> bool:
    """Reads without an RPI (see is_unassigned_fastq in lib.sh)."""
    return stem.removeprefix(barcode + "_") in ("unclassified", "unclassified_ambiguous")


def unassigned_folder(name: str) -> bool:
    """Not the folder of a barcode: "unclassified" of MinKNOW, or the results of step 01.

    (The raw reads may lie in the run folder itself.)
    """
    return name in ("unclassified", "01_concat") or name.endswith("_unclassified")


def read_count(path: Path) -> int:
    """The reads of a FASTQ file, counted up to :data:`MIN_READS`."""
    with path.open("rb") as stream:
        return sum(1 for _ in islice(stream, 4 * MIN_READS)) // 4


def samples_in(folder: Path) -> list[str]:
    """The samples ``<barcode>/<sample>`` in the demultiplexed reads of a barcode.

    A panel lists all RPIs, also those that are not in the library: their files are empty or hold
    a few misassigned reads, and no UMI method can form a group from them.
    """
    return [f"{folder.name}/{p.stem}" for p in visible(folder, "*.fastq")
            if not unassigned(folder.name, p.stem) and read_count(p) >= MIN_READS]


_PANEL = re.compile(r"_B[0-9]+([.](?:fasta|fa)(?:[.]gz)?)$")


def panel(fasta: str, barcode: str) -> str:
    """The RPI file of a barcode: ``study_B01.fasta`` stands for ``study_B<nn>.fasta``.

    The number is the one of the barcode, written the same way.
    """
    if not _PANEL.search(fasta):
        return fasta
    number = re.search(r"barcode([0-9]+)$", barcode)
    if number is None:
        raise RecordError(f"Cannot select barcode-specific RPI file for {barcode}")
    chosen = _PANEL.sub(lambda m: f"_B{number[1]}{m[1]}", fasta)
    if not Path(chosen).is_file():
        raise RecordError(f"Missing RPI panel {chosen} for {barcode}")
    return chosen


def _match(text: str, unit: str) -> str:
    """A name of :data:`STEPS` for one unit, for fnmatch and glob."""
    barcode, _, sample = unit.partition("/")
    for mark, value in (("{b}", barcode), ("{s}", sample)):
        text = text.replace(mark, re.sub(r"([*?[])", r"[\1]", value))
    return text


def _files(folder: Path, name: str, unit: str) -> list[Path]:
    """The files that a name of :data:`STEPS` stands for."""
    for choice in name.rstrip("?").split("|"):
        found = visible(folder, _match(choice, unit))
        if "*" in choice and choice.endswith(".fastq"):
            found = [p for p in found if not unassigned(unit, p.stem)]
        if found:
            return found
    if name.endswith("?"):
        return []
    raise RecordError(f"There is no {_match(name, unit)} in {folder}")


def units_in(step: str, folder: Path) -> list[str]:
    """The barcodes or samples of a folder, by the names of the files and folders in it."""
    if step == "01":
        return [p.name.removesuffix(".fastq.gz") for p in visible(folder, "*.fastq.gz")]
    if step == "10":  # <barcode>_<barcode>_<RPI>.csv. A table of the user has no report beside it.
        names = [re.fullmatch(r"(.+)_(\1_.+)_quality_report[.]txt", p.name)
                 for p in visible(folder, "*_quality_report.txt")]
        return [f"{m[1]}/{m[2]}" for m in names if m]
    if step in ("11", "12"):
        return []
    if step == "raw":
        return [p.name for p in folders(folder)
                if not unassigned_folder(p.name) and visible(p, "*fastq.gz")]
    if step in READS:
        return [p.name for p in folders(folder)]
    return [f"{p.parent.name}/{p.name}" for p in sample_folders(folder)]


def made(step: str, folder: Path) -> set[str]:
    """The units whose main result is in a folder."""
    main = STEPS[step].writes[0]
    if "{" not in main:
        return {"all"} if (folder / main).exists() else set()
    units = {unit for unit in units_in(step, folder) if _files(folder, main + "?", unit)}
    return {"all"} if units and STEPS[step].unit == "all" else units


# ---------------------------------------------------------------------------
# What a result was made with
# ---------------------------------------------------------------------------


def _code_text(path: Path) -> bytes:
    """The file without blank lines and without lines that are only a comment.

    A corrected comment must not make hours of consensus calling obsolete.
    """
    lines = (line.rstrip() for line in path.read_bytes().split(b"\n"))
    return b"\n".join(line for line in lines if line and not line.lstrip().startswith(b"#"))


def _packaged(name: str) -> Path:
    """Copy of a file of the two UMI packages in the image: used when the checkout has none."""
    prefix = Path(os.environ.get("CONDA_PREFIX", "/opt/miniforge"))
    base = prefix.parent if prefix.parent.name == "envs" else prefix / "envs"
    env = "UMIC-seq" if name.startswith("UMIC-seq") else "longread_umi"
    return base / env / name.replace("_L3Rseq/", "/")


@functools.cache
def code_id(step: str) -> str:
    """Identity of the code of a step."""
    h = hashlib.sha256()
    for name in STEPS[step].code:
        path = ROOT / name if (ROOT / name).is_file() else _packaged(name)
        h.update(name.encode() + b"\0")
        h.update((_code_text(path) if path.is_file() else b"missing") + b"\0")
    return h.hexdigest()[:16]


def _setting(name: str, value: object) -> str:
    """A setting as it stands in a record. For a file that it names, the checksum.

    One spelling for a value from YAML and from bash (1 and true, 0.2 and .2).
    """
    text = "" if value is None else str(value).strip()
    if name in ("reference", "prefilter_ref"):
        return digest(text, fasta=True)
    if name in ("blast_db", "blast_db2") and text:
        from l3rseq.blast import BlastError, database_digest

        try:
            return database_digest(text)
        except BlastError as exc:
            raise RecordError(f"{name}: {exc}") from None
    if name == "rpi_fasta" and _PANEL.search(text):  # one file for each barcode
        base = Path(_PANEL.sub(r"_B*\1", text))
        return _hash([[p.name, digest(p)] for p in visible(base.parent, base.name)])
    if name in ("introns", "rpi_fasta", "umi_probe", "exclude_conversions", "variants", "regions"):
        if os.path.isfile(text):
            return digest(text)
        if text and name != "introns":  # (these may be coordinates)
            raise RecordError(f"{name}: {text} is not there, or not a file that can be read twice")
    if name == "pattern":
        text = text.replace(" ", "")
    text = {"true": "1", "false": "0"}.get(text.lower(), text)
    try:
        number = float(text)
    except ValueError:
        return text
    return str(int(number)) if number.is_integer() else repr(number)


#: Settings of step 04 that only one of its methods uses. For the other one they are left empty.
_LONGREAD = ("umi_flank5", "umi_flank3", "umi_flank_errors", "umi_join_ratio",
             "umi_join_length_tol")
_UMIC = ("umi_probe", "umi_loc", "umi_min_probe_score", "umi_aln_thresh", "umi_cluster_steps",
         "umi_sample_size")


def entry(step: str, settings: Mapping[str, object]) -> dict[str, str]:
    """What a step adds to the chain."""
    if wrong := settings.keys() ^ set(STEPS[step].settings):
        raise ValueError(f"settings of step {step}: {sorted(wrong)}")
    if step == "04":
        other = _UMIC if settings["umi_method"] == "longread-umi" else _LONGREAD
        settings = {**settings, **dict.fromkeys(other, "")}
    return {"code": code_id(step), **{name: _setting(name, v) for name, v in settings.items()}}


def _behind(step: str) -> set[str]:
    """A step and all steps that lead to it."""
    return {step}.union(*(_behind(s) for s in STEPS[step].reads if s != "raw"))


def key(step: str, chain: Chain) -> str:
    """The part of the name of a record that changes with the settings of the steps up to it.

    The chain is that of all samples: for reads that were joined or demultiplexed elsewhere the
    first steps are in it only if the run makes them for another barcode.
    """
    return _hash({s: chain[s] for s in _behind(step) if s in chain})[:16]


def fits(plan: Chain, step: str, record: Record) -> bool:
    """Was a result made with the settings of a plan, also those of the steps before it?"""
    return bool(record["key"] == key(step, plan))


# ---------------------------------------------------------------------------
# The records of a folder
# ---------------------------------------------------------------------------


class Stage:
    """The folder of a step and its records. A link leads to the records of its own run."""

    def __init__(self, step: str, folder: str | Path) -> None:
        self.step, self.folder = step, Path(folder).resolve()
        self.run = self.folder.parent
        self.store = self.run / NAME / self.folder.name
        self.records: dict[str, Record] = {}
        self.unfinished: dict[str, Record] = {}
        for path in sorted(self.store.rglob("*")) if step in STEPS else ():
            if path.suffix not in (".json", UNFINISHED):
                continue
            try:
                record = json.loads(path.read_text())
                if record["format"] != FORMAT:
                    raise ValueError
            except FileNotFoundError:
                continue  # another job of Snakemake replaces the result of its sample just now
            except (ValueError, KeyError, TypeError):
                raise RecordError(
                    f"{path} cannot be read, or another version of the pipeline wrote it. {FRESH}"
                ) from None
            record["path"] = path
            group = self.unfinished if path.suffix == UNFINISHED else self.records
            group[record["unit"]] = record

    @property
    def known(self) -> dict[str, Record]:
        return self.records | self.unfinished

    def samples(self) -> list[str]:
        """The samples that the step after this one finds here."""
        found = {s for record in self.known.values() for s in record["samples"]}
        if self.step in READS:
            for barcode in set(units_in(self.step, self.folder)) - self.known.keys():
                found.update(samples_in(self.folder / barcode))  # reads of the user
        elif not self.known:
            found.update(units_in(self.step, self.folder))
        return sorted(found)

    def unit_of(self, unit: str) -> str:
        """The unit of this step that a barcode or sample belongs to."""
        kind = "{b}" if self.step in READS else STEPS[self.step].unit
        return {"{b}": unit.split("/")[0], _SAMPLE: unit}.get(kind, "all")


def record_path(out: str | Path, step: str, unit: str, chain: Chain) -> str:
    """The name of a record, also with ``{barcode}/{rpi}`` of Snakemake for the unit."""
    return f"{out}/{NAME}/{STEPS[step].folder}/{unit}.{key(step, chain)}.json"


def _number(step: str) -> str:
    return "`L3Rseq filter`" if step == "filter" else f"step {int(step)}"


def _again(step: str) -> str:
    return f"Start again at {_number(step)}, or use a fresh output folder."


def _differ(name: str, one: Any, two: Any) -> str:
    """What is not the same in two entries of a chain, for a message."""
    if name not in STEPS:
        return f"other reads or results for {name.split(' from')[0]}"
    texts = []
    for k in sorted(one.keys() | two.keys()):
        a, b = str(one.get(k, "")), str(two.get(k, ""))
        if a != b:
            hidden = k == "code" or len(a) == 64 or len(b) == 64
            texts.append(f"another {k}" if hidden else f"{k} \"{a}\", not \"{b}\"")
    return f"{_number(name)} with {', '.join(texts)}"


def _outside(chain: Chain) -> Chain:
    """The entries for the reads and results that came from outside."""
    return {name: value for name, value in chain.items() if name not in STEPS}


def _compare(chain: Chain, other: Chain) -> str:
    """The first difference between the entries that two chains share. "" for none."""
    for name, value in other.items():
        if name in chain and chain[name] != value:
            return _differ(name, value, chain[name])
    return ""


def _shared(chain: Chain) -> str:
    """Steps 07 to 09 must have been given the same reference, 08 and 09 the same pattern."""
    for name in ("reference", "pattern"):
        given = {s: chain[s][name] for s in ("07", "08", "09") if name in chain.get(s, {})}
        for step, value in given.items():
            first = next(iter(given))
            if value != given[first]:
                return f"{_number(first)} was given another {name} than {_number(step)}"
    return ""


def refuse_space(out: str | Path, steps: Iterable[str]) -> None:
    """Tools of steps 04 and 08 cannot work in such a folder."""
    if {"04", "08"} & set(steps) and re.search(r"\s", str(Path(out).resolve())):
        raise RecordError(f"The output folder must not have a space in its path: '{out}'")


def _refuse_links(out: Path, step: str) -> None:
    """Before the first change: a link leads into another run, or to files of the user."""
    folder = out / STEPS[step].folder
    inside = [p for p in folder.iterdir() if p.is_dir()] if folder.is_dir() else []
    for place in (out / NAME, out / NAME / folder.name, folder, *inside):
        if place.is_symlink():
            raise RecordError(f"Refusing to write through the link {place}. {FRESH}")


# ---------------------------------------------------------------------------
# Do the results of a run belong together?
# ---------------------------------------------------------------------------


def _no_record(folder: Path, unit: str) -> str:
    return (f"{folder} has results without a record ({unit}): another version of the pipeline, "
            f"another program or a change by hand.")


def _check_samples(stage: Stage, before: Mapping[str, Stage]) -> None:
    """Is every barcode and sample of the step before here, and no other?"""
    behind = {name for record in stage.records.values() for name in record["chain"]}
    sources = [before[s] for s in STEPS[stage.step].reads if s in before and s in behind]
    if not sources:
        return
    source = sources[-1]
    if stage.step in READS:
        have, want = set(stage.records), set(source.records)
    else:
        have, want = set(stage.samples()), set(source.samples())
    if want - have:
        raise RecordError(
            f"{_number(stage.step)} has not been run for {min(want - have)}. {_again(stage.step)}")
    if extra := {u for u in have - want if source.unit_of(u) in source.records}:
        raise RecordError(f"{stage.folder} has {min(extra)}, {source.folder} has not. {FRESH}")


def forget(run: Path) -> None:
    """Drop the records of a run whose results were all deleted: the folder is used anew."""
    if not any((run / spec.folder).exists() for spec in STEPS.values()):
        shutil.rmtree(run / NAME, ignore_errors=True)


def check_run(run: Path, until: str) -> None:
    """Every result up to a step must come from those that are there for the steps before it.

    Files with a record are compared by their size here. Those that a step reads are compared by
    their content (:func:`_take`), and so are reads of the user: later steps hold their checksums.
    """
    chain: Chain = {}
    wrote: dict[str, str] = {}  # file -> checksum
    before: dict[str, Stage] = {}
    for step in ORDER[: ORDER.index(until) + 1]:
        stage = Stage(step, run / STEPS[step].folder)
        for unit in stage.unfinished:
            raise RecordError(f"{_number(step)} was not finished for {unit}. {_again(step)}")
        for unit, record in stage.records.items():
            made = f"{stage.folder} ({unit}) was not made from the present"
            if other := _compare(chain, record["chain"]):
                raise RecordError(f"{made} results: {other}. {_again(step)}")
            for name, was in record["read"].items() if step != "01" else ():  # (see check_raw)
                path = stage.run / name
                now = wrote.get(str(path)) or (state(path, was)[0] if path.exists() else was[0])
                if now != was[0]:
                    raise RecordError(f"{made} {name}. {_again(step)}")
            _refuse_strangers(stage, unit)
            for path, was in ((stage.run / n, was) for n, was in record["wrote"].items()):
                if path.is_file() and path.stat().st_size != was[1]:
                    raise RecordError(f"{path} was changed after {_number(step)} had written it. "
                                      f"{_again(step)}")
        _check_samples(stage, before)
        for record in stage.records.values():
            chain = record["chain"] | chain
            wrote |= {str(stage.run / name): was[0] for name, was in record["wrote"].items()}
        if stage.records:
            before[step] = stage


def _refuse_unknown(stage: Stage) -> None:
    """Results without a record are not replaced, and not left beside those of this run."""
    if lost := made(stage.step, stage.folder) - stage.known.keys():
        raise RecordError(f"{_no_record(stage.folder, min(lost))} {FRESH}")


def _check_fits(stage: Stage, chain: Chain, makes: Container[str]) -> None:
    """Results in the run folder must come from the same reads, and those that are not made again
    from the same settings. What a record says about its reads is added to the chain."""
    for unit, record in stage.records.items():
        if other := _compare(chain, _outside(record["chain"])):
            raise RecordError(f"{stage.folder} ({unit}) was made from {other}. {FRESH}")
        chain |= _outside(record["chain"])
        if stage.step in makes or not stage.folder.exists():
            continue
        if other := _compare(chain, record["chain"]):
            raise RecordError(f"{stage.folder} ({unit}) was made after {other}, and is not made "
                              "again. Delete it, or use a fresh output folder.")


def check_plan(run: Path, plan: Chain) -> None:
    """For Snakemake, before it makes its plan: is what it will take as finished there, unchanged?

    By itself it repeats what is missing, was not finished, was made with other settings (the name
    of the record is another one) or is older than the result before it.

    Args:
        run: The run folder.
        plan: The entries of all steps that this run of Snakemake makes.
    """
    chain = dict(plan)
    wrote: dict[Path, tuple[str, int]] = {}  # by finished steps: checksum, time of the record
    for step, spec in STEPS.items():
        _refuse_links(run, step)
        stage = Stage(step, run / spec.folder)
        if step in READS:  # of the user: later results must have been made from them
            given = made(step, stage.folder) - stage.known.keys()
            chain |= {f"{unit} from": step for unit in given}
        else:
            _refuse_unknown(stage)
        _check_fits(stage, chain, plan)
        for unit, record in stage.records.items() if step in plan else ():
            if not fits(plan, step, record):
                continue
            if other := _compare(plan, record["chain"]):
                raise RecordError(f"{stage.folder} ({unit}) was made with {other}. {FRESH}")
            when = record["path"].stat().st_mtime_ns
            for name, was in record["read"].items() if step != "01" else ():  # (see check_raw)
                path = run / name
                now, newer = wrote.get(path, (was[0], 0))
                if path not in wrote and path.exists():
                    now = state(path, was)[0]
                if now != was[0] and newer <= when:
                    raise RecordError(
                        f"{stage.folder} ({unit}) was not made from the present {name}. {FRESH}")
            _check_files(stage, unit, record)
            wrote |= {run / name: (was[0], when) for name, was in record["wrote"].items()}


def _refuse_strangers(stage: Stage, unit: str) -> None:
    """A FASTQ or FASTA file that was put among the results of a step would be left out, or read."""
    own = {stage.run / name for name in stage.records[unit]["wrote"]}
    for name in STEPS[stage.step].writes:
        for path in _files(stage.folder, name + "?", unit) if "*" in name else ():
            if path not in own:
                raise RecordError(f"{path} was not written by {_number(stage.step)} of this run. "
                                  f"Take it away, or use a fresh output folder.")


def _check_files(stage: Stage, unit: str, record: Record, needed: bool = False) -> None:
    """Are the files of a finished result there and unchanged? (Bins: step 05 looks at them.)

    ``needed``: also when all are gone. Else Snakemake makes them again by itself.
    """
    spec = STEPS[stage.step]
    whole = stage.folder / (unit if unit != "all" else "")
    if not spec.own_folder:
        whole = stage.folder / _match(spec.writes[0], unit)
    if not whole.exists() and not needed:
        return
    _refuse_strangers(stage, unit)
    for name, was in record["wrote"].items():
        path = stage.run / name
        if not path.exists():
            if stage.step in SPACE:
                continue
        elif path.is_dir() or state(path, was)[0] == was[0]:
            continue
        raise RecordError(f"{path} was changed or deleted after {_number(stage.step)} had written "
                          f"it. Delete {whole} and start again.")


def refuse_stale(run: Path, first: str, units: Iterable[str]) -> None:
    """No later step may hold a barcode or sample that is not in the run any more.

    Tables are made of all sample folders that are there.
    """
    expected = set(units)
    barcodes = {unit.split("/")[0] for unit in expected}
    for step in ORDER[ORDER.index(first):]:
        folder = run / STEPS[step].folder
        for unit in units_in(step, folder):
            if unit.split("/")[0] not in barcodes or (step not in READS and unit not in expected
                                                      and first not in READS):
                raise RecordError(f"{folder} has {unit}, which is not in this run. {FRESH}")


def check_raw(run: Path, raw: str | Path, prefix: str = "") -> None:
    """Refuse raw reads that are not those of the run. They may have been moved away."""
    for barcode, record in Stage("01", run / STEPS["01"].folder).records.items():
        there = visible(Path(raw) / (barcode.removeprefix(f"{prefix}_") if prefix else barcode),
                        "*fastq.gz")
        was = {Path(name).name: s for name, s in record["read"].items()}
        if there and ([p.name for p in there] != sorted(was)
                      or any(state(p, was[p.name])[0] != was[p.name][0] for p in there)):
            raise RecordError(
                f"The raw reads of {barcode} in {raw} are not those of {run}. {FRESH}")


def flags(line: Sequence[str]) -> dict[str, str]:
    """The settings on a command line of ``L3Rseq run``, by their names in config.yaml."""
    other = {"method": "umi_method", "probe": "umi_probe", "var": "variants"}
    found = {}
    for flag, value in zip(line, (*line[1:], "--"), strict=False):
        if flag.startswith("--"):
            name = flag[2:].replace("-", "_")
            found[other.get(name, name)] = "1" if value.startswith("--") else value
    if "no_target_fwd" in found:
        found["target_fwd"] = ""
    return found


def check_said(sources: Mapping[str, str | Path], said: Mapping[str, str]) -> None:
    """What a late start was given for the steps before it must be what its input was made with.

    Args:
        sources: The steps that the first one reads, and their folders.
        said: Settings of a config file and of the command line, by their names in config.yaml.
    """
    stages = [Stage(step, folder) for step, folder in sources.items()]
    chain: Chain = {}
    for record in (r for stage in stages for r in stage.records.values()):
        chain |= record["chain"]
    said = {"reference" if name == "ref" else name: value for name, value in said.items()}
    for name in ("reference", "rpi_fasta", "umi_probe", "variants"):
        if not said.get(name):
            said.pop(name, None)  # not given
    for name, entries in chain.items():
        for setting in said.keys() & entries.keys() if name in STEPS else ():
            if not entries[setting] and setting.startswith("umi_"):
                continue  # of the other umi_method
            try:
                now = _setting(setting, said[setting])
            except (OSError, RecordError) as exc:  # moved away since: this start does not read it
                print(f"NOTE: {setting} is not compared with that of the results: {exc}",
                      file=sys.stderr)
                del said[setting]
                continue
            if now != entries[setting]:
                other = _differ(name, {setting: entries[setting]}, {setting: now})
                raise RecordError(f"{stages[0].run} has results of {other}. {_again(name)}")
    if "input" in said or not said.get("input_dir"):
        return
    raw, step = Path(said["input_dir"]), stages[0].step
    for place in (raw, raw / STEPS[step].folder):  # not the raw reads, but a run or its results
        if made(step, place) and place.resolve() != stages[0].folder:
            raise RecordError(f"input_dir of the config file and {stages[0].folder} have results "
                              f"of {_number(step)}. Say with --input where to start from.")
    check_raw(stages[0].run, raw, said.get("concat_prefix", ""))


# ---------------------------------------------------------------------------
# Before and after a step
# ---------------------------------------------------------------------------


@dataclass
class _Work:
    """What one unit of a step is made from."""

    chain: Chain = field(default_factory=dict)
    read: dict[str, State] = field(default_factory=dict)
    wrote: dict[str, str] = field(default_factory=dict)  # by the steps before: file -> checksum
    gone: dict[str, str] = field(default_factory=dict)  # deleted since: file -> its step


def _name(path: Path, out: Path) -> str:
    """As it stands in a record: relative inside the run folder, which may be moved."""
    return str(path.relative_to(out) if path.is_relative_to(out) else path)


def _take(work: _Work, step: str, source: Stage, unit: str, name: str, known: Record,
          out: Path) -> None:
    """Add what a step reads of one barcode or sample from the folder of a step before.

    ``name``: the unit without the prefix that step 01 gives it.
    """
    at = source.unit_of(unit)
    names = STEPS[step].reads[source.step]
    if at in source.unfinished:
        raise RecordError(
            f"{_number(source.step)} was not finished for {at}. {_again(source.step)}")
    record = source.records.get(at)
    if record is None:  # it came from outside: known by its content only
        files = [p for n in names for p in _files(source.folder, n, name)]
        if files and source.step not in READS and os.environ.get(UNCHECKED) != "1":
            raise RecordError(
                f"{_no_record(source.folder, unit)} Use the raw reads and a fresh output folder, "
                f"or set {UNCHECKED}=1 to use them as they are.")
        if empty := [p for p in files if p.suffix == ".gz" and p.stat().st_size == 0]:
            raise RecordError(f"Zero-byte gzip input {empty[0]}")
        if not files:
            return
        found = _states(files, {str(out / n): s for n, s in known.get("read", {}).items()})
        content = [[Path(p).name, s[0]] for p, s in found.items()]
        work.chain[f"{unit} from {source.step} for {step}"] = _hash(content)
        work.read |= {_name(Path(p), out): s for p, s in found.items()}
        return
    if other := _compare(work.chain, record["chain"]):
        raise RecordError(
            f"{source.folder} ({at}) is not of the run of the others: {other}. {FRESH}")
    work.chain |= record["chain"]
    for file, was in record["read"].items():
        if work.wrote.get(file, was[0]) != was[0]:
            raise RecordError(f"{source.folder} ({at}) was not made from the present {file}. "
                              f"{_again(source.step)}")
    work.wrote |= {file: was[0] for file, was in record["wrote"].items()}
    for before, made in record["chain"].items():
        older = before in STEPS and made["code"] != code_id(before)
        if older and os.environ.get(UNCHECKED) != "1":
            raise RecordError(
                f"{source.folder} ({at}) was made with another version of {_number(before)}. "
                f"{_again(before)} To use it as it is, set {UNCHECKED}=1.")
    for text in names:
        choices = [f"{source.folder.name}/{_match(c, unit)}" for c in text.rstrip("?").split("|")]
        for file, was in record["wrote"].items():
            if not any(fnmatchcase(file, choice) for choice in choices):
                continue
            path, now = source.run / file, was
            if not path.exists():
                spared = text.endswith("?") and source.step in SPACE
                work.gone[_name(path, out)] = "" if spared else source.step
            elif (now := state(path, was))[0] != was[0]:
                raise RecordError(f"{path} was changed after {_number(source.step)} had written "
                                  f"it. {_again(source.step)}")
            work.read[_name(path, out)] = now


def _finished(record: Record | None, work: _Work, out: Path) -> bool:
    """Is a result there, made in the same way from the same files, and intact?"""
    if record is None or record["chain"] != work.chain:
        return False
    was, now = (sorted([Path(name).name, s[0]] for name, s in read.items())
                for read in (record["read"], work.read))
    if was != now:
        return False
    return all((out / n).exists() and state(out / n, was)[0] == was[0]
               for n, was in record["wrote"].items())


def begin(
    step: str,
    out: str | Path,
    sources: Mapping[str, str | Path],
    settings: Mapping[str, object],
    prefix: str = "",
    products: Sequence[str] = (),
) -> list[str]:
    """Check what a step is about to read and to replace, before its first change.

    Args:
        step: Its number, or "filter".
        out: The run folder.
        sources: The steps that it reads from (see :data:`STEPS`) and their folders. The samples
            are those of the first one.
        settings: All settings of the step.
        prefix: Step 01: put before the names of the barcodes.
        products: The files that it will write, when that depends on the settings (step 11).

    Returns:
        The barcodes or samples to do. The others are finished: same settings, same input, files
        intact. What was there of these is removed.
    """
    spec, out, only = STEPS[step], Path(out).resolve(), os.environ.get(ONLY, "")
    if not only:
        forget(out)
    refuse_space(out, [step])
    own_entry = entry(step, settings)
    _refuse_links(out, step)
    own = Stage(step, out / spec.folder)
    stages = [Stage(name, folder) for name, folder in sources.items()]
    for source in stages:
        others = {other.folder for name, other in STEPS.items() if name != source.step}
        if source.step in STEPS and source.folder.name in others:
            raise RecordError(f"{source.folder} is not the folder of {_number(source.step)}, which "
                              f"{_number(step)} reads")
    in_order = sorted(stages, key=lambda s: ("raw", *ORDER).index(s.step))
    lead = f"{prefix}_" if prefix else ""
    if spec.unit == "{b}":
        found = sorted({*units_in(stages[0].step, stages[0].folder), *stages[0].known})
    else:
        found = stages[0].samples()
    units = [lead + name for name in found if only in ("", "all", lead + name)]
    if not only:
        _tell(step, stages, found)
        for run in {source.run for source in stages if source.records}:
            check_run(run, max((s.step for s in stages if s.run == run), key=ORDER.index))
    if not units:
        raise RecordError(f"There is nothing for {_number(step)} in {stages[0].folder}" + (
            "" if step == "01" else f". {_again(stages[0].step)}"))

    works = {unit if spec.unit != "all" else "all": _Work() for unit in units}
    chain: Chain = {}
    for unit in units:
        at = unit if spec.unit != "all" else "all"
        for source in in_order:
            earlier = own.known.get(at, {})
            _take(works[at], step, source, unit, unit.removeprefix(lead), earlier, out)
        if outside := [s.step for s in in_order if s.unit_of(unit) not in s.records]:
            works[at].chain.setdefault(f"{unit.split('/')[0]} from", outside[-1])
        works[at].chain[step] = own_entry
        if other := _compare(chain, works[at].chain):
            raise RecordError(f"{unit} is not of the run of the others: {other}. {FRESH}")
        chain |= works[at].chain
    if other := _shared(chain):
        raise RecordError(f"{other}. {_again('07')}")
    if not only:
        _check_folder(out, step, chain, units)

    old = {unit: record for unit, record in own.records.items() if unit not in own.unfinished}
    todo = [unit for unit, work in works.items() if not _finished(old.get(unit), work, out)]
    for work in (works[unit] for unit in todo):
        for path, before in work.gone.items():
            if before:
                raise RecordError(
                    f"{out / path} was deleted and is needed again. {_again(before)}")
            del work.read[path]  # this result is made without it
    given = os.environ.get(KEY) if only else None
    if "raw" not in sources:
        _link(out, sources)
    if done := len(works) - len(todo):
        print(f"  {done} of {len(works)} result(s) of {_number(step)} are there already and are "
              "not made again", file=sys.stderr)
    for unit in todo:
        members = units if spec.unit == "all" else [unit] if spec.unit == _SAMPLE else []
        _write(own.store / f"{unit}{UNFINISHED}", {
            "format": FORMAT, "unit": unit, "key": given or key(step, chain),
            "chain": works[unit].chain, "read": works[unit].read, "samples": members,
            "settings": {name: "" if v is None else str(v) for name, v in settings.items()},
            "products": list(products), "wrote": {},
        })
        _clear(own, unit, members, products)
    return todo


def reads_of_user(stage: Stage) -> set[str]:
    """Barcodes whose reads somebody put there. They are taken as they are, and it is said."""
    if found := made(stage.step, stage.folder) - stage.known.keys():
        print(f"NOTE: {stage.folder} has no records of this pipeline for "
              f"{', '.join(sorted(found))}. The reads are taken as they are.", file=sys.stderr)
    return found


def _tell(step: str, stages: Sequence[Stage], found: Sequence[str]) -> None:
    """What the user should know about the reads that are taken, or not."""
    for source in stages:
        if source.step in READS[1:]:
            reads_of_user(source)
    for path in folders(stages[0].folder) if step == "01" else ():
        if path.name in found or path.name == STEPS["01"].folder:
            continue
        why = ("is not the folder of a barcode, left out" if unassigned_folder(path.name)
               else "has no *fastq.gz file, skipped")
        print(f"  WARNING: {path} {why}", file=sys.stderr)
    for path in visible(stages[0].folder, "*/*.fastq") if step == "04" else ():
        sample = f"{path.parent.name}/{path.stem}"
        if sample not in found and not unassigned(path.parent.name, path.stem):
            print(f"  Skipping {sample}: {read_count(path)} read(s), fewer than {MIN_READS} (an "
                  "RPI that is not in this library?)", file=sys.stderr)


def _check_folder(out: Path, step: str, chain: Chain, units: Sequence[str]) -> None:
    """What lies in the run folder must be of this run."""
    makes = {step, *os.environ.get(MAKES, "").split()}
    for name in ORDER:
        stage = Stage(name, out / STEPS[name].folder)
        if ORDER.index(name) >= ORDER.index(step):
            if name in makes:
                _refuse_links(out, name)
            _refuse_unknown(stage)
        _check_fits(stage, chain, makes)
    refuse_stale(out, step, units)


def _link(out: Path, sources: Mapping[str, str | Path]) -> None:
    """The run folder must not have other results of the steps before the first one.

    ``L3Rseq run`` puts links there that lead to where it starts from.
    """
    wanted: dict[Path, Path] = {}
    for name, given in sources.items():
        folder = Path(given).resolve()
        wanted[out / STEPS[name].folder] = folder
        for before in ORDER[: ORDER.index(name)] if folder.name == STEPS[name].folder else ():
            beside = folder.parent / STEPS[before].folder
            if beside.is_dir():
                wanted.setdefault(out / beside.name, beside.resolve())
    for link, folder in wanted.items():
        if (link.is_symlink() or link.exists()) and link.resolve() != folder:
            raise RecordError(f"{link} is there already and is not {folder}. {FRESH}")
    for link, folder in wanted.items() if os.environ.get(LINK) == "1" else ():
        if folder.is_dir() and not link.exists():
            link.parent.mkdir(parents=True, exist_ok=True)
            link.symlink_to(folder)


def _clear(own: Stage, unit: str, members: Sequence[str], products: Sequence[str]) -> None:
    """Take away what was there of a result, and make the folders for the new one."""
    spec = STEPS[own.step]
    old = {own.folder / name for name in products}
    for record in (own.records.get(unit), own.unfinished.get(unit)):
        if record:
            old |= {own.run / name for name in record["wrote"]}
            old |= {own.folder / name for name in record["products"]}
    for member in members or [unit]:
        for name in () if products else spec.writes:
            old.update(_files(own.folder, name.rstrip("?") + "?", member))
        if spec.own_folder:
            old.add(own.folder / member)
    if unit in own.records:
        old.add(own.records[unit]["path"])
    for path in sorted(old):
        _remove(path)
    for member in members or [unit]:
        (own.folder / member if spec.own_folder else own.folder).mkdir(parents=True, exist_ok=True)


def finish(step: str, out: str | Path, unit: str) -> None:
    """Record a complete result. What it was made from must still be as :func:`begin` saw it."""
    spec, out = STEPS[step], Path(out).resolve()
    folder, store = out / spec.folder, out / NAME / spec.folder
    mark = store / f"{unit}{UNFINISHED}"
    record = json.loads(mark.read_text())
    for name, was in record["read"].items():
        if not (out / name).exists() or state(out / name, was)[0] != was[0]:
            raise RecordError(f"{out / name} was changed while {_number(step)} was at work")
    for name, was in entry(step, record["settings"]).items():
        if record["chain"][step][name] != was:
            raise RecordError(f"{name} was changed while {_number(step)} was at work")
    members = record["samples"] or [unit]
    if record["products"]:
        files = [folder / name for name in record["products"]]
    else:
        files = [path for name in spec.writes
                 for member in (members if "{" in name else members[:1])
                 for path in _files(folder, name, member)]
    # A later change must fall into another tick of the clock of the file system (10 ms or less).
    newest = max((path.stat().st_ctime for path in files), default=0.0)
    time.sleep(min(0.02, max(0.0, newest + 0.02 - time.time())))
    record["wrote"] = {_name(Path(p), out): s for p, s in _states(files, {}).items()}
    if step in ("03", "filter"):
        record["samples"] = samples_in(folder / unit)
    if unit == "all":  # Snakemake takes this time for the one of the results in the folder
        _remove(folder / ".snakemake_timestamp")
        os.utime(folder)
    _write(store / f"{unit}.{record['key']}.json", record)
    mark.unlink()


def check_source(step: str, folder: str | Path) -> None:
    """For tools that only look at the results of a step: finished, unchanged and of one run?

    A folder without any record will do: it can come from another program.
    """
    stage = Stage(step, folder)
    if stage.known:
        check_run(stage.run, step)
        for unit, record in stage.records.items():
            _check_files(stage, unit, record, needed=True)


def main(command: str, *args: str) -> None:
    """The command line for the scripts of the steps and ``L3Rseq``."""
    if command == "begin":  # <step> <run folder> <step before>=<folder>... -- <setting>=<value>...
        step, out, *rest = args
        at = rest.index("--")
        sources = dict(text.split("=", 1) for text in rest[:at])
        settings = dict(text.split("=", 1) for text in rest[at + 1 :])
        prefix = settings.pop("prefix", "")
        print(*begin(step, out, sources, settings, prefix), sep="\n")
    elif command == "finish":  # <step> <run folder> <barcode or sample>
        finish(*args)
    elif command == "said":  # <step>=<folder>... -- <key>=<value>... -- <words after `run`>
        at = args.index("--")
        end = args.index("--", at + 1)
        sources, said = (dict(text.split("=", 1) for text in part)
                         for part in (args[:at], args[at + 1 : end]))
        check_said(sources, said | flags(args[end + 1 :]))
    elif command == "source":  # <step> <its folder>
        check_source(*args)
    elif command == "panels":  # <RPI file> <step before 03, or "raw"> <its folder> <prefix>
        for barcode in units_in(args[1], Path(args[2])):
            name = f"{args[3]}_{barcode}" if args[3] else barcode
            print(name, panel(args[0], name), sep="\t")
    else:
        raise ValueError(f"unknown command {command}")


if __name__ == "__main__":
    try:
        main(*sys.argv[1:])
    except (OSError, ValueError, KeyError, TypeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
