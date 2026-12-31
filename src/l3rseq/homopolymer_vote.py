"""Step 05: the long runs of one base in a UMI consensus get the length that the
reads of its bin have.

racon builds the consensus of a window as the heaviest path through a graph of
the reads. In a long run of one base (a poly(A) tail) the reads differ in the
length of the run; the graph then holds one chain as long as the longest read,
every read enters it at its own length, and the heaviest path follows the
chain far into the long side of the read distribution. The run in the
consensus is then longer than in the reads, the more so the longer the run and
the more reads the bin has (PacBio HiFi run of six genes, 1.4 million bins: 1.4
bases above the median of the reads for runs of 20-39, 6.2 for 40-79, 11.6 for
80-149, 16.8 for 150 and more), and its length changes with the order of the
reads in the bin.

The rule (:func:`vote_runs`). For every run of one base of at least ``min_run``
bases in a consensus sequence:

* The ``anchor`` bases before the run and the ``anchor`` bases behind it are its
  two anchors. A read shows the run when it has both, each once on its two
  strands together, and the first one ends before the second one begins.
* When MORE than half of ALL reads of the bin, and at least ``min_reads``, have
  nothing but the base of the run between the anchors, the run gets the middle
  value of the numbers of bases between the anchors, over all reads that show
  it (of two middle values their mean, a half rounded up).
* Otherwise the run stays as racon wrote it and is listed with the reason
  (:class:`OpenRun`).

So a pure run that more than half of all reads have is always the one written,
whatever the other reads have. Every run is judged by itself: what the reads
have in another run does not count. The new length lies between those of the
shortest and the longest pure run of the reads. A run is never deleted: a read
in which the two anchors touch has no pure run. The rule is the same in either
orientation and does not depend on the order of the reads. No aligner, no
reference and no adapter or primer sequence is used.

No other base is written into a run or taken out of one. In reads of a tail such
as A21 C A13 C A38 every part differs in length, so the C of each read stands in
another column of the graph, and racon loses it, the more often the longer the
tail. To write it back, a rule has to tell one base in one place from errors in
several places, with three reads as well as with sixty. The rules that were
tried wrote bases or lengths that most of the reads do not have in made-up bins,
and in the 1.4 million bins they made a difference in 157. For the same reason a
run that racon wrote with other bases inside is left alone, in all its parts:
the length of a part is the place of the base beside it.

One strand for each read (:func:`oriented`), for all its runs and both its ends.
A read that has some of the places looked at on one strand and some on the other
counts for nothing but the number of reads.

First and last bases (:func:`settle_ends`). racon begins a consensus where the
seed read begins, or where its path through the graph does: it can drop the
first base or two although the reads have them, and it keeps an extra first
base of the seed read. Where MORE than half of ALL reads of the bin, and at
least ``MIN_END_READS``, have the same bases, up to ``MAX_END``, in front of the
same ``anchor`` bases, the sequence begins with these. The other end likewise.
Only A, C, G, T outside the anchor are eligible. A sequence too short for both
ends (under ``2 * (MAX_END + ANCHOR)`` = 44 bases) is left as it is, and so is
an end whose anchor the sequence has twice. This is a step of its own, behind the
vote on the runs, and the one place where other bases are written: in a sequence
that begins or ends with a run (``near_end``) they can be those of the run.

The median of the reads is not the truth either: the reads of a molecule
differ in the length of a long run because the polymerases of library
preparation and sequencing slip there. It is the value the reads of the bin
support best, and it is what a reader who looks at the reads expects.

Only the standard library is used: step 05 runs in the ``longread_umi``
environment. The functions up to :func:`vote_sequence` take and return
strings; files are read and written in :func:`vote_file` and :func:`main`.
"""

from __future__ import annotations

import argparse
import os
import re
import sys
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from itertools import pairwise
from multiprocessing import Pipe, Process
from multiprocessing.connection import Connection
from pathlib import Path

from l3rseq.records import replacing

#: A run of one base is looked at from this length on.
MIN_RUN = 10
#: Bases before and behind a run that a read must hold, exactly.
ANCHOR = 12
#: At least this many reads must have the pure run (and more than half of the bin).
MIN_READS = 2

#: A run goes on behind single other bases, or two or three of them, when at
#: least this many of its bases follow: see :func:`_goes_on` and :func:`_one_tract`.
MIN_PART = 5

#: Bases at either end of the sequence that :func:`settle_ends` can change.
MAX_END = 10
#: At least this many reads must have them (and more than half of the bin).
MIN_END_READS = 3

#: Header of the table of changed runs.
CHANGES_HEADER = (
    "bin\trun_start\tbase\told_length\tnew_length\treads_counted\tread_min\tread_max\t"
    "reads_pure\treads"
)
#: Header of the table of runs that were left as racon wrote them.
OPEN_HEADER = "bin\trun_start\tbase\tlength\treads\treads_with_anchors\treads_pure\treason"
#: Header of the table of sequence ends that were changed.
ENDS_HEADER = "bin\tend\told_bases\tnew_bases\treads\treads_with_new_bases"

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    """Reverse complement (A, C, G, T, N; other letters stay as they are)."""
    return seq.translate(_COMP)[::-1]


@dataclass(frozen=True)
class RunChange:
    """A run whose length was changed.

    Attributes:
        start: 0-based position of the run in the consensus as racon wrote it.
        base: The base of the run.
        old_length: Length of the run in the consensus of racon.
        new_length: Length written.
        reads_counted: Reads that show the run; ``new_length`` is their middle value.
        read_min: Fewest bases between the anchors among them.
        read_max: Most bases between the anchors among them.
        reads_pure: Of these, reads with nothing but the base of the run there.
        reads: Reads of the bin.
    """

    start: int
    base: str
    old_length: int
    new_length: int
    reads_counted: int
    read_min: int
    read_max: int
    reads_pure: int
    reads: int


@dataclass(frozen=True)
class OpenRun:
    """A run that stays as racon wrote it.

    Attributes:
        start: 0-based position in the consensus as racon wrote it.
        base: The base of the run.
        length: Its length there.
        reads: Reads of the bin.
        anchored: Reads that show the run.
        pure: Of these, reads with nothing but its base between the anchors.
        reason: The run was not judged, and the two numbers of reads are 0 (not
            counted):
            ``near_end`` (fewer than ``anchor`` bases beside the run),
            ``interrupted`` (racon has other bases inside, see :func:`_goes_on`
            and :func:`_one_tract`),
            ``next_to_run`` (another long run is as close as the anchor) or
            ``anchors_not_unique`` (one of them is there again in the consensus,
            on either strand, or has another letter than A, C, G, T).
            Or the reads do not settle it:
            ``too_few_reads`` (not enough of them show it) or
            ``other_bases`` (enough show it, not enough of them pure: with other
            bases inside, or no base at all).
    """

    start: int
    base: str
    length: int
    reads: int
    anchored: int
    pure: int
    reason: str


@dataclass(frozen=True)
class EndChange:
    """First or last bases that were changed (see :func:`settle_ends`).

    Attributes:
        end: ``first`` or ``last``.
        old: The bases outside the anchor as racon wrote them ("" = none).
        new: The bases more than half of the reads have there.
        reads: Reads of the bin.
        support: Reads with ``new``.
    """

    end: str
    old: str
    new: str
    reads: int
    support: int


def median_length(values: Sequence[int]) -> int:
    """Median of run lengths; of two middle values their mean, a half rounded up."""
    if not values:
        raise ValueError("no values")
    v = sorted(values)
    n = len(v)
    if n % 2:
        return v[n // 2]
    return (v[n // 2 - 1] + v[n // 2] + 1) // 2


def _once(text: str, seq: str, rc: str) -> bool:
    """Is ``text`` there exactly once on the two strands of a sequence, overlaps included?"""
    here, there = seq.find(text), rc.find(text)
    if (here < 0) == (there < 0):
        return False
    strand, first = (seq, here) if here >= 0 else (rc, there)
    return strand.find(text, first + 1) < 0


def _known(text: str) -> bool:
    return not set(text) - set("ACGT")


def _goes_on(beside: str, base: str) -> bool:
    """Does a run of ``base`` go on in the bases beside it, read away from the run?

    Behind another base, or two or three of them, with at least :data:`MIN_PART` bases of the
    run. Shorter parts can lie in between, each behind a single other base (A20 C A3 C A8).
    """
    other = "ACGT".replace(base, "")
    part = f"{base}{{{MIN_PART},}}"
    return bool(re.match(f"(?:[{other}]{base}+)*[{other}]{{1,3}}{part}", beside))


def _one_tract(text: str, base: str) -> bool:
    """Is ``text``, which begins and ends with a long run of ``base``, one tract with gaps?

    Every gap between two of its parts is a single other base, or two or three of them with a
    part of at least :data:`MIN_PART` bases on one side. The answer is the same from both ends, and
    it is yes whenever :func:`_goes_on` leads from one of the two long runs to the other one. So
    both are left alone, never one of them.
    """
    other, part = f"[{'ACGT'.replace(base, '')}]", f"{base}{{{MIN_PART}}}"
    gap = f"(?:{other}|{other}{{2,3}}(?={part})|(?<={part}){other}{{2,3}})"
    return bool(re.fullmatch(f"{base}+(?:{gap}{base}+)+", text))


def _long_runs(upper: str, min_run: int) -> list[tuple[int, int]]:
    """Start and end of the runs of at least ``min_run`` A, C, G or T, in their order."""
    pattern = "|".join(f"{base}{{{min_run},}}" for base in "ACGT")
    return [match.span() for match in re.finditer(pattern, upper)]


@dataclass(frozen=True)
class _Run:
    """A run of one base in the consensus, with its anchors; ``problem``: it is not judged."""

    start: int
    end: int
    base: str
    left: str
    right: str
    problem: str


def _runs(upper: str, min_run: int, anchor: int) -> list[_Run]:
    """The runs of at least ``min_run`` bases, in their order."""
    spans = _long_runs(upper, min_run)
    reverse = revcomp(upper)
    in_tract = set()
    for i, ((start, end), (after, last)) in enumerate(pairwise(spans)):
        if upper[end - 1] == upper[after] and _one_tract(upper[start:last], upper[after]):
            in_tract |= {i, i + 1}
    found = []
    for i, (start, end) in enumerate(spans):
        base = upper[start]
        before = spans[i - 1][1] if i else -anchor
        after = spans[i + 1][0] if i + 1 < len(spans) else len(upper) + anchor
        left, right = upper[max(0, start - anchor) : start], upper[end : end + anchor]
        problem = ""
        if len(left) < anchor or len(right) < anchor:
            problem = "near_end"
        elif (i in in_tract or _goes_on(upper[:start][::-1], base)
              or _goes_on(upper[end:], base)):
            problem = "interrupted"
        elif start - before < anchor or after - end < anchor:
            problem = "next_to_run"
        elif not (_known(left + right) and _once(left, upper, reverse)
                  and _once(right, upper, reverse)):
            problem = "anchors_not_unique"
        found.append(_Run(start, end, base, left, right, problem))
    return found


def _marks(upper: str, min_run: int, anchor: int) -> list[str]:
    """Pieces of the consensus that tell the strand of a read, each there once on its two strands.

    Up to six in every stretch between two long runs, or between a run and an end of the sequence:
    at the start, a quarter, the middle (two where it falls between two bases), three quarters and
    the end of the stretch. So the anchors of the runs are among them, and they do not change with
    the lengths of the runs.
    The first and last :data:`MAX_END` bases of the sequence are left out where there is room.
    """
    reverse = revcomp(upper)
    edges = [0, *(edge for span in _long_runs(upper, min_run) for edge in span), len(upper)]
    marks = []
    for begin, end in zip(edges[::2], edges[1::2], strict=True):
        first, last = begin, end - anchor
        if last < first:
            continue
        if begin == 0:
            first = min(MAX_END, last)
        if end == len(upper):
            last = max(last - MAX_END, begin)
        steps = {(last - first) * quarter // 4 for quarter in range(3)}
        for start in sorted({first + step for step in steps} | {last - step for step in steps}):
            text = upper[start : start + anchor]
            if _known(text) and _once(text, upper, reverse):
                marks.append(text)
    return marks


def oriented(
    consensus: str, reads: Sequence[str], *, min_run: int = MIN_RUN, anchor: int = ANCHOR
) -> list[tuple[str, str]]:
    """Every read with its reverse complement, that on the strand of ``consensus`` first.

    The strand is told by the pieces of the consensus (:func:`_marks`) that the read has once on
    its two strands together, and by its two ends. A read without such a piece must show both
    ends. A read whose strand is not known, or that has a piece or an end on either strand, gives
    ``("", "")``: it counts for no run and no end. The result is the same from either end of the
    consensus.
    """
    upper = consensus.upper()
    reverse = revcomp(upper)
    marks = _marks(upper, min_run, anchor)
    first, last = (
        [text for skip in range(MAX_END + 1)
         if _known(text := seq[skip : skip + anchor]) and _once(text, upper, reverse)]
        for seq in (upper, reverse)
    )

    def at_start(texts: Sequence[str], read: str, rc: str) -> int:
        """1 or -1: the read, or its reverse complement, begins with one of them; 0: unknown."""
        for text in texts:
            if _once(text, read, rc):
                if 0 <= read.find(text) <= MAX_END:
                    return 1
                if 0 <= rc.find(text) <= MAX_END:
                    return -1
        return 0

    both = []
    for read in reads:
        rc = revcomp(read)
        strands = {text in read for text in marks if _once(text, read, rc)}
        sides = at_start(first, read, rc), at_start(last, rc, read)
        if strands or 0 not in sides:
            strands |= {side == 1 for side in sides if side}
        if len(strands) != 1:
            both.append(("", ""))
        else:
            both.append((read, rc) if True in strands else (rc, read))
    return both


def _between(read: str, rc: str, run: _Run) -> str | None:
    """The bases of a read between the anchors of a run, ``None`` when it does not show the run."""
    if not (_once(run.left, read, rc) and _once(run.right, read, rc)):
        return None
    left, right = read.find(run.left), read.find(run.right)
    start = left + len(run.left)
    return read[start:right] if 0 <= left and start <= right else None


def vote_runs(
    consensus: str,
    reads: Sequence[str],
    *,
    min_run: int = MIN_RUN,
    anchor: int = ANCHOR,
    min_reads: int = MIN_READS,
    both: Sequence[tuple[str, str]] | None = None,
) -> tuple[str, list[RunChange], list[OpenRun]]:
    """Set the long runs of one base in ``consensus`` to the middle length of the reads.

    Args:
        consensus: The consensus sequence of the bin (letters kept as given;
            the search ignores case).
        reads: The read sequences of the bin, uppercase.
        min_run: Shortest run that is looked at.
        anchor: Length of the two anchors.
        min_reads: Fewest reads that must have the pure run.
        both: What :func:`oriented` gives for these reads, when it is known.

    Returns:
        ``(sequence, changes, open)``: the consensus with the changed runs, the
        changes, the run nearest the end first, and the runs left as racon wrote
        them. Every position is one of ``consensus`` as given.
    """
    runs = _runs(consensus.upper(), min_run, anchor)
    if not runs:
        return consensus, [], []
    judged = [run for run in runs if not run.problem]
    if judged and both is None:
        both = oriented(consensus, reads, min_run=min_run, anchor=anchor)
    shown = {
        run: [text for read, rc in both or () if (text := _between(read, rc, run)) is not None]
        for run in judged
    }
    need = max(min_reads, len(reads) // 2 + 1)
    new, changes, left_open = consensus, [], []
    for run in reversed(runs):
        size, texts = run.end - run.start, shown.get(run, [])
        pure = sum(bool(text) and not text.strip(run.base) for text in texts)
        reason = run.problem
        if not reason and len(texts) < need:
            reason = "too_few_reads"
        elif not reason and pure < need:
            reason = "other_bases"
        if reason:
            left_open.append(
                OpenRun(run.start, run.base, size, len(reads), len(texts), pure, reason)
            )
            continue
        lengths = [len(text) for text in texts]
        length = median_length(lengths)
        if length != size:
            changes.append(RunChange(run.start, run.base, size, length, len(texts), min(lengths),
                                     max(lengths), pure, len(reads)))
            new = new[: run.start] + run.base * length + new[run.end :]
    return new, changes, left_open[::-1]


def _first_bases(
    upper: str, both: Sequence[tuple[str, str]], anchor: int
) -> tuple[int, str, int] | None:
    """``(bases of the sequence, bases to write there, reads that have them)``.

    ``both``: see :func:`oriented`. The anchor nearest the end on which more than half of the
    reads agree decides.
    """
    reverse = revcomp(upper)
    for skip in range(MAX_END + 1):
        text = upper[skip : skip + anchor]
        if not _known(text) or not _once(text, upper, reverse):
            continue
        found: dict[str, int] = {}
        for read, rc in both:
            start = read.find(text)
            if 0 <= start <= MAX_END and _once(text, read, rc) and _known(read[:start]):
                found[read[:start]] = found.get(read[:start], 0) + 1
        for front, n in found.items():
            if n >= MIN_END_READS and 2 * n > len(both):
                return skip, front, n
    return None


def settle_ends(
    consensus: str,
    reads: Sequence[str],
    *,
    anchor: int = ANCHOR,
    both: Sequence[tuple[str, str]] | None = None,
) -> tuple[str, list[EndChange]]:
    """Begin and end ``consensus`` with the bases that more than half of the reads have.

    ``both``: what :func:`oriented` gives for these reads, when it is known.
    """
    if len(consensus) < 2 * (MAX_END + anchor) or len(reads) < MIN_END_READS:
        return consensus, []
    if both is None:
        both = oriented(consensus, reads, anchor=anchor)
    changes = []
    new = consensus
    found = _first_bases(consensus.upper(), both, anchor)
    if found is not None and consensus[: found[0]].upper() != found[1]:
        skip, front, n = found
        changes.append(EndChange("first", consensus[:skip].upper(), front, len(reads), n))
        new = front + new[skip:]
    found = _first_bases(revcomp(consensus.upper()), [(rc, r) for r, rc in both], anchor)
    if found is not None:
        skip, front, n = found
        old, last = consensus[len(consensus) - skip :].upper(), revcomp(front)
        if old != last:
            changes.append(EndChange("last", old, last, len(reads), n))
            new = new[: len(new) - skip] + last
    return new, changes


def vote_sequence(
    consensus: str,
    reads: Sequence[str],
    *,
    min_run: int = MIN_RUN,
    anchor: int = ANCHOR,
    min_reads: int = MIN_READS,
) -> tuple[str, list[RunChange]]:
    """The sequence and the changes of :func:`vote_runs`."""
    return vote_runs(consensus, reads, min_run=min_run, anchor=anchor, min_reads=min_reads)[:2]


# ---------------------------------------------------------------------------
# Files
# ---------------------------------------------------------------------------


def read_fasta(lines: Iterable[str]) -> list[tuple[str, str]]:
    """``(header without ">", sequence)`` for every record."""
    out: list[tuple[str, str]] = []
    name: str | None = None
    parts: list[str] = []
    for raw in lines:
        line = raw.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                out.append((name, "".join(parts)))
            name, parts = line[1:], []
        elif name is not None:
            parts.append(line)
    if name is not None:
        out.append((name, "".join(parts)))
    return out


def fastq_sequences(lines: Iterable[str]) -> list[str]:
    """The sequence lines of a FASTQ file of 4-line records, uppercase."""
    return [line.rstrip("\n").upper() for i, line in enumerate(lines) if i % 4 == 1]


def bin_name(header: str) -> str:
    """Name of the bin of a consensus header (``umi12bins;ubs=40`` -> ``umi12bins``)."""
    words = header.split()
    return words[0].split(";")[0] if words else ""


def find_bins(folder: Path) -> dict[str, Path]:
    """``{bin name: FASTQ file}`` for every ``umi*bins.fastq`` below ``folder``."""
    out: dict[str, Path] = {}
    for root, _dirs, files in os.walk(folder, followlinks=True):
        for name in files:
            if name.startswith("umi") and name.endswith("bins.fastq"):
                out[name[: -len(".fastq")]] = Path(root) / name
    return out


_Job = tuple[str, str, str, int, int, int]
_Result = tuple[str, str, list[RunChange], list[OpenRun], list[EndChange]]


def _vote_record(job: _Job) -> _Result:
    header, sequence, fastq, min_run, anchor, min_reads = job
    with open(fastq, encoding="ascii", errors="replace") as handle:
        reads = fastq_sequences(handle)
    # one strand for each read, for its runs and its ends
    both = oriented(sequence, reads, min_run=min_run, anchor=anchor)
    new, changes, left_open = vote_runs(
        sequence, reads, min_run=min_run, anchor=anchor, min_reads=min_reads, both=both
    )
    # after the runs: the positions in the tables are those racon wrote
    new, ends = settle_ends(new, reads, anchor=anchor, both=both)
    return header, new, changes, left_open, ends


def _vote_share(jobs: Sequence[_Job], here: Connection, there: Connection) -> None:
    here.close()  # the end of the parent: without it nothing is sent, and the process ends
    there.send([_vote_record(job) for job in jobs])


def _vote_all(jobs: Sequence[_Job], processes: int) -> list[_Result]:
    """What :func:`_vote_record` gives for every job, in their order.

    Every process has its share from the start and ends with it, also when this one was killed.
    One that was killed itself (no memory left) closes its pipe: an error, no endless waiting.
    """
    if processes < 2:
        return [_vote_record(job) for job in jobs]
    results: list[_Result | None] = [None] * len(jobs)
    running: list[tuple[Process, Connection]] = []
    try:
        for k in range(processes):
            here, there = Pipe(duplex=False)
            process = Process(target=_vote_share, args=(jobs[k::processes], here, there),
                              daemon=True)
            process.start()
            there.close()
            running.append((process, here))
        for k, (process, here) in enumerate(running):
            try:
                results[k::processes] = here.recv()
            except EOFError:
                process.join()
                raise ChildProcessError(
                    f"a process of the vote ended with status {process.exitcode} "
                    "(a negative number: stopped by that signal; 9 = often no memory left)"
                ) from None
    finally:
        for process, _ in running:
            process.terminate()
    return [result for result in results if result is not None]


def vote_file(
    consensus_path: Path,
    bins_dir: Path,
    out_path: Path,
    changes_path: Path | None,
    open_path: Path | None = None,
    ends_path: Path | None = None,
    *,
    min_run: int = MIN_RUN,
    anchor: int = ANCHOR,
    min_reads: int = MIN_READS,
    threads: int = 1,
) -> tuple[int, int, int]:
    """Vote every sequence of ``consensus_path``.

    Returns (sequences, sequences with a changed run, runs left open).

    The records are written in the order of the input, each as a header line
    and one sequence line. ``out_path`` may be ``consensus_path``: the file is
    written under another name first and then moved into place, after the tables.
    A sequence whose bin is not there is an error.
    """
    with open(consensus_path, encoding="ascii", errors="replace") as handle:
        records = read_fasta(handle)
    bins = find_bins(bins_dir)
    missing = [name for header, _ in records if (name := bin_name(header)) not in bins]
    if missing:
        raise FileNotFoundError(
            f"{len(missing)} sequence(s) without a bin in {bins_dir} (first: {missing[0]})"
        )
    jobs = [
        (header, sequence, str(bins[bin_name(header)]), min_run, anchor, min_reads)
        for header, sequence in records
    ]
    results = _vote_all(jobs, min(threads, len(jobs)))
    if changes_path is not None:
        with replacing(changes_path, encoding="ascii") as out:
            out.write(CHANGES_HEADER + "\n")
            for header, _sequence, changes, _open, _ends in results:
                for c in sorted(changes, key=lambda c: c.start):
                    out.write(
                        f"{bin_name(header)}\t{c.start}\t{c.base}\t{c.old_length}\t"
                        f"{c.new_length}\t{c.reads_counted}\t{c.read_min}\t{c.read_max}\t"
                        f"{c.reads_pure}\t{c.reads}\n"
                    )
    if open_path is not None:
        with replacing(open_path, encoding="ascii") as out:
            out.write(OPEN_HEADER + "\n")
            for header, _sequence, _changes, left_open, _ends in results:
                for r in left_open:
                    out.write(
                        f"{bin_name(header)}\t{r.start}\t{r.base}\t{r.length}\t{r.reads}\t"
                        f"{r.anchored}\t{r.pure}\t{r.reason}\n"
                    )
    if ends_path is not None:
        with replacing(ends_path, encoding="ascii") as out:
            out.write(ENDS_HEADER + "\n")
            for header, _sequence, _changes, _open, ends in results:
                for e in ends:
                    out.write(
                        f"{bin_name(header)}\t{e.end}\t{e.old or '-'}\t{e.new or '-'}\t"
                        f"{e.reads}\t{e.support}\n"
                    )
    with replacing(out_path, encoding="ascii") as out:
        for header, sequence, _changes, _open, _ends in results:
            out.write(f">{header}\n{sequence}\n")
    changed = sum(bool(changes) for _, _, changes, _, _ in results)
    return len(results), changed, sum(len(left_open) for _, _, _, left_open, _ in results)


def main(argv: Sequence[str] | None = None) -> int:
    """Command line entry. Returns 0, or 1 after an error message on stderr."""
    parser = argparse.ArgumentParser(
        prog="python3 -m l3rseq.homopolymer_vote",
        description="Step 05: single-base runs of the consensus get the median length of the reads",
    )
    parser.add_argument("--consensus", required=True, type=Path, help="consensus FASTA of a sample")
    parser.add_argument("--bins", required=True, type=Path, help="folder with umi*bins.fastq")
    parser.add_argument("--out", required=True, type=Path, help="FASTA to write (may be the input)")
    parser.add_argument("--changes", type=Path, help="table of the changed runs to write")
    parser.add_argument("--open", type=Path, help="table of the runs left as they were to write")
    parser.add_argument("--ends", type=Path, help="table of the changed sequence ends to write")
    parser.add_argument("--min-run", type=int, default=MIN_RUN)
    parser.add_argument(
        "--anchor", type=int, default=ANCHOR,
        help="bases beside a run or an end that a read must have (default %(default)s; with "
        f"fewer than {MAX_END} a wrong first or last base can stay)",
    )
    parser.add_argument("--min-reads", type=int, default=MIN_READS)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args(argv)
    if args.min_run < 2 or args.anchor < 1 or args.min_reads < 1 or args.threads < 1:
        parser.error("--min-run must be 2 or more; --anchor, --min-reads, --threads 1 or more")
    try:
        total, changed, left_open = vote_file(
            args.consensus,
            args.bins,
            args.out,
            args.changes,
            args.open,
            args.ends,
            min_run=args.min_run,
            anchor=args.anchor,
            min_reads=args.min_reads,
            threads=args.threads,
        )
    except OSError as exc:
        print(f"[l3rseq.homopolymer_vote] ERROR: {exc}", file=sys.stderr)
        return 1
    print(f"{total}\t{changed}\t{left_open}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
