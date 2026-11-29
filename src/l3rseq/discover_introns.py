"""Candidate introns from the large deletions in one mapped SAM file.

``L3Rseq discover-introns`` looks at ``<sample>_mapped_only.sam`` (step 07),
collects every deletion (CIGAR ``D`` or ``N``) of at least ``--min-del-length``
bases, groups deletions with similar start and end, and writes

* a BED file with the high-confidence groups, usable as ``--introns``, and
* a report that lists every group with its read support.

Until v1.2.3 this was Python text inside ``scripts/discover_introns.sh``
(``discover_introns.sh@v1.2.3``). This module is a port and writes the same
bytes. One thing is done differently inside: the mean start and end of a group
are kept as running sums instead of being summed again for every deletion,
which made the old code slow on samples with many spliced reads (the work grew
with the square of the group size). Sums of integers are exact, so the
results are the same.

Known limit, unchanged: deletions are grouped by position only. With a
reference of more than one sequence, positions on different sequences are
mixed and the BED file names the last sequence of the SAM header. Use it with
single-sequence references.

Only the standard library is used.
"""

from __future__ import annotations

import argparse
import re
import statistics
import sys
from collections.abc import Iterable, Iterator, Sequence
from dataclasses import dataclass, field
from pathlib import Path

_CIGAR_OP = re.compile(r"(\d+)([MIDNSHP=X])")


class DiscoverError(Exception):
    """The SAM holds something that cannot be read as an alignment."""


@dataclass
class _Cluster:
    """Deletions with similar boundaries."""

    starts: list[int] = field(default_factory=list)
    ends: list[int] = field(default_factory=list)
    start_sum: int = 0
    end_sum: int = 0

    def add(self, start: int, end: int) -> None:
        self.starts.append(start)
        self.ends.append(end)
        self.start_sum += start
        self.end_sum += end

    def accepts(self, start: int, end: int, tolerance: int) -> bool:
        """True if (start, end) is within ``tolerance`` of the cluster means."""
        n = len(self.starts)
        return (
            abs(start - self.start_sum / n) <= tolerance
            and abs(end - self.end_sum / n) <= tolerance
        )


@dataclass(frozen=True)
class Candidate:
    """One group of deletions, as reported.

    ``start`` and ``end`` are the medians of the group (0-based start, end not
    included, as in BED). ``pct`` is the share of all mapped reads that carry
    a deletion of the group. ``start_std`` / ``end_std`` are the population
    standard deviations of the boundaries.
    """

    start: int
    end: int
    length: int
    count: int
    pct: float
    start_std: float
    end_std: float
    confidence: str

    @property
    def is_high(self) -> bool:
        return "HIGH" in self.confidence


@dataclass(frozen=True)
class Discovery:
    """Everything the two output files are written from."""

    ref_name: str
    total_reads: int
    n_deletions: int
    candidates: list[Candidate]


def scan_sam(lines: Iterable[str], min_del: int) -> tuple[str, int, list[tuple[int, int]]]:
    """Collect the large deletions of a SAM file.

    Returns:
        ``(ref_name, total_reads, deletions)``. ``ref_name`` is the ``SN`` of
        the last ``@SQ`` line (``""`` without one). ``total_reads`` counts the
        lines with at least six fields. ``deletions`` are ``(start, end)``
        pairs on the reference, 0-based, end not included, for every ``D`` or
        ``N`` of at least ``min_del`` bases.
    """
    ref_name = ""
    total_reads = 0
    deletions: list[tuple[int, int]] = []
    for lineno, line in enumerate(lines, 1):
        if line.startswith("@"):
            if line.startswith("@SQ"):
                for header_field in line.strip().split("\t"):
                    if header_field.startswith("SN:"):
                        ref_name = header_field[3:]
            continue
        fields = line.strip().split("\t")
        if len(fields) < 6:
            continue
        total_reads += 1
        try:
            ref_pos = int(fields[3]) - 1
        except ValueError:
            raise DiscoverError(
                f"line {lineno}: POS is not an integer: {fields[3]!r}"
            ) from None
        for match in _CIGAR_OP.finditer(fields[5]):
            length = int(match.group(1))
            op = match.group(2)
            if op in ("M", "=", "X"):
                ref_pos += length
            elif op in ("D", "N"):
                if length >= min_del:
                    deletions.append((ref_pos, ref_pos + length))
                ref_pos += length
            # I, S, H and P do not move along the reference
    return ref_name, total_reads, deletions


def cluster_deletions(
    deletions: Iterable[tuple[int, int]], tolerance: int
) -> list[tuple[list[int], list[int]]]:
    """Group deletions whose start and end lie within ``tolerance`` of a group.

    Deletions are taken in sorted order; each joins the first group whose
    mean start and mean end are both within ``tolerance``, or opens a new
    group. Returns ``(starts, ends)`` per group, in the order the groups were
    opened.
    """
    clusters: list[_Cluster] = []
    for start, end in sorted(deletions):
        for cluster in clusters:
            if cluster.accepts(start, end, tolerance):
                cluster.add(start, end)
                break
        else:
            new = _Cluster()
            new.add(start, end)
            clusters.append(new)
    return [(cluster.starts, cluster.ends) for cluster in clusters]


def assess(
    clusters: Iterable[tuple[list[int], list[int]]],
    total_reads: int,
    min_del: int,
    min_pct: float,
    tolerance: int,
) -> list[Candidate]:
    """Turn groups into candidates with a confidence label, sorted by start.

    The labels, in the order they are tested: ``REJECTED (too short)`` when
    the median length is under ``min_del``; ``LOW (below N% threshold)`` when
    fewer than ``min_pct`` percent of the reads support it; ``LOW (fuzzy
    boundaries)`` when a boundary scatters by more than ``tolerance``;
    otherwise ``HIGH CONFIDENCE``.
    """
    candidates: list[Candidate] = []
    for starts, ends in clusters:
        count = len(starts)
        pct = 100 * count / total_reads
        median_start = sorted(starts)[count // 2]
        median_end = sorted(ends)[count // 2]
        length = median_end - median_start
        start_std = statistics.pstdev(starts) if count > 1 else 0.0
        end_std = statistics.pstdev(ends) if count > 1 else 0.0
        if length < min_del:
            confidence = "REJECTED (too short)"
        elif pct < min_pct:
            confidence = f"LOW (below {min_pct:.0f}% threshold)"
        elif start_std > tolerance or end_std > tolerance:
            confidence = "LOW (fuzzy boundaries)"
        else:
            confidence = "HIGH CONFIDENCE"
        candidates.append(
            Candidate(
                start=median_start,
                end=median_end,
                length=length,
                count=count,
                pct=pct,
                start_std=start_std,
                end_std=end_std,
                confidence=confidence,
            )
        )
    candidates.sort(key=lambda c: c.start)
    return candidates


def discover(lines: Iterable[str], min_del: int, min_pct: float, tolerance: int) -> Discovery:
    """Scan, group and assess: the whole analysis of one SAM file."""
    ref_name, total_reads, deletions = scan_sam(lines, min_del)
    if total_reads == 0:
        return Discovery(ref_name, 0, 0, [])
    clusters = cluster_deletions(deletions, tolerance)
    candidates = assess(clusters, total_reads, min_del, min_pct, tolerance)
    return Discovery(ref_name, total_reads, len(deletions), candidates)


def bed_text(result: Discovery) -> str:
    """BED lines of the high-confidence candidates.

    The name column is ``intron<N>`` with N the position of the candidate
    among all candidates of the report, so the numbers match the report.
    """
    return "".join(
        f"{result.ref_name}\t{c.start}\t{c.end}\tintron{i + 1}\t{c.count}\n"
        for i, c in enumerate(result.candidates)
        if c.is_high
    )


def report_text(result: Discovery, label: str, min_del: int, bed_path: str) -> str:
    """The discovery report. ``bed_path`` is printed as given."""
    if result.total_reads == 0:
        return "No mapped reads found.\n"
    out: list[str] = []
    w = out.append
    w(f"L3Rseq Intron Discovery Report: {label}\n")
    w("=" * 60 + "\n")
    if result.ref_name:
        w(f"Reference: {result.ref_name}\n")
    w(f"Mapped reads: {result.total_reads:,}\n")
    w(f"Large deletions found (>={min_del}bp): {result.n_deletions:,}\n")
    w(f"Clusters formed: {len(result.candidates)}\n")
    w("\n")
    if result.candidates:
        w("Candidate introns:\n")
        for i, c in enumerate(result.candidates):
            w(f"  #{i + 1}  Position {c.start}-{c.end} ({c.length:,}bp)")
            w(f"    {c.count}/{result.total_reads} reads ({c.pct:.1f}%)  {c.confidence}\n")
            w(f"      Start cluster: {c.start} +/- {c.start_std:.1f}bp\n")
            w(f"      End cluster:   {c.end} +/- {c.end_std:.1f}bp\n")
        w("\n")
        if any(c.is_high for c in result.candidates):
            w(f"High-confidence candidates written to: {bed_path}\n")
            w(f"Review and use with: L3Rseq run --introns {bed_path}\n")
        else:
            w("No high-confidence intron candidates found.\n")
    else:
        w("No large deletion clusters found.\n")
    return "".join(out)


def _sam_lines(path: Path) -> Iterator[str]:
    with open(path, encoding="utf-8", errors="surrogateescape") as handle:
        yield from handle


def discover_sample(
    sam_path: Path,
    bed_path: Path,
    report_path: Path,
    label: str,
    min_del: int = 50,
    min_pct: float = 5.0,
    tolerance: int = 10,
) -> Discovery:
    """Analyse one mapped SAM file and write its BED file and report.

    Raises:
        DiscoverError: A read line cannot be parsed; the message names the
            file and the line.
        OSError: A file cannot be read or written.
    """
    try:
        result = discover(_sam_lines(sam_path), min_del, min_pct, tolerance)
    except DiscoverError as exc:
        raise DiscoverError(f"{sam_path}: {exc}") from None
    # Report first, then BED: the order of the old code when there is no read.
    report = report_text(result, label, min_del, str(bed_path))
    with open(report_path, "w", encoding="utf-8", newline="\n") as out:
        out.write(report)
    with open(bed_path, "w", encoding="utf-8", errors="surrogateescape", newline="\n") as out:
        out.write(bed_text(result))
    return result


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="python -m l3rseq.discover_introns",
        description="Candidate introns from the large deletions of one mapped SAM file.",
    )
    parser.add_argument("--sam", required=True, type=Path, help="<sample>_mapped_only.sam")
    parser.add_argument("--bed", required=True, type=Path, help="BED file to write")
    parser.add_argument("--report", required=True, type=Path, help="Report to write")
    parser.add_argument("--label", required=True, help="Sample name for the report title")
    parser.add_argument("--min-del-length", type=int, default=50, help="Shortest deletion counted")
    parser.add_argument(
        "--min-support-pct", type=float, default=5.0, help="Lowest share of reads (percent)"
    )
    parser.add_argument(
        "--boundary-tolerance", type=int, default=10, help="Largest boundary deviation (bases)"
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """Command line entry. Returns 0, or 1 after an error message on stderr."""
    args = _build_parser().parse_args(argv)
    try:
        discover_sample(
            args.sam,
            args.bed,
            args.report,
            args.label,
            min_del=args.min_del_length,
            min_pct=args.min_support_pct,
            tolerance=args.boundary_tolerance,
        )
    except (DiscoverError, OSError) as exc:
        print(f"[l3rseq.discover_introns] ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
