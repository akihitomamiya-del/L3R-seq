"""Rules that mark UMI bins which are probably not molecules of their sample.

Two things were found in PacBio libraries where a few molecules get hundreds
of reads (long products are favoured by the library preparation):

* **copy**: the same molecule under another UMI in the same sample. A short
  product that carries a UMI primes on the finished molecule late in the PCR,
  so the copy has an unrelated UMI and a few reads. It cannot be found by its
  UMI, only by its content: it is identical to a bin with more reads.
* **carry-over**: a molecule of another sample. The bin has the UMI of a bin
  with many more reads in another sample of the run, and the same 3' end.

Both rules only mark bins; nothing is removed from any file. Both can miss
cases and the copy rule cannot test the most common kind of molecule (see
:func:`find_copies`), so the marks are a lower bound.

A third mark, optional, needs no proof by content:

* **low reads**: a bin with far fewer reads than the molecules of its length
  have in its sample (:func:`find_low_reads`). In libraries where molecules
  get tens to thousands of reads, most such bins are copies that the two
  rules above cannot prove: the consensus of two or three reads differs by a
  base, or the content is too common to test.

The module is pure: no files. :mod:`l3rseq.flag_bins` reads a run folder,
calls these functions and writes the tables.
"""

from __future__ import annotations

import math
import re
import statistics
from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass

_CIGAR_OP_RE = re.compile(r"(\d+)([MIDNSHP=X])")

#: A bin is a copy only if fewer further bins with its content than this are
#: expected in its sample by chance.
MAX_EXPECTED = 0.05
#: The copy test of a sample needs this many bins in the other samples of its
#: barcode (and at least as many as the sample has itself).
MIN_POOL_BINS = 1000
#: Copy: the parent has at least this many times the reads of all the other
#: bins with its content together.
COPY_READ_RATIO = 3.0
#: Carry-over: the bin with the same UMI in another sample has at least this
#: many times the reads.
READ_RATIO = 3.0
#: Carry-over: the two 3' ends differ by at most this many bases.
END_TOLERANCE = 2

#: Low reads: a bin is marked when it has fewer reads than the typical number
#: for its length divided by this.
LOW_READS_RATIO = 8.0
#: Low reads: the typical number for a length is taken from all bins whose
#: length differs from it by at most this many bases ...
LOW_READS_SPAN = 25
#: ... and from at least this many bins: where the span holds fewer, the
#: nearest further lengths are added. A sample with fewer bins is not tested.
LOW_READS_WINDOW = 61
#: Low reads: the level of the molecules is the read number up to which the
#: bins hold this share of the reads (see :func:`typical_reads`).
LOW_READS_START_SHARE = 0.25

#: Library check: a bin with at least this many reads is "heavily read".
HEAVY_READS = 100
#: Library check: width of the 3'-end classes, in bases.
END_CLASS_WIDTH = 100

#: Read-ratio classes of the carry-over check table (partner reads / own
#: reads), as (label, lower bound, upper bound); bounds are inclusive below.
RATIO_CLASSES: tuple[tuple[str, float, float], ...] = (
    ("partner below 1/3", 0.0, 1 / 3),
    ("partner 1/3 to 3 times", 1 / 3, 3.0),
    ("partner 3 to 10 times", 3.0, 10.0),
    ("partner 10 times or more", 10.0, float("inf")),
)

#: What a bin's content is compared by: reference name, 3' end, tail length,
#: all mismatches (VR tag) and all insertions / deletions.
Signature = tuple[str, int, int, str, tuple[tuple[int, str, int], ...]]


@dataclass(frozen=True)
class Bin:
    """One UMI bin with an alignment (one read of a step-09 SAM file).

    Attributes:
        barcode: Barcode folder, e.g. ``barcode15``.
        sample: Sample folder, e.g. ``barcode15_RPI_3``.
        read: Read name (QNAME), e.g. ``umi12bins;ubs=40``.
        reads: Reads in the bin (the ``ubs`` value of the read name).
        umi: UMI sequence of the bin; ``""`` if not known.
        ref: Reference sequence the read is aligned to.
        end3: 3' end on the reference (3E tag).
        tail: Length of the 3' tail (RC tag).
        signature: See :data:`Signature`.
        length: Length of the consensus sequence (the molecule from the
            primer to the end of its tail); 0 if not known.
    """

    barcode: str
    sample: str
    read: str
    reads: int
    umi: str
    ref: str
    end3: int
    tail: int
    signature: Signature
    length: int = 0


@dataclass(frozen=True)
class Flag:
    """One mark: ``bin`` is a copy of, or carried over from, ``parent``.

    ``expected`` is set for copies only: the number of further bins with the
    same content expected in the sample by chance.
    """

    kind: str  # "copy" or "carryover"
    bin: Bin
    parent: Bin
    expected: float | None = None


@dataclass(frozen=True)
class LowReads:
    """One mark: ``bin`` has fewer than 1/ratio of ``typical`` reads.

    ``typical`` is the typical number of reads of a bin of this length in the
    sample (:func:`typical_reads`).
    """

    bin: Bin
    typical: float


@dataclass(frozen=True)
class LowReadsResult:
    """What :func:`find_low_reads` returns.

    Attributes:
        marks: The marked bins.
        typical: ``{(barcode, sample, reference): {length: typical reads}}``
            for the groups that were tested.
        not_tested: ``{(barcode, sample, reference): reason}`` for the groups
            that were not.
    """

    marks: list[LowReads]
    typical: dict[tuple[str, str, str], dict[int, float]]
    not_tested: dict[tuple[str, str, str], str]


@dataclass(frozen=True)
class UmiPair:
    """A bin and the largest bin with the same UMI in another sample."""

    bin: Bin
    partner: Bin
    same_end: bool


def indel_signature(cigar: str, pos: int) -> tuple[tuple[int, str, int], ...]:
    """Insertions and deletions of an alignment as (reference position, op, length).

    Introns (N) are not listed: they are part of the 3' end and the mismatch
    positions already.
    """
    out: list[tuple[int, str, int]] = []
    ref_pos = pos
    for length_text, op in _CIGAR_OP_RE.findall(cigar):
        length = int(length_text)
        if op in ("M", "=", "X", "N"):
            ref_pos += length
        elif op == "I":
            out.append((ref_pos, "I", length))
        elif op == "D":
            out.append((ref_pos, "D", length))
            ref_pos += length
    return tuple(out)


def _by_size(b: Bin) -> tuple[int, str]:
    """Sort key: most reads first; the read name decides between equals."""
    return (-b.reads, b.read)


def find_copies(
    samples: Mapping[str, Sequence[Bin]],
    *,
    max_expected: float = MAX_EXPECTED,
    min_pool_bins: int = MIN_POOL_BINS,
    read_ratio: float = COPY_READ_RATIO,
) -> tuple[list[Flag], dict[str, str]]:
    """Mark copies in the samples of ONE barcode.

    Bins of a sample with the same content (:data:`Signature`) are taken as
    one molecule when two things hold; the bin with most reads is then kept
    as the parent and the others are marked.

    1. The content is rare, judged from the other samples of the barcode. If
       it is seen ``c`` times among their ``M`` bins, ``c * n / M`` further
       bins with it are expected by chance in a sample of ``n`` bins. This
       number must be below ``max_expected``.
    2. One bin holds nearly all the reads: the parent has at least
       ``read_ratio`` times the reads of all the other bins of the group
       together. This is what the mechanism gives (a molecule with hundreds
       of reads leaves a few copies of 2-5 reads each).

    The second condition is needed where the samples of a barcode differ in
    kind (other genotype or treatment): content that is common in one sample
    and absent from the others passes the first condition, although the bins
    are different molecules; such a group has many bins of similar size and
    fails the second. Of the copies that are certain (same set of 4sU
    conversions) about four in five pass it.

    Consequence: the common kinds of molecule (for example mature 3' end,
    fully edited, no tail, no other mismatch) are seen in every sample and
    are never marked, although copies of them may exist. Such molecules
    rarely have enough reads to leave copies.

    A sample is not tested when the other samples of its barcode hold fewer
    than ``min_pool_bins`` bins or fewer bins than the sample itself: a
    content "never seen elsewhere" means little then.

    Args:
        samples: ``{sample name: bins}`` for the samples of one barcode.
        max_expected: See above.
        min_pool_bins: See above.
        read_ratio: See above.

    Returns:
        ``(flags, not_tested)``; ``not_tested`` maps a sample name to the
        reason, for samples that could not be tested.
    """
    total = sum(len(bins) for bins in samples.values())
    pool_count: Counter[Signature] = Counter()
    for bins in samples.values():
        pool_count.update(b.signature for b in bins)

    flags: list[Flag] = []
    not_tested: dict[str, str] = {}
    for name in sorted(samples):
        bins = samples[name]
        n = len(bins)
        elsewhere = total - n
        if len(samples) < 2:
            not_tested[name] = "only sample of its barcode"
            continue
        if elsewhere < min_pool_bins or elsewhere < n:
            not_tested[name] = (
                f"other samples of the barcode hold {elsewhere} bins "
                f"(needed: {max(min_pool_bins, n)})"
            )
            continue
        groups: dict[Signature, list[Bin]] = defaultdict(list)
        for b in bins:
            groups[b.signature].append(b)
        for signature, members in groups.items():
            if len(members) < 2:
                continue
            expected = (pool_count[signature] - len(members)) * n / elsewhere
            if expected >= max_expected:
                continue
            members.sort(key=_by_size)
            parent = members[0]
            if parent.reads < read_ratio * sum(b.reads for b in members[1:]):
                continue
            flags.extend(
                Flag(kind="copy", bin=b, parent=parent, expected=expected)
                for b in members[1:]
            )
    flags.sort(key=lambda f: (f.bin.sample, f.bin.read))
    return flags, not_tested


def find_umi_pairs(bins: Iterable[Bin], *, end_tolerance: int = END_TOLERANCE) -> list[UmiPair]:
    """For every bin: the largest bin with the same UMI in another sample.

    Bins without a known UMI are left out. Among partners with the same
    number of reads the choice is by barcode, sample and read name, so the
    result does not depend on the order of the input.
    """
    by_umi: dict[str, list[Bin]] = defaultdict(list)
    all_bins = [b for b in bins if b.umi]
    for b in all_bins:
        by_umi[b.umi].append(b)
    pairs: list[UmiPair] = []
    for b in all_bins:
        others = [
            o for o in by_umi[b.umi] if (o.barcode, o.sample) != (b.barcode, b.sample)
        ]
        if not others:
            continue
        partner = max(others, key=lambda o: (o.reads, o.barcode, o.sample, o.read))
        same_end = partner.ref == b.ref and abs(partner.end3 - b.end3) <= end_tolerance
        pairs.append(UmiPair(bin=b, partner=partner, same_end=same_end))
    return pairs


def find_carryover(pairs: Iterable[UmiPair], *, read_ratio: float = READ_RATIO) -> list[Flag]:
    """Mark bins carried over from another sample.

    Rule: the partner (same UMI, other sample) has at least ``read_ratio``
    times the reads AND the same 3' end. Both are needed. Identical UMIs in
    two samples also arise by chance (about half of the pairs in the data
    set the rule was made on); those pairs have partners of similar size and
    3' ends that agree no more often than shuffled ones do.
    :func:`carryover_check` gives these numbers for a run.

    For the most common 3' end the second condition cannot tell: a chance
    pair of two such molecules is marked too when one has 3 times the reads.
    """
    flags = [
        Flag(kind="carryover", bin=p.bin, parent=p.partner)
        for p in pairs
        if p.same_end and p.partner.reads >= read_ratio * p.bin.reads
    ]
    flags.sort(key=lambda f: (f.bin.barcode, f.bin.sample, f.bin.read))
    return flags


def _shuffled_agreement(pairs: Sequence[UmiPair], end_tolerance: int) -> float:
    """Expected number of pairs with the same 3' end if partners were shuffled.

    Every bin is compared with the partners of all OTHER pairs of the group
    (same reference, 3' ends within the tolerance), and the shares are added.
    """
    if len(pairs) < 2:
        return 0.0
    partner_ends: Counter[tuple[str, int]] = Counter(
        (p.partner.ref, p.partner.end3) for p in pairs
    )
    expected = 0.0
    for p in pairs:
        near = sum(
            partner_ends[(p.bin.ref, p.bin.end3 + d)]
            for d in range(-end_tolerance, end_tolerance + 1)
        )
        if p.same_end:
            near -= 1  # its own partner
        expected += near / (len(pairs) - 1)
    return expected


def carryover_check(
    pairs: Sequence[UmiPair], *, end_tolerance: int = END_TOLERANCE
) -> list[tuple[str, str, int, int, float]]:
    """Table that shows whether the carry-over rule holds in this run.

    One row per barcode (of the bin) and read-ratio class:
    ``(barcode, class, pairs, pairs with the same 3' end, the same number
    expected if partners were shuffled within the class)``.

    Where the rule holds, the classes with a much larger partner show far
    more agreement than shuffling gives, and the class of similar size shows
    about as much.
    """
    rows: list[tuple[str, str, int, int, float]] = []
    by_barcode: dict[str, list[UmiPair]] = defaultdict(list)
    for p in pairs:
        by_barcode[p.bin.barcode].append(p)
    for barcode in sorted(by_barcode):
        for label, low, high in RATIO_CLASSES:
            group = [
                p
                for p in by_barcode[barcode]
                if low <= p.partner.reads / p.bin.reads < high
            ]
            rows.append(
                (
                    barcode,
                    label,
                    len(group),
                    sum(p.same_end for p in group),
                    _shuffled_agreement(group, end_tolerance),
                )
            )
    return rows


def _median_reads(items: Sequence[tuple[int, int]]) -> float:
    """Median of read numbers given as sorted ``(reads, bins)`` pairs."""
    total = sum(n for _, n in items)
    low_index, high_index = (total - 1) // 2, total // 2
    seen = 0
    low: int | None = None
    for reads, n in items:
        seen += n
        if low is None and low_index < seen:
            low = reads
        if high_index < seen:
            assert low is not None
            return (low + reads) / 2
    raise ValueError("no bins")


def _typical_of_window(counts: Mapping[int, int], *, ratio: float, start_share: float) -> float:
    """Typical read number of the bins of one neighbourhood (``{reads: bins}``).

    See :func:`typical_reads`, steps 2 and 3.
    """
    items = sorted(counts.items())
    total_reads = sum(reads * n for reads, n in items)
    level = items[-1][0]
    below = 0
    for reads, n in items:
        below += reads * n
        if below >= start_share * total_reads:
            level = reads
            break
    return _median_reads([(reads, n) for reads, n in items if reads * ratio >= level])


def _take_out(counts: Counter[int], part: Mapping[int, int]) -> None:
    """Remove the bins of ``part`` from ``counts``; no entry is left at zero."""
    for reads, n in part.items():
        if counts[reads] == n:
            del counts[reads]
        else:
            counts[reads] -= n


def typical_reads(
    bins: Iterable[tuple[int, int]],
    *,
    ratio: float = LOW_READS_RATIO,
    window: int = LOW_READS_WINDOW,
    span: int = LOW_READS_SPAN,
    start_share: float = LOW_READS_START_SHARE,
) -> dict[int, float]:
    """Typical number of reads of a bin, for every length that occurs.

    ``bins`` are the ``(length, reads)`` of the bins of ONE sample and
    reference. The reads per bin depend on the length of the molecule (in
    the PacBio libraries the rule was made on they double about every 150
    bases), and next to the molecules of a length there can be many bins
    with far fewer reads. The typical number is meant to be that of the
    molecules. For a length ``l``:

    1. Neighbourhood: all bins whose length is within ``span`` bases of
       ``l``. If these are fewer than ``window`` bins, the nearest further
       lengths are added, all bins at the same distance together, until
       there are at least ``window``.
    2. Level of the molecules: the read number up to which the bins of the
       neighbourhood hold a quarter (``start_share``) of its reads. Bins
       with few reads hold few reads however many they are, so they do not
       lower it; one bin with a very large number of reads does not raise it
       as long as the other bins hold a quarter of the reads.
    3. Typical number: the median reads of the bins with at least
       ``level / ratio`` reads, that is, of the bins that are not far below
       the molecules.

    The result depends on the lengths and read numbers only, not on the
    order of the bins. Where bins with few reads are the rule (a typical
    number of ``2 * ratio`` or below for bins of two reads or more), no bin
    can be marked.

    Why a span of lengths, and no longer the bins of the same length first
    (the neighbourhood of v1.2.10, ``span=0``): a copy is often a base or two
    shorter or longer than the molecule it comes from (the consensus of a bin
    with thousands of reads and that of a bin with three reads can differ by
    a base), and bins carried over from another sample lie where that sample
    has its molecules. A length shared by ``window`` or more such bins was
    compared with itself and none of its bins was marked; with one bin fewer
    all of them were. Now a length is always judged together with the
    lengths around it, so one small bin more or fewer, or a bin whose length
    changes by a base, changes the typical number little. For the same
    reason the typical number is no longer recomputed until it stops
    changing: that could end at the molecules or at the small bins.

    The typical number is not a fitted curve, and the rule is not a proof:
    it assumes that molecules of similar length get similar numbers of reads
    (within ``ratio``-fold below the typical one). Where a few bins hold more
    than three quarters of the reads of their neighbourhood, the others are
    marked whatever they are; where one molecule is the only one near them,
    they are judged by it alone. A group of ``window`` or more bins with few
    reads and no molecule within ``span`` bases is compared with itself: no
    such bin is marked.
    """
    if not (math.isfinite(ratio) and ratio > 1):
        raise ValueError(f"ratio must be a number above 1, not {ratio!r}")
    if window < 1:
        raise ValueError(f"window must be 1 or more, not {window!r}")
    if span < 0:
        raise ValueError(f"span must be 0 or more, not {span!r}")
    hist: dict[int, Counter[int]] = defaultdict(Counter)
    for length, reads in bins:
        hist[length][reads] += 1
    lengths = sorted(hist)
    size = [sum(hist[length].values()) for length in lengths]
    out: dict[int, float] = {}
    # the bins within ``span`` of the current length: those of lengths[first:last]
    near: Counter[int] = Counter()
    n_near = 0
    first = last = 0
    for length in lengths:
        while last < len(lengths) and lengths[last] - length <= span:
            near.update(hist[lengths[last]])
            n_near += size[last]
            last += 1
        while length - lengths[first] > span:
            _take_out(near, hist[lengths[first]])
            n_near -= size[first]
            first += 1
        if n_near >= window:
            merged: Mapping[int, int] = near
        else:
            counts = Counter(near)
            n = n_near
            low, high = first - 1, last
            while n < window and (low >= 0 or high < len(lengths)):
                d_low = length - lengths[low] if low >= 0 else math.inf
                d_high = lengths[high] - length if high < len(lengths) else math.inf
                nearest = min(d_low, d_high)
                if d_low == nearest:
                    counts.update(hist[lengths[low]])
                    n += size[low]
                    low -= 1
                if d_high == nearest:
                    counts.update(hist[lengths[high]])
                    n += size[high]
                    high += 1
            merged = counts
        out[length] = _typical_of_window(merged, ratio=ratio, start_share=start_share)
    return out


def find_low_reads(
    bins: Iterable[Bin],
    *,
    ratio: float = LOW_READS_RATIO,
    window: int = LOW_READS_WINDOW,
    span: int = LOW_READS_SPAN,
) -> LowReadsResult:
    """Mark bins with far fewer reads than is typical for their length.

    The bins of every sample and reference are taken together
    (:func:`typical_reads`); a bin is marked when ``reads * ratio`` is below
    the typical number for its length. Length is the length of the consensus
    sequence, so the rule does not depend on the gene, on introns or on where
    the 3' end lies on the reference.

    Not tested: bins without a known length, and a sample (per reference)
    with fewer than ``window`` bins.

    What the mark means depends on the library. Where molecules get tens to
    thousands of reads, a bin with a few reads is mostly a copy of another
    molecule, of its own or of another sample: in five genes of a PacBio run
    66 to 85% of the marked bins whose content could be tested (4sU-labelled
    molecules) had the content of a larger bin of the run, against 0.4 to
    3.2% of the bins that were not marked. The marked bins that also carry a
    copy or carry-over mark show how this is in a run: ``flag_bins`` writes
    their number per sample.
    """
    groups: dict[tuple[str, str, str], list[Bin]] = defaultdict(list)
    for b in bins:
        if b.length > 0:
            groups[(b.barcode, b.sample, b.ref)].append(b)
    marks: list[LowReads] = []
    typical: dict[tuple[str, str, str], dict[int, float]] = {}
    not_tested: dict[tuple[str, str, str], str] = {}
    for key in sorted(groups):
        members = groups[key]
        if len(members) < window:
            not_tested[key] = f"{len(members)} bins (needed: {window})"
            continue
        by_length = typical_reads(
            ((b.length, b.reads) for b in members), ratio=ratio, window=window, span=span
        )
        typical[key] = by_length
        marks.extend(
            LowReads(bin=b, typical=by_length[b.length])
            for b in members
            if b.reads * ratio < by_length[b.length]
        )
    marks.sort(key=lambda m: (m.bin.barcode, m.bin.sample, m.bin.read))
    return LowReadsResult(marks=marks, typical=typical, not_tested=not_tested)


@dataclass(frozen=True)
class LibraryRow:
    """One row of the library check (see :func:`library_check`).

    ``end_class`` is ``"all"`` or the range of 3' ends relative to the most
    common 3' end of the library, e.g. ``"+101 to +200"``.
    """

    barcode: str
    ref: str
    most_common_end3: int
    end_class: str
    bins: int
    reads: int
    share_of_reads: float
    median_reads_per_bin: float
    heavy_bins: int
    share_of_reads_in_heavy_bins: float


def library_check(
    bins: Iterable[Bin],
    *,
    heavy_reads: int = HEAVY_READS,
    class_width: int = END_CLASS_WIDTH,
) -> list[LibraryRow]:
    """How the reads of each library are spread over its molecules.

    Per barcode and reference: one row for all bins, then one row per class
    of 3' end (``class_width`` bases wide, counted from the most common 3'
    end of the library). Each row gives the bins, their reads, the median
    reads per bin, and the bins with at least ``heavy_reads`` reads with
    their share of the reads.

    What to look for: if the median reads per bin rises with the 3' end
    (longer molecules), the library preparation favoured long products; a
    large share of the reads in a few heavily read bins means sequencing
    spent on few molecules, and those bins are the source of copies and
    carry-over.
    """
    groups: dict[tuple[str, str], list[Bin]] = defaultdict(list)
    for b in bins:
        groups[(b.barcode, b.ref)].append(b)

    def row(
        barcode: str, ref: str, mode: int, label: str, members: list[Bin], total: int
    ) -> LibraryRow:
        reads = sum(b.reads for b in members)
        heavy = [b for b in members if b.reads >= heavy_reads]
        return LibraryRow(
            barcode=barcode,
            ref=ref,
            most_common_end3=mode,
            end_class=label,
            bins=len(members),
            reads=reads,
            share_of_reads=reads / total if total else 0.0,
            median_reads_per_bin=float(statistics.median(b.reads for b in members)),
            heavy_bins=len(heavy),
            share_of_reads_in_heavy_bins=sum(b.reads for b in heavy) / reads if reads else 0.0,
        )

    rows: list[LibraryRow] = []
    for barcode, ref in sorted(groups):
        members = groups[(barcode, ref)]
        ends = Counter(b.end3 for b in members)
        # most common 3' end; the smaller position decides between equals
        mode = min(ends, key=lambda e: (-ends[e], e))
        total = sum(b.reads for b in members)
        rows.append(row(barcode, ref, mode, "all", members, total))
        classes: dict[int, list[Bin]] = defaultdict(list)
        for b in members:
            classes[math.ceil((b.end3 - mode) / class_width)].append(b)
        for k in sorted(classes):
            low, high = (k - 1) * class_width + 1, k * class_width
            rows.append(row(barcode, ref, mode, f"{low:+d} to {high:+d}", classes[k], total))
    return rows
