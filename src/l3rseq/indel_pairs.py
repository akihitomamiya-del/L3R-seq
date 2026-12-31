"""Repair of insertion + deletion pairs made by a conversion next to an editing site.

Step 09 option ``--repair-indel-pairs`` (off by default). Meant for runs with
4sU labelling (``--count-pattern TC``).

What goes wrong at the mapping step: where an editing site neighbours a U, a
molecule that is edited at the site (C to U) and carries a 4sU conversion
(U read as C) next to it reads like the reference shifted by one or two
bases. Example (reference, then a molecule edited at both C and with the U
between them converted)::

    reference  G T T T C T C G
    molecule   G T T T T C T G      true reading: 3 mismatches

minimap2 aligns such a stretch with one inserted and one deleted base instead
of three mismatches. The edited sites then read as reference C or as deleted,
and the conversion is not recorded: labelled molecules look less edited than
they are, the more so the more conversions they carry.

The repair re-reads such a stretch without gaps (read base i against
reference base i) and accepts the new reading only when every mismatch in it
is explained by editing or labelling alone:

* a mismatch of the count pattern (``TC``), at any position, or
* a mismatch listed in the editing-site list of the sample (step 08, or
  ``--var``).

Two forms are handled:

* **pair**: an insertion and a deletion of the same length, neighbours among
  the indels of the CIGAR, with only aligned bases between them and at most
  ``max_distance`` reference bases apart;
* **read start**: one insertion or deletion within ``start_window`` reference
  bases of the alignment start. Its partner fell off the read start. The read
  bases before it are shifted by its length, which moves the alignment start;
  accepted with at most ``start_max_mismatches`` mismatches. Bases that the
  aligner had soft-clipped in front of the misplaced start are put back into
  the alignment when, read without gaps, they are explained in the same way
  (in practice they match the reference).

Everything else in the alignment is left as mapped. The module is pure: no
pysam, no files.
"""

from __future__ import annotations

import re
from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass

_CIGAR_OP_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_ALIGNED = frozenset({"M", "=", "X"})

#: Largest number of reference bases between the two indels of a pair.
MAX_DISTANCE = 15
#: A single indel this close to the alignment start is tried as the
#: read-start form.
START_WINDOW = 15
#: Largest number of mismatches accepted in a read-start window.
START_MAX_MISMATCHES = 4
#: An editing site belongs to the list of the run when at least this share of
#: the samples that have a site list carry it.
RUN_SITE_MIN_SHARE = 0.5


def sites_of_the_run(
    sample_lists: Iterable[frozenset[str]], min_share: float = RUN_SITE_MIN_SHARE,
    *, include_empty: bool = False,
) -> frozenset[str]:
    """Editing sites that at least ``min_share`` of the samples list.

    The repair accepts a C-to-U mismatch only at a listed editing site. The
    list of a sample comes from that sample alone (step 08), so a sample with
    few molecules lists few sites and its reads would not be repaired. The
    sites shared by the samples of the run fill that gap; a site that only
    one or two samples list (noise at the frequency threshold) is not shared.

    Repair historically uses only nonempty lists. The optional end walk
    passes include_empty=True to count every sample with a mapped SAM.
    Sharing requires at least two eligible samples.
    """
    lists = [sites for sites in sample_lists if sites or include_empty]
    if len(lists) < 2:
        return frozenset()
    count: Counter[str] = Counter()
    for sites in lists:
        count.update(sites)
    return frozenset(site for site, n in count.items() if n >= min_share * len(lists))


@dataclass(frozen=True)
class RepairWindow:
    """One stretch that was re-read without gaps.

    Attributes:
        ref_start: First reference base of the stretch (1-based).
        ref_end: Last reference base of the stretch (1-based, inclusive).
        kind: ``"pair"`` or ``"start"``.
        mismatches: The mismatches of the new reading, as
            ``"<pos><ref><read>"`` strings (the format of the VR tag).
    """

    ref_start: int
    ref_end: int
    kind: str
    mismatches: tuple[str, ...]


@dataclass(frozen=True)
class IndelRepair:
    """Result of :func:`repair_indel_pairs`.

    ``cigar`` and ``aln_start`` are the input values when ``windows`` is
    empty.
    """

    cigar: str
    aln_start: int
    windows: tuple[RepairWindow, ...]


@dataclass(frozen=True)
class _Indel:
    token: int  # index in the list of CIGAR operations
    op: str
    length: int
    ref_pos: int  # 1-based reference position where the indel starts
    read_pos: int  # 0-based read position where the indel starts


def _window_mismatches(
    read_seq: str, ref_seq: str, ref_start: int, read_start: int, n: int
) -> list[tuple[int, str, str]] | None:
    """Mismatches of a gapless reading, or None if it runs off either sequence."""
    if n <= 0 or ref_start < 1 or read_start < 0:
        return None
    read_part = read_seq[read_start : read_start + n].upper()
    ref_part = ref_seq[ref_start - 1 : ref_start - 1 + n]
    if len(read_part) != n or len(ref_part) != n:
        return None
    return [
        (ref_start + j, ref_part[j], read_part[j])
        for j in range(n)
        if read_part[j] != ref_part[j]
    ]


def _all_explained(
    mismatches: list[tuple[int, str, str]],
    known_variants: frozenset[str],
    count_pattern: str,
) -> bool:
    return all(
        (ref + read == count_pattern) or (f"{pos}{ref}{read}" in known_variants)
        for pos, ref, read in mismatches
    )


def _join(ops: list[tuple[int, str]]) -> str:
    """CIGAR string of ``ops``; neighbouring M operations are joined."""
    out: list[tuple[int, str]] = []
    for length, op in ops:
        if length == 0:
            continue
        if out and op == "M" and out[-1][1] == "M":
            out[-1] = (out[-1][0] + length, "M")
        else:
            out.append((length, op))
    return "".join(f"{length}{op}" for length, op in out)


def repair_indel_pairs(
    *,
    cigar_str: str,
    read_seq: str,
    aln_start: int,
    ref_seq: str,
    known_variants: frozenset[str],
    count_pattern: str,
    max_distance: int = MAX_DISTANCE,
    start_window: int = START_WINDOW,
    start_max_mismatches: int = START_MAX_MISMATCHES,
) -> IndelRepair:
    """Re-read conversion-made insertion + deletion pairs of one alignment.

    Args:
        cigar_str: CIGAR of the alignment as mapped (step 07).
        read_seq: Read sequence, soft-clipped bases included.
        aln_start: 1-based alignment start (SAM POS).
        ref_seq: Sequence the read is aligned to (uppercase).
        known_variants: Editing sites of the sample as ``"<pos><ref><alt>"``
            strings (1-based positions), e.g. ``"552CT"``.
        count_pattern: Conversion pattern, e.g. ``"TC"``; ``""`` if none
            (then only listed editing sites can explain a mismatch).
        max_distance: See module text.
        start_window: See module text.
        start_max_mismatches: See module text.

    Returns:
        :class:`IndelRepair` with the new CIGAR, the new alignment start
        (changed only by the read-start form) and the accepted windows.
    """
    unchanged = IndelRepair(cigar=cigar_str, aln_start=aln_start, windows=())
    if "I" not in cigar_str and "D" not in cigar_str:
        return unchanged
    ops = [(int(length), op) for length, op in _CIGAR_OP_RE.findall(cigar_str)]
    conversion = count_pattern.strip()[:2]
    if len(conversion) < 2:
        conversion = ""

    # Walk the CIGAR: where does every insertion and deletion start?
    indels: list[_Indel] = []
    ref_pos, read_pos = aln_start, 0
    for token, (length, op) in enumerate(ops):
        if op in _ALIGNED:
            ref_pos += length
            read_pos += length
        elif op == "S":
            read_pos += length
        elif op == "I":
            indels.append(_Indel(token, op, length, ref_pos, read_pos))
            read_pos += length
        elif op == "D":
            indels.append(_Indel(token, op, length, ref_pos, read_pos))
            ref_pos += length
        elif op == "N":
            ref_pos += length
    if not indels:
        return unchanged

    # (first token, last token, length of the M that replaces them)
    edits: list[tuple[int, int, int]] = []
    windows: list[RepairWindow] = []
    used: set[int] = set()

    # Form 1: insertion + deletion of the same length, neighbours.
    i = 0
    while i < len(indels) - 1:
        first, second = indels[i], indels[i + 1]
        between_aligned = all(
            ops[t][1] in _ALIGNED for t in range(first.token + 1, second.token)
        )
        if (
            first.op != second.op
            and first.length == second.length
            and between_aligned
            and 0 <= second.ref_pos - first.ref_pos <= max_distance + first.length
        ):
            start = first.ref_pos
            end = (
                second.ref_pos + second.length - 1
                if first.op == "I"
                else second.ref_pos - 1
            )
            n = end - start + 1
            mismatches = _window_mismatches(read_seq, ref_seq, start, first.read_pos, n)
            if mismatches is not None and _all_explained(
                mismatches, known_variants, conversion
            ):
                edits.append((first.token, second.token, n))
                windows.append(
                    RepairWindow(
                        ref_start=start,
                        ref_end=end,
                        kind="pair",
                        mismatches=tuple(f"{p}{g}{r}" for p, g, r in mismatches),
                    )
                )
                used.update((i, i + 1))
                i += 2
                continue
        i += 1

    # Form 2: one indel just after the alignment start.
    new_start = aln_start
    head = indels[0]
    lead = 0
    while lead < len(ops) and ops[lead][1] in ("S", "H"):
        lead += 1
    left_clip = sum(length for length, op in ops[:lead] if op == "S")
    only_aligned_before = lead < head.token and all(
        ops[t][1] in _ALIGNED for t in range(lead, head.token)
    )
    if (
        0 not in used
        and only_aligned_before
        and head.ref_pos - aln_start <= start_window
    ):
        n_before = head.read_pos - left_clip
        if head.op == "D":
            # the bases before the deletion move right by its length
            start, n = aln_start + head.length, n_before
        else:
            # with the inserted bases they move left by its length
            start, n = aln_start - head.length, n_before + head.length
        mismatches = _window_mismatches(read_seq, ref_seq, start, left_clip, n)
        if (
            mismatches is not None
            and len(mismatches) <= start_max_mismatches
            and _all_explained(mismatches, known_variants, conversion)
        ):
            first_token = lead
            # The aligner had clipped the bases before the misplaced start.
            # Read without gaps they continue the alignment upstream: they
            # are put back when they are explained in the same way.
            if left_clip > 0 and ops[lead - 1][1] == "S":
                clipped = _window_mismatches(
                    read_seq, ref_seq, start - left_clip, 0, left_clip
                )
                if (
                    clipped is not None
                    and len(clipped) + len(mismatches) <= start_max_mismatches
                    and _all_explained(clipped, known_variants, conversion)
                ):
                    first_token = lead - 1
                    start -= left_clip
                    n += left_clip
                    mismatches = clipped + mismatches
            edits.append((first_token, head.token, n))
            windows.append(
                RepairWindow(
                    ref_start=start,
                    ref_end=start + n - 1,
                    kind="start",
                    mismatches=tuple(f"{p}{g}{r}" for p, g, r in mismatches),
                )
            )
            new_start = start

    if not edits:
        return unchanged
    for first_token, last_token, n in sorted(edits, reverse=True):
        ops[first_token : last_token + 1] = [(n, "M")]
    windows.sort(key=lambda w: w.ref_start)
    return IndelRepair(cigar=_join(ops), aln_start=new_start, windows=tuple(windows))
