"""Orchestrator for L3Rseq step 09 tail correction (Phase 1b rewrite).

Replaces the bash step 09 (``09_tail_correct.sh`` + subscripts 09a/09c/09d/
09e/09f). Its per-read subprocess loop became an in-process pysam iteration.

The bash scripts were removed from the repository after v1.2.1. Comments of
the form ``legacy/09_tail_correct.sh@v1.2.1:LINE`` in this package point to
them as they are at tag v1.2.1 (folder ``scripts/legacy/``), for readers who
want to compare the two implementations. Note that the bash version predates
two fixes made here only: the N-aware 3' end (7d75e68) and the per-sequence
reference lookup.

Architecture:

- :func:`compute_correction` is a pure function taking strings and
  algorithm-module results, returning a :class:`CorrectionResult`. No
  pysam, no I/O — fully unit-testable.
- :func:`tail_correct_sample` is the pysam wrapper for one sample:
  opens the input SAM, runs a BLAST pre-pass, iterates reads, and
  writes corrected + chimeric output BAMs.
- :func:`tail_correct_directory` iterates ``{barcode}/{rpi}/`` samples.
- :func:`main` is the CLI entry point (``python -m l3rseq.tail_correct``).
"""

from __future__ import annotations

import argparse
import json
import logging
import re
import shutil
import sys
import tempfile
from collections.abc import Mapping
from dataclasses import dataclass
from enum import Enum
from pathlib import Path

import pysam

from l3rseq import records
from l3rseq.blast import BatchBlastResult, BlastError, run_batch_blast
from l3rseq.cigar import extend_cigar_left, leading_softclip, parse_cigar, rebuild_cigar
from l3rseq.indel_pairs import RepairWindow, repair_indel_pairs, sites_of_the_run
from l3rseq.splice import Intron, check_splice, convert_intron_d_to_n, parse_introns
from l3rseq.tags import Step09TagValues, TagTuple, build_tags
from l3rseq.variants import call_variants
from l3rseq.walk import (
    WALK_CONVERSION,
    WALK_MATCH,
    EndWalk,
    conversion_limit,
    walk_correction,
    walk_end,
)

_LOG = logging.getLogger("l3rseq.tail_correct")

# ATGC-tail regex matching bash `grep -Eio "[ATGC]{N}$"` — case-insensitive
# but preserves original case in the captured text (matches -o behavior).
_ATGC_TAIL_RE = re.compile(r"^[ATGCatgc]+$")

#: M-op length extractor, matches ``grep -Eo '[0-9]+M'`` in the bash
#: per-read worker (``legacy/09_tail_correct.sh@v1.2.1:213``).
_M_OP_RE = re.compile(r"(\d+)M")
_N_OP_RE = re.compile(r"(\d+)N")


class ReadKind(Enum):
    """Classification of a processed read."""

    CORRECTED = "corrected"
    CHIMERIC = "chimeric"


@dataclass(frozen=True)
class CorrectionResult:
    """Result of :func:`compute_correction`.

    Attributes:
        kind: Whether the read goes to the corrected or chimeric output.
        new_cigar: CIGAR string to set on the output read. For chimeric
            reads, this is the original CIGAR (unchanged).
        tags: Step-09 SAM tags as pysam tuples. For chimeric reads, an
            empty list (tags are stripped — matches the bash
            ``cut -f1-11`` at ``legacy/09_tail_correct.sh@v1.2.1:175``).
        new_aln_start: 1-based alignment start to set on the output read.
            Differs from the input only when the indel-pair repair moved the
            read start (``--repair-indel-pairs``, read-start form).
        indel_windows: Stretches re-read without gaps by the indel-pair
            repair; empty when the option is off or nothing was repaired.
        restored_5p: Bases put back from the 5' soft clip
            (``--restore-clipped-ends``); 0 when the option is off.
        restored_3p: Bases the walk moved from the 3' soft clip into the
            alignment (with or without the option).
        differences_5p: Mismatches tolerated among the 5' bases put back.
        differences_3p: Mismatches tolerated among the 3' bases moved
            (filled only with ``--restore-clipped-ends``).
    """

    kind: ReadKind
    new_cigar: str
    tags: list[TagTuple]
    new_aln_start: int | None = None
    indel_windows: tuple[RepairWindow, ...] = ()
    restored_5p: int = 0
    restored_3p: int = 0
    differences_5p: tuple[str, ...] = ()
    differences_3p: tuple[str, ...] = ()
    restore_notes: tuple[str, ...] = ()


@dataclass(frozen=True)
class SampleStats:
    """Summary stats for one sample's tail correction run."""

    total_reads: int
    corrected_reads: int
    chimeric_reads: int
    blast_queries: int
    repaired_reads: int = 0
    #: Reads with a cDNA hit that were kept in the corrected output and
    #: marked TL=2 (``--keep-chimeric``); 0 when the option is off.
    kept_chimeric_reads: int = 0
    #: ``--restore-clipped-ends``: reads with bases put back at the 5' end,
    #: reads whose 3' walk tolerated a conversion; 0 when the option is off.
    restored_5p_reads: int = 0
    restored_3p_conversion_reads: int = 0


# ============================================================================
# Pure computation (no pysam, no I/O) — unit-testable with strings only
# ============================================================================


def _sum_m_ops(cigar_str: str) -> int:
    """Sum the lengths of all M operations in a CIGAR string.

    Matches ``legacy/09_tail_correct.sh@v1.2.1:213`` and
    ``09d_rebuild_cigar.sh:16`` which use
    ``grep -Eo '[0-9]+M' | grep -Eo '[0-9]+' | awk '{a+=$1}'``.
    """
    return sum(int(m) for m in _M_OP_RE.findall(cigar_str))


def _sum_n_ops(cigar_str: str) -> int:
    """Sum the lengths of all N (skipped-reference, intron) operations.

    N advances the reference like D. minimap2's splice presets (``splice``,
    ``splice:hq``) write introns as N in the step-07 CIGAR, so the reference
    span of such an alignment is M + D + N. (The default ``lr:hq`` writes long
    deletions as D; annotated ones are converted to N only after the metrics
    below are computed from the original D lengths.)
    """
    return sum(int(n) for n in _N_OP_RE.findall(cigar_str))


def _extract_rightclip_seq(query_sequence: str, new_tail_s: int) -> str:
    """Extract the remaining right-clip nucleotides.

    Matches ``legacy/09_tail_correct.sh@v1.2.1:222-223``::

        rightclip_seq_new=$(echo "$seq" | grep -Eio "[ATGC]{$N}$" || true)

    Returns the last ``new_tail_s`` characters of the read sequence IF
    they are all in ``[ATGCatgc]``; otherwise returns an empty string
    (matching the bash ``|| true`` fallthrough on grep miss).
    """
    if new_tail_s <= 0:
        return ""
    tail = query_sequence[-new_tail_s:]
    if _ATGC_TAIL_RE.match(tail):
        return tail
    return ""


def compute_correction(
    *,
    cigar_str: str,
    query_seq: str,
    aln_start: int,
    ref_seq: str,
    known_variants: frozenset[str],
    pattern: str,
    count_pattern: str,
    introns: list[Intron],
    blast_chrm_hit: bool = False,
    blast_cdna_hit: bool = False,
    repair_indels: bool = False,
    repair_variants: frozenset[str] | None = None,
    keep_chimeric: bool = False,
    restore_ends: bool = False,
    walk_variants: frozenset[str] | None = None,
    reverse_strand: bool = False,
    exclude_conversions: frozenset[str] = frozenset(),
) -> CorrectionResult:
    """Compute the step-09 correction for a single read.

    Pure function: given the strings and values from a SAM record, applies
    the walk / splice / variant algorithms from the :mod:`l3rseq.cigar`,
    :mod:`walk`, :mod:`variants`, :mod:`splice` modules and returns the
    new CIGAR plus the 13 step-09 SAM tags.

    Mirrors the per-read body of ``legacy/09_tail_correct.sh@v1.2.1:93-240``.

    Args:
        cigar_str: The read's CIGAR string (from SAM field 6).
        query_seq: The read's nucleotide sequence (from SAM field 10).
        aln_start: 1-based alignment start (from SAM field 4 / pysam
            ``read.reference_start + 1``).
        ref_seq: Pre-loaded reference sequence as a single string.
        known_variants: Editing-variant mismatch strings to tolerate
            during walk correction.
        pattern: Primary editing pattern(s), comma-separated
            (e.g., ``"CT"``).
        count_pattern: Optional secondary count pattern (e.g., ``"TC"``).
        introns: Annotated introns for splice detection; empty list to
            skip the splice step entirely.
        blast_chrm_hit: True if this read's right-clip hit the ChrM
            BLAST DB (translocation → TL=1).
        blast_cdna_hit: True if this read's right-clip hit the cDNA
            BLAST DB (chimera with another RNA → route to chimeric
            output, or with ``keep_chimeric`` keep the read and mark TL=2).
        repair_indels: Re-read insertion + deletion pairs made by a
            conversion next to an editing site before anything else is
            computed (:mod:`l3rseq.indel_pairs`). Off by default: the
            alignment is then used as mapped.
        repair_variants: Editing sites the repair may use to explain a
            mismatch; ``None`` = ``known_variants``. The walk into the 3'
            clip always uses ``known_variants``.
        keep_chimeric: Treat a read with a cDNA hit like any other read
            (same CIGAR, 3' end, tail and tags as without BLAST) and mark it
            with TL=2 instead of setting it aside. Off by default.
        restore_ends: Put back ends that the aligner clipped at a conversion
            (:func:`l3rseq.walk.walk_end`): the walk into the 3' clip also
            tolerates a mismatch of ``count_pattern`` and restores bases up
            to the last one that fits the reference; a 5' clip that fits the
            reference as a whole is put back and the alignment start moves.
            A walk that needs more conversions than the molecule makes
            credible (:func:`l3rseq.walk.conversion_limit`) is done without
            conversions.
            Conversions need exact non-A support. Walks entering annotated
            introns are withheld. Adds r5 and r3 (-1 on reverse alignments).
            Off by default: the walk is then
            :func:`l3rseq.walk.walk_correction` and a 5' clip is left alone.
        walk_variants: Editing sites the walks of ``restore_ends`` may use;
            ``None`` = ``known_variants``.
        reverse_strand: The read is aligned to the minus strand. Its right
            clip is the 5' end of the molecule and a conversion reads as the
            complement, so ``restore_ends`` changes nothing for it (the walk
            is the one used without the option).
        exclude_conversions: Natural variants on this contig, omitted from
            SC and from the number of conversions supporting a longer walk.

    Returns:
        :class:`CorrectionResult` with the new CIGAR and tag set.
    """
    # cDNA hit → chimera with another RNA. Strip tags, return as-is. Matches
    # legacy/09_tail_correct.sh@v1.2.1:172-177. With keep_chimeric the read
    # goes on like any other and is only marked (TL=2, below).
    if blast_cdna_hit and not keep_chimeric:
        return CorrectionResult(
            kind=ReadKind.CHIMERIC,
            new_cigar=cigar_str,
            tags=[],
        )

    # Optional: indel pairs made by a conversion next to an editing site are
    # re-read without gaps. Everything below then works on the repaired
    # alignment (CIGAR and, for the read-start form, alignment start).
    indel_windows: tuple[RepairWindow, ...] = ()
    if repair_indels:
        repair = repair_indel_pairs(
            cigar_str=cigar_str,
            read_seq=query_seq,
            aln_start=aln_start,
            ref_seq=ref_seq,
            known_variants=known_variants if repair_variants is None else repair_variants,
            count_pattern=count_pattern,
        )
        cigar_str, aln_start = repair.cigar, repair.aln_start
        indel_windows = repair.windows

    # Optional: a 5' clip that fits the reference as a whole is put back.
    # Done before everything else, like the repair: the alignment start moves.
    new_walk = restore_ends and not reverse_strand
    sites = known_variants if walk_variants is None else walk_variants
    notes = ["reverse_unsupported"] if restore_ends and reverse_strand else []
    conversion = count_pattern.strip()[:2]

    def without_conversions() -> frozenset[str]:
        # Do not rescue a rejected conversion as an edit during fallback.
        return frozenset(s for s in sites if not s.endswith(conversion))

    restored_5p = 0
    differences_5p: tuple[str, ...] = ()
    # Conversions of the alignment as it stands before the walks: a restored
    # end may hold one more (conversion_limit). Counted only when needed.
    mapped_cigar, mapped_start = cigar_str, aln_start
    elsewhere: list[int] = []

    def credible(walk: EndWalk, clip: str, *, five_prime: bool = False) -> bool:
        # A poly(A) tail or an edited site alone cannot verify a conversion.
        # At the 3' end require an exact non-A beyond the last conversion.
        # The 5' walk always requires the entire clip to fit.
        if walk.conversions:
            bases = clip[::-1] if five_prime else clip
            kinds = walk.kinds[:walk.restored]
            start = 0 if five_prime else kinds.rindex(WALK_CONVERSION) + 1
            if not any(
                kinds[i] == WALK_MATCH and bases[i].upper() in "CGT"
                for i in range(start, len(kinds))
            ):
                notes.append("ambiguous_5p" if five_prime else "ambiguous_3p")
                return False
        if walk.conversions < 2:
            return True
        if not elsewhere:
            elsewhere.append(
                call_variants(
                    query_seq, mapped_cigar, ref_seq, mapped_start, pattern, count_pattern,
                    exclude_conversions=exclude_conversions,
                ).sc
            )
        if walk.conversions > conversion_limit(elsewhere[0]):
            notes.append("conversion_limit_5p" if five_prime else "conversion_limit_3p")
            return False
        return True

    def enters_intron(start: int, end: int) -> bool:
        # Intersect the newly aligned interval (0-based half-open) with
        # annotations. A contiguous walk cannot resolve a terminal splice.
        return any(start < intron.end and end > intron.start for intron in introns)

    if new_walk:
        left_clip = leading_softclip(cigar_str)
        if left_clip:
            walk5 = walk_end(
                ref_seq,
                aln_start - 1,
                query_seq[:left_clip],
                sites,
                count_pattern,
                five_prime=True,
            )
            if not credible(walk5, query_seq[:left_clip], five_prime=True):
                walk5 = walk_end(
                    ref_seq, aln_start - 1, query_seq[:left_clip],
                    without_conversions(), five_prime=True,
                )
            if walk5.restored and enters_intron(aln_start - 1 - walk5.restored, aln_start - 1):
                notes.append("intron_5p")
            elif walk5.restored:
                cigar_str = extend_cigar_left(cigar_str, walk5.restored)
                aln_start -= walk5.restored
                restored_5p, differences_5p = walk5.restored, walk5.differences

    parsed = parse_cigar(cigar_str)
    rightclip_n = parsed.rightclip_n
    total_m = parsed.total_m
    total_d = parsed.total_d
    # Introns already written as N by a splice-aware aligner; without them the
    # 3' end and the walk start would land upstream by the intron length.
    total_n = _sum_n_ops(cigar_str)

    # TL: 1 = right clip found in the organelle database, 2 = found in the
    # cDNA database and kept (keep_chimeric). The organelle search comes
    # first and a read with a hit there is not searched again (blast.py).
    translocation = 1 if blast_chrm_hit else 2 if blast_cdna_hit else 0

    if rightclip_n == 0:
        result = _compute_no_clip(
            cigar_str=cigar_str,
            query_seq=query_seq,
            aln_start=aln_start,
            ref_seq=ref_seq,
            total_m=total_m,
            total_d=total_d,
            total_n=total_n,
            rightclip_n=rightclip_n,
            translocation=translocation,
            pattern=pattern,
            count_pattern=count_pattern,
            exclude_conversions=exclude_conversions,
            introns=introns,
            restored_5p=(-1 if reverse_strand else restored_5p) if restore_ends else None,
        )
        return CorrectionResult(
            kind=result.kind,
            new_cigar=result.new_cigar,
            tags=result.tags,
            new_aln_start=aln_start,
            indel_windows=indel_windows,
            restored_5p=restored_5p,
            differences_5p=differences_5p,
            restore_notes=tuple(notes),
        )

    # With right-clip: walk correct
    rightclip_seq = query_seq[-rightclip_n:]
    # Ref position of the first clipped base (1-based) — matches
    # legacy/09_tail_correct.sh@v1.2.1:184, plus N (the bash version predates
    # splice-preset input).
    ref_position = aln_start - 1 + total_m + total_d + total_n + 1
    differences_3p: tuple[str, ...] = ()
    if new_walk:
        walk3 = walk_end(ref_seq, ref_position, rightclip_seq, sites, count_pattern)
        if not credible(walk3, rightclip_seq):
            walk3 = walk_end(ref_seq, ref_position, rightclip_seq, without_conversions())
        match_counter, differences_3p = walk3.restored, walk3.differences
        if match_counter and enters_intron(ref_position - 1, ref_position - 1 + match_counter):
            notes.append("intron_3p")
            match_counter, differences_3p = 0, ()
    else:
        match_counter = walk_correction(
            ref_seq, ref_position, rightclip_seq, known_variants
        )

    new_cigar, new_tail_s = rebuild_cigar(cigar_str, match_counter)
    if new_cigar == cigar_str:
        # nothing moved (also: a CIGAR that does not end in <n>M<m>S)
        match_counter, differences_3p = 0, ()

    # Call variants on the read sequence using the corrected CIGAR
    variants = call_variants(
        query_seq, new_cigar, ref_seq, aln_start, pattern, count_pattern,
        exclude_conversions=exclude_conversions,
    )

    # Splice check + D→N conversion on the corrected CIGAR
    splice_result = None
    final_cigar = new_cigar
    if introns:
        splice_result = check_splice(new_cigar, aln_start, introns)
        final_cigar = convert_intron_d_to_n(new_cigar, aln_start, introns)

    # Metrics use post-splice new_total_m + ORIGINAL total_d + N (matches
    # legacy/09_tail_correct.sh@v1.2.1:213-216).
    new_total_m = _sum_m_ops(final_cigar)
    terminus = aln_start - 1 + new_total_m + total_d + total_n
    matched_length = new_total_m + total_d + total_n
    doublesorter = terminus * 10000 + new_tail_s

    remaining_clip_seq = _extract_rightclip_seq(query_seq, new_tail_s)

    values = Step09TagValues(
        terminus=terminus,
        remaining_clip_n=new_tail_s,
        remaining_clip_seq=remaining_clip_seq,
        translocation=translocation,
        doublesorter=doublesorter,
        ec=variants.ec,
        sc=variants.sc if count_pattern else None,
        nc=variants.nc,
        matched_length=matched_length,
        variants_str=variants.variants_str,
        splice=splice_result,
        restored_5p=(-1 if reverse_strand else restored_5p) if restore_ends else None,
        restored_3p=(-1 if reverse_strand else match_counter) if restore_ends else None,
    )
    return CorrectionResult(
        kind=ReadKind.CORRECTED,
        new_cigar=final_cigar,
        tags=build_tags(values),
        new_aln_start=aln_start,
        indel_windows=indel_windows,
        restored_5p=restored_5p,
        restored_3p=match_counter,
        differences_5p=differences_5p,
        differences_3p=differences_3p,
        restore_notes=tuple(notes),
    )


def _compute_no_clip(
    *,
    cigar_str: str,
    query_seq: str,
    aln_start: int,
    ref_seq: str,
    total_m: int,
    total_d: int,
    total_n: int,
    rightclip_n: int,
    translocation: int,
    pattern: str,
    count_pattern: str,
    exclude_conversions: frozenset[str],
    introns: list[Intron],
    restored_5p: int | None = None,
) -> CorrectionResult:
    """No-right-clip fast path. Matches legacy/09_tail_correct.sh@v1.2.1:114-152.

    ``restored_5p`` is None when ``--restore-clipped-ends`` is off (no r5 / r3
    tag), else the number of bases put back at the 5' end (r3 is then 0).
    """
    variants = call_variants(
        query_seq, cigar_str, ref_seq, aln_start, pattern, count_pattern,
        exclude_conversions=exclude_conversions,
    )

    splice_result = None
    final_cigar = cigar_str
    if introns:
        splice_result = check_splice(cigar_str, aln_start, introns)
        final_cigar = convert_intron_d_to_n(cigar_str, aln_start, introns)

    # Metrics use ORIGINAL total_m + total_d + N (no walk happened)
    terminus = aln_start - 1 + total_m + total_d + total_n
    matched_length = total_m + total_d + total_n
    doublesorter = terminus * 10000 + rightclip_n  # rightclip_n == 0 here

    values = Step09TagValues(
        terminus=terminus,
        remaining_clip_n=rightclip_n,
        remaining_clip_seq="",
        translocation=translocation,
        doublesorter=doublesorter,
        ec=variants.ec,
        sc=variants.sc if count_pattern else None,
        nc=variants.nc,
        matched_length=matched_length,
        variants_str=variants.variants_str,
        splice=splice_result,
        restored_5p=restored_5p,
        restored_3p=restored_5p if restored_5p in (None, -1) else 0,
    )
    return CorrectionResult(
        kind=ReadKind.CORRECTED,
        new_cigar=final_cigar,
        tags=build_tags(values),
    )


# ============================================================================
# pysam I/O wrapper
# ============================================================================


def _load_reference(ref_file: Path) -> dict[str, str]:
    """Load a reference FASTA as ``{sequence name: uppercase sequence}``.

    Each read is later compared with the sequence it is aligned to
    (``read.reference_name``). Up to v1.2.1 all sequences were joined into
    one string while read positions stay relative to their own sequence, so
    with more than one sequence in the FASTA every read on the second and
    later sequences was compared with bases of the first one.
    """
    with pysam.FastaFile(str(ref_file)) as fasta:
        return {name: fasta.fetch(name).upper() for name in fasta.references}


def _load_variants(var_file: Path | None) -> frozenset[str]:
    """Load editing variants into a frozenset of mismatch strings.

    Each line is a mismatch string of the form ``"123CT"``. Multi-contig
    references require a CHROM column before it, separated by a tab.
    """
    if var_file is None or not var_file.is_file():
        return frozenset()
    variants: set[str] = set()
    with var_file.open() as fh:
        for raw in fh:
            line = raw.strip()
            if line and not line.startswith("#"):
                variants.add(line)
    return frozenset(variants)


def _sample_var_file(
    var_file: Path | None, variants_dir: Path | None, bname: str, rpi_name: str
) -> Path | None:
    """Variant file of one sample: ``--var`` if given, else the step-08 list."""
    if var_file is not None and var_file.is_file():
        return var_file
    if variants_dir is not None:
        candidate = variants_dir / bname / rpi_name / "observed_variants.txt"
        if candidate.is_file():
            return candidate
    return var_file


def _site_order(site: str) -> tuple[int, str]:
    """Sort key for ``"<pos><ref><alt>"`` strings: by position."""
    digits = "".join(ch for ch in site.split("\t")[-1] if ch.isdigit())
    return (int(digits) if digits else 0, site)


def _contig_sites(
    sites: frozenset[str], references: Mapping[str, str], option: str = "--var",
) -> dict[str, frozenset[str]]:
    """Keep step-08 CHROM through cohort voting, then index by reference."""
    grouped: dict[str, set[str]] = {}
    for entry in sites:
        name, sep, site = entry.partition("\t")
        if not sep:
            if len(references) != 1:
                raise ValueError(
                    f"Ambiguous site {entry!r}: multi-contig references need "
                    f"CHROM<TAB>site. Use contig-qualified sites for {option}."
                )
            name, site = next(iter(references)), entry
        if name not in references:
            raise ValueError(f"Unknown contig {name!r} in variant list")
        grouped.setdefault(name, set()).add(site)
    return {name: frozenset(values) for name, values in grouped.items()}


def _load_conversion_mask(
    path: Path, references: Mapping[str, str], count_pattern: str,
) -> dict[str, frozenset[str]]:
    """Validate a user-supplied list of natural substitutions before correction."""
    pattern = count_pattern.strip()
    if not re.fullmatch("[ACGT]{2}", pattern) or pattern[0] == pattern[1]:
        raise ValueError("--exclude-conversions requires a substitution in --count-pattern")
    try:
        lines = path.read_text().splitlines()
    except OSError as exc:
        raise ValueError(f"Cannot read --exclude-conversions file: {exc}") from exc
    entries = frozenset(s for s in lines if s.strip() and not s.lstrip().startswith("#"))
    if not entries:
        raise ValueError(f"No sites in --exclude-conversions file {path}")
    grouped = _contig_sites(entries, references, "--exclude-conversions")
    for name, sites in grouped.items():
        for site in sites:
            match = re.fullmatch(r"([1-9][0-9]*)([ACGT]{2})", site)
            if not match or match[2] != pattern:
                raise ValueError(
                    f"{path}: expected a 1-based site ending in {pattern}, got {site!r}"
                )
            pos = int(match[1])
            if pos > len(references[name]) or references[name][pos - 1] != pattern[0]:
                raise ValueError(f"{path}: {name} {site} does not match the reference")
    return grouped


def _collect_blast_queries(
    input_sam_path: Path,
    clip_thresh: int,
) -> list[tuple[int, str]]:
    """First pass through the SAM: collect BLAST candidate queries.

    Returns a list of ``(read_idx, rightclip_seq)`` for reads with
    ``rightclip_n > clip_thresh``. ``read_idx`` is 1-based to match the
    bash ``Rightclip_<idx>`` numbering.
    """
    queries: list[tuple[int, str]] = []
    primaries: set[str] = set()
    with pysam.AlignmentFile(str(input_sam_path), "r") as fin:
        for idx, read in enumerate(fin, start=1):
            if read.flag & 0x904:
                continue
            if read.cigarstring is None or read.query_sequence is None:
                raise ValueError(f"Missing CIGAR or SEQ for mapped primary {read.query_name}")
            if "=" in read.cigarstring or "X" in read.cigarstring:
                raise ValueError(f"Extended CIGAR on {read.query_name}. Map without --eqx.")
            if not read.query_name or read.query_name in primaries:
                raise ValueError(f"Missing or duplicate primary name: {read.query_name}")
            primaries.add(read.query_name)
            parsed = parse_cigar(read.cigarstring)
            if parsed.rightclip_n > clip_thresh:
                clip_seq = read.query_sequence[-parsed.rightclip_n :]
                queries.append((idx, clip_seq))
    return queries


def _preserve_blast_outputs(
    blast_result: BatchBlastResult,
    output_dir: Path,
    prefix: str,
) -> None:
    """Copy raw BLAST outputs into the sample output dir for inspection.

    Matches ``legacy/09_tail_correct.sh@v1.2.1:461-469``.
    """
    for source, suffix in (
        (blast_result.query_fasta_path, "blast_rightclip_queries.fa"),
        (blast_result.chrm_raw_path, "blast_chrm_results.txt"),
        (blast_result.cdna_raw_path, "blast_cdna_results.txt"),
    ):
        dest = output_dir / f"{prefix}{suffix}"
        if source is None:
            dest.unlink(missing_ok=True)
        else:
            shutil.copy(source, dest)


#: Columns of ``<sample>_indel_repair.tsv`` (``--repair-indel-pairs``).
_REPAIR_HEADER = "\t".join(
    (
        "read",
        "pos_mapped",
        "cigar_mapped",
        "pos_repaired",
        "cigar_repaired",
        "windows",
        "kinds",
        "mismatches_in_windows",
    )
)


def _repair_row(
    qname: str, pos_mapped: int, cigar_mapped: str, result: CorrectionResult
) -> str:
    """One line of the repair table.

    ``cigar_repaired`` is the CIGAR written to the corrected BAM, i.e. after
    the repair AND the usual step-09 changes (3' clip walk, intron D to N).
    ``windows`` are the re-read stretches as ``start-end`` (1-based reference
    positions), ``kinds`` says ``pair`` or ``start`` for each, and
    ``mismatches_in_windows`` lists the mismatches of the new reading.
    """
    windows = result.indel_windows
    return "\t".join(
        (
            qname,
            str(pos_mapped),
            cigar_mapped,
            str(result.new_aln_start),
            result.new_cigar,
            ";".join(f"{w.ref_start}-{w.ref_end}" for w in windows),
            ";".join(w.kind for w in windows),
            ";".join(m for w in windows for m in w.mismatches),
        )
    )


#: Columns of ``<sample>_restored_ends.tsv`` (``--restore-clipped-ends``).
_RESTORED_HEADER = "\t".join(
    (
        "read",
        "pos_mapped",
        "cigar_mapped",
        "pos_out",
        "cigar_out",
        "restored_5p",
        "differences_5p",
        "restored_3p",
        "differences_3p",
        "pos_without_restoration",
        "cigar_without_restoration",
        "end3_without_restoration",
        "tail_without_restoration",
        "SC_without_restoration",
        "SC_change",
        "legacy_right_walk",
        "notes",
    )
)


def _restored_row(
    qname: str,
    pos_mapped: int,
    cigar_mapped: str,
    result: CorrectionResult,
    baseline: CorrectionResult,
) -> str:
    """One line of the table of restored ends.

    ``pos_out`` and ``cigar_out`` are what the corrected BAM holds (after the
    indel-pair repair, the walks and the intron D to N conversion).
    ``restored_5p`` / ``restored_3p`` are the bases moved from the soft clip
    into the alignment at that end, ``differences_*`` the mismatches tolerated
    among them (``<pos><ref><read>``).
    """
    before = {k: str(v) for k, v, _ in baseline.tags}
    after = {k: str(v) for k, v, _ in result.tags}
    notes = list(result.restore_notes)
    if baseline.indel_windows:
        notes.append("indel_repair")
    if result.new_cigar != baseline.new_cigar or result.new_aln_start != baseline.new_aln_start:
        notes.append("inferred_end")
    return "\t".join(
        (
            qname,
            str(pos_mapped),
            cigar_mapped,
            str(result.new_aln_start),
            result.new_cigar,
            after["r5"],
            ";".join(result.differences_5p),
            after["r3"],
            ";".join(result.differences_3p),
            str(baseline.new_aln_start),
            baseline.new_cigar,
            before["3E"],
            before["RS"],
            before.get("SC", ""),
            str(int(after["SC"]) - int(before["SC"])) if "SC" in before else "",
            str(baseline.restored_3p),
            ";".join(notes),
        )
    )


def tail_correct_sample(
    *,
    input_sam_path: Path,
    output_dir: Path,
    ref_seqs: Mapping[str, str],
    known_variants: frozenset[str],
    pattern: str,
    count_pattern: str,
    clip_thresh: int,
    chrm_db: Path | None,
    cdna_db: Path | None,
    introns: list[Intron],
    repair_indels: bool = False,
    repair_variants: frozenset[str] | None = None,
    keep_chimeric: bool = False,
    restore_ends: bool = False,
    walk_variants: frozenset[str] | None = None,
    exclude_conversions: Mapping[str, frozenset[str]] | None = None,
) -> SampleStats:
    """Process one sample's mapped_only SAM into corrected + chimeric BAMs.

    Mirrors the per-sample body of ``legacy/09_tail_correct.sh@v1.2.1:246-478``.
    Single-threaded — per-read parallelism deferred until the differential
    test passes and the benchmark shows it's needed.

    With ``repair_indels`` the indel-pair repair runs on every read that is
    not set aside as chimeric, and ``<sample>_indel_repair.tsv`` lists the
    repaired reads (one row per read; written also when it has no row, so
    its presence says the option was on). ``repair_variants`` are the editing
    sites the repair may use (default: ``known_variants``).

    With ``keep_chimeric`` a read whose right clip hits the cDNA database is
    not set aside: it is corrected like any other read, written to the
    corrected output and marked TL=2. No chimeric BAM is written then, and
    one left by an earlier run without the option is removed.

    With ``restore_ends`` every read gets r5 and r3 (-1 on the unsupported
    reverse strand). ``<sample>_restored_ends.tsv`` compares the two readings
    of every soft-clipped molecule. ``walk_variants`` are the editing sites these
    walks may use (default: ``known_variants``).
    """
    if len(ref_seqs) > 1 and introns:
        raise ValueError("Intron annotations require a single-contig reference")
    local = _contig_sites(known_variants, ref_seqs)
    repair = local if repair_variants is None else _contig_sites(repair_variants, ref_seqs)
    walk = local if walk_variants is None else _contig_sites(walk_variants, ref_seqs)
    excluded = exclude_conversions or {}
    no_sites: frozenset[str] = frozenset()
    rpi_name = input_sam_path.parent.name
    prefix = f"{rpi_name}_"
    output_dir.mkdir(parents=True, exist_ok=True)

    corrected_sam = output_dir / f"{prefix}corrected.sam"
    corrected_bam = output_dir / f"{prefix}corrected.bam"
    corrected_sort = output_dir / f"{prefix}corrected.sort.bam"
    chimeric_sam = output_dir / f"{prefix}chimeric_rightclip.sam"
    chimeric_sort = output_dir / f"{prefix}chimeric_rightclip.sort.bam"
    repair_table = output_dir / f"{prefix}indel_repair.tsv"
    repair_rows: list[str] = []
    restored_table = output_dir / f"{prefix}restored_ends.tsv"
    restored_rows: list[str] = []
    restored_5p_count = 0
    restored_3p_conversion_count = 0

    # BLAST pre-pass
    with tempfile.TemporaryDirectory() as tmp_str:
        tmp_dir = Path(tmp_str)
        blast_queries = _collect_blast_queries(input_sam_path, clip_thresh)
        blast_result = run_batch_blast(
            blast_queries, chrm_db, cdna_db, tmp_dir
        )
        _preserve_blast_outputs(blast_result, output_dir, prefix)
        chrm_hits = blast_result.chrm_hits
        cdna_hits = blast_result.cdna_hits

    # Main pass: iterate reads, process, write both output SAMs
    corrected_count = 0
    chimeric_count = 0
    kept_chimeric_count = 0
    total = 0
    with pysam.AlignmentFile(str(input_sam_path), "r") as fin:
        with (
            pysam.AlignmentFile(str(corrected_sam), "w", template=fin) as fout,
            pysam.AlignmentFile(str(chimeric_sam), "w", template=fin) as fchim,
        ):
            for idx, read in enumerate(fin, start=1):
                if read.flag & 0x904:
                    continue
                total += 1
                if read.cigarstring is None or read.query_sequence is None:
                    raise ValueError(f"Missing CIGAR or SEQ for mapped primary {read.query_name}")

                # The sequence this read is aligned to (positions in the
                # SAM record are relative to it).
                ref_name = read.reference_name
                if ref_name is None or ref_name not in ref_seqs:
                    raise ValueError(
                        f"{input_sam_path}: read {read.query_name} is aligned to "
                        f"'{ref_name}', which is not a sequence of the reference "
                        "FASTA given with --ref. Use the reference the reads "
                        "were mapped to in step 07."
                    )

                result = compute_correction(
                    cigar_str=read.cigarstring,
                    query_seq=read.query_sequence,
                    aln_start=read.reference_start + 1,
                    ref_seq=ref_seqs[ref_name],
                    known_variants=local.get(ref_name, no_sites),
                    pattern=pattern,
                    count_pattern=count_pattern,
                    introns=introns,
                    blast_chrm_hit=idx in chrm_hits,
                    blast_cdna_hit=idx in cdna_hits,
                    repair_indels=repair_indels,
                    repair_variants=repair.get(ref_name, no_sites),
                    keep_chimeric=keep_chimeric,
                    restore_ends=restore_ends,
                    walk_variants=walk.get(ref_name, no_sites),
                    reverse_strand=read.is_reverse,
                    exclude_conversions=excluded.get(ref_name, no_sites),
                )
                if keep_chimeric and idx in cdna_hits:
                    kept_chimeric_count += 1

                if result.kind == ReadKind.CHIMERIC:
                    read.set_tags([])
                    fchim.write(read)
                    chimeric_count += 1
                else:
                    if result.indel_windows:
                        repair_rows.append(
                            _repair_row(
                                read.query_name or "",
                                read.reference_start + 1,
                                read.cigarstring,
                                result,
                            )
                        )
                    if restore_ends and "S" in read.cigarstring:
                        # Preserve the result without the experimental walk,
                        # including any independent indel repair and site walk.
                        baseline = compute_correction(
                            cigar_str=read.cigarstring,
                            query_seq=read.query_sequence,
                            aln_start=read.reference_start + 1,
                            ref_seq=ref_seqs[ref_name],
                            known_variants=local.get(ref_name, no_sites),
                            pattern=pattern,
                            count_pattern=count_pattern,
                            introns=introns,
                            repair_indels=repair_indels,
                            repair_variants=repair.get(ref_name, no_sites),
                            reverse_strand=read.is_reverse,
                            exclude_conversions=excluded.get(ref_name, no_sites),
                        )
                        restored_rows.append(
                            _restored_row(
                                read.query_name or "",
                                read.reference_start + 1,
                                read.cigarstring,
                                result,
                                baseline,
                            )
                        )
                        restored_5p_count += result.restored_5p > 0
                        if len(count_pattern) >= 2:
                            restored_3p_conversion_count += any(
                                d.endswith(count_pattern[:2])
                                for d in result.differences_3p
                            )
                    if (
                        result.new_aln_start is not None
                        and result.new_aln_start - 1 != read.reference_start
                    ):
                        read.reference_start = result.new_aln_start - 1
                    if result.new_cigar != read.cigarstring:
                        read.cigarstring = result.new_cigar
                    read.set_tags(result.tags)
                    fout.write(read)
                    corrected_count += 1

    # Convert corrected SAM → BAM → sort → index (matches bash flow)
    pysam.view("-bS", "-o", str(corrected_bam), str(corrected_sam), catch_stdout=False)
    pysam.sort("-o", str(corrected_sort), str(corrected_bam))
    pysam.index(str(corrected_sort))

    # Chimeric BAM only if non-empty (check for non-header data rows)
    if chimeric_count > 0:
        pysam.sort("-o", str(chimeric_sort), str(chimeric_sam))
        pysam.index(str(chimeric_sort))
    else:
        # A fresh no-hit search and --keep-chimeric both leave zero records here.
        chimeric_sort.unlink(missing_ok=True)
        Path(f"{chimeric_sort}.bai").unlink(missing_ok=True)

    if repair_indels:
        with repair_table.open("w") as fh:
            fh.write(_REPAIR_HEADER + "\n")
            for row in repair_rows:
                fh.write(row + "\n")
    else:
        # a table left by an earlier run with the option on would describe
        # alignments that are no longer in this folder
        repair_table.unlink(missing_ok=True)

    if restore_ends:
        with restored_table.open("w") as fh:
            fh.write(_RESTORED_HEADER + "\n")
            for row in restored_rows:
                fh.write(row + "\n")
    else:
        restored_table.unlink(missing_ok=True)

    corrected_sam.with_suffix(".schema.json").write_text(
        json.dumps({
            "pattern": pattern,
            "secondary_count": bool(count_pattern),
            "splice_columns": bool(introns),
            "restored_columns": restore_ends,
        }) + "\n"
    )

    return SampleStats(
        total_reads=total,
        corrected_reads=corrected_count,
        chimeric_reads=chimeric_count,
        blast_queries=len(blast_queries),
        repaired_reads=len(repair_rows),
        kept_chimeric_reads=kept_chimeric_count,
        restored_5p_reads=restored_5p_count,
        restored_3p_conversion_reads=restored_3p_conversion_count,
    )


def _log_blast_status(
    chrm_db: Path | None, cdna_db: Path | None, clip_thresh: int
) -> None:
    """Say once, before the samples, which right-clip BLAST searches are off.

    Without the organelle database no right clip is searched at all (the cDNA
    search only runs on clips that missed the organelle database), so no read
    is marked as a translocation or set aside as chimeric. That used to
    happen without any message.
    """
    if chrm_db is None:
        reason = "no organelle database given (--blast-db)"
        _LOG.warning(
            "    WARNING: BLAST search of right clips is OFF (%s). Clips longer "
            "than %d nt are not checked: no read is marked as a translocation "
            "(TL stays 0) and chimeric reads are not set aside. Build the "
            "databases with scripts/setup_blast_db.sh.",
            reason,
            clip_thresh,
        )
    elif cdna_db is None:
        reason = "no cDNA database given (--blast-db2)"
        _LOG.warning(
            "    WARNING: right clips are searched against the organelle "
            "database only (%s): chimeric reads are not set aside.",
            reason,
        )


def tail_correct_directory(
    *,
    input_dir: Path,
    output_dir: Path,
    ref_file: Path,
    var_file: Path | None,
    pattern: str,
    count_pattern: str,
    clip_thresh: int,
    chrm_db: Path | None,
    cdna_db: Path | None,
    variants_dir: Path | None,
    introns_spec: str,
    repair_indels: bool = False,
    keep_chimeric: bool = False,
    restore_ends: bool = False,
    exclude_conversions: Path | None = None,
) -> None:
    """Iterate all barcode/rpi samples in ``input_dir`` and correct each.

    Mirrors ``legacy/09_tail_correct.sh@v1.2.1:246-480`` outer loop.
    """
    _LOG.info("[Step 09py] Tail correction (python orchestrator)")

    correct_root = output_dir / "09_correct"
    if var_file is not None and not var_file.is_file():
        raise ValueError(f"Missing explicit variant file: {var_file}")
    ref_seqs = _load_reference(ref_file)
    total_bp = sum(len(seq) for seq in ref_seqs.values())
    if len(ref_seqs) == 1:
        _LOG.info("    Reference loaded: %dbp", total_bp)
    else:
        _LOG.info(
            "    Reference loaded: %d sequences, %dbp in total",
            len(ref_seqs),
            total_bp,
        )

    introns = parse_introns(introns_spec)
    if introns:
        _LOG.info("    Intron annotations loaded: %d intron(s)", len(introns))

    excluded = {}
    if exclude_conversions is not None:
        excluded = _load_conversion_mask(exclude_conversions, ref_seqs, count_pattern)
        _LOG.info(
            "    Excluding %d sites from SC and conversion support (%s). VR and NC retained.",
            sum(map(len, excluded.values())), exclude_conversions,
        )
    if chrm_db is None and cdna_db is not None:
        raise BlastError("--blast-db2 requires --blast-db (organelle search first)")
    _log_blast_status(chrm_db, cdna_db, clip_thresh)
    if keep_chimeric:
        if cdna_db is not None:
            _LOG.info(
                "    Chimeric reads are KEPT: a read whose right clip is found "
                "in the cDNA database stays in the corrected output, marked TL=2"
            )
        else:
            _LOG.warning(
                "    WARNING: --keep-chimeric without a cDNA database "
                "(--blast-db2): no read can be marked TL=2."
            )
    if repair_indels:
        _LOG.info(
            "    Indel-pair repair is ON: insertion + deletion pairs explained "
            "by editing%s alone are re-read without gaps",
            f" and {count_pattern[:1]}-to-{count_pattern[1:2]} conversion"
            if len(count_pattern) >= 2
            else "",
        )
        if len(count_pattern) < 2:
            _LOG.warning(
                "    WARNING: --repair-indel-pairs without --count-pattern: only "
                "listed editing sites can explain a mismatch, so hardly any "
                "read will be repaired. The option is meant for 4sU runs "
                "(--count-pattern TC)."
            )
    if restore_ends:
        _LOG.info(
            "    Optional end restoration allows listed edits%s. Conversions "
            "need non-A support. Reverse r5/r3 = -1. Compare SC to the baseline "
            "in *_restored_ends.tsv before interpreting label status.",
            f" and {count_pattern[:1]}-to-{count_pattern[1:2]} conversions"
            if len(count_pattern) >= 2
            else "",
        )
    if len(ref_seqs) > 1 and introns:
        raise ValueError("Intron annotations require a single-contig reference")

    # Every sample must be a finished result of steps 07 and 08 of one run, made with this
    # reference, before the first one is corrected. The sites are shared among the samples: they
    # are corrected together, or not at all.
    sources = {"07": input_dir}
    if var_file is None and variants_dir is not None and variants_dir.is_dir():
        sources["08"] = variants_dir
    settings = {
        "reference": ref_file,
        "pattern": pattern,
        "count_pattern": count_pattern,
        "clip_thresh": clip_thresh,
        "introns": introns_spec,
        "repair_indel_pairs": repair_indels,
        "keep_chimeric": keep_chimeric,
        "restore_clipped_ends": restore_ends,
        "exclude_conversions": exclude_conversions,
        "blast_db": chrm_db,
        "blast_db2": cdna_db,
        "variants": var_file,
    }
    if not records.begin("09", output_dir, sources, settings):
        return
    samples = records.sample_folders(input_dir)

    # Use all mapped samples for restoration. Preserve the existing repair
    # rule (nonempty lists) even when restoration is enabled.
    sample_sites = []
    if repair_indels or restore_ends:
        sample_sites = [
            _load_variants(_sample_var_file(var_file, variants_dir, bc.name, rpi.name))
            for bc, rpi in ((path.parent, path) for path in samples)
        ]

    def shared_sites(name: str, enabled: bool, include_empty: bool) -> frozenset[str]:
        path = correct_root / f"{name}_run_sites.txt"
        if not enabled:
            return frozenset()
        shared = sites_of_the_run(sample_sites, include_empty=include_empty)
        with records.replacing(path) as out:
            out.write("".join(f"{s}\n" for s in sorted(shared, key=_site_order)))
        _LOG.info(
            "    %s: %d shared sites, threshold half of %d eligible lists "
            "(%d samples, include_empty=%s)",
            path.name, len(shared), sum(bool(s) or include_empty for s in sample_sites),
            len(sample_sites), include_empty,
        )
        return shared

    run_sites = shared_sites("indel_repair", repair_indels, False)
    walk_sites = shared_sites("restored_ends", restore_ends, True)

    for rpi_dir in samples:
        bname, rpi_name = rpi_dir.parent.name, rpi_dir.name
        input_sam = rpi_dir / f"{rpi_name}_mapped_only.sam"

        # Resolve the active variant file (explicit --var or auto-detect)
        active_var_file = _sample_var_file(var_file, variants_dir, bname, rpi_name)
        if active_var_file is not None and active_var_file != var_file:
            _LOG.info("    Using detected variants: %s", active_var_file)
        known_variants = _load_variants(active_var_file)
        if active_var_file is None or not active_var_file.is_file():
            _LOG.info(
                "    No variant file available -- correction "
                "will not tolerate editing mismatches"
            )

        sample_output_dir = correct_root / bname / rpi_name
        _LOG.info("  Processing %s / %s ...", bname, rpi_name)

        stats = tail_correct_sample(
            input_sam_path=input_sam,
            output_dir=sample_output_dir,
            ref_seqs=ref_seqs,
            known_variants=known_variants,
            pattern=pattern,
            count_pattern=count_pattern,
            clip_thresh=clip_thresh,
            chrm_db=chrm_db,
            cdna_db=cdna_db,
            introns=introns,
            repair_indels=repair_indels,
            repair_variants=known_variants | run_sites if repair_indels else None,
            keep_chimeric=keep_chimeric,
            restore_ends=restore_ends,
            walk_variants=known_variants | walk_sites if restore_ends else None,
            exclude_conversions=excluded,
        )
        if restore_ends:
            _LOG.info(
                "    restored ends: %d read(s) at the 5' end, %d read(s) with a "
                "conversion in the 3' walk",
                stats.restored_5p_reads,
                stats.restored_3p_conversion_reads,
            )
        if repair_indels:
            _LOG.info(
                "    indel-pair repair: %d read(s) repaired",
                stats.repaired_reads,
            )
        if keep_chimeric:
            _LOG.info(
                "    %d reads → %d corrected, of them %d chimeric kept "
                "(TL=2) (BLAST queries: %d)",
                stats.total_reads,
                stats.corrected_reads,
                stats.kept_chimeric_reads,
                stats.blast_queries,
            )
        else:
            _LOG.info(
                "    %d reads → %d corrected, %d chimeric (BLAST queries: %d)",
                stats.total_reads,
                stats.corrected_reads,
                stats.chimeric_reads,
                stats.blast_queries,
            )

    records.finish("09", output_dir, "all")
    _LOG.info("[Step 09py] Done. Output in %s", correct_root)


# ============================================================================
# CLI entry point
# ============================================================================


def main(argv: list[str] | None = None) -> int:
    """Command-line entry point — mirrors ``L3Rseq correct`` flags."""
    parser = argparse.ArgumentParser(
        prog="python -m l3rseq.tail_correct",
        description=(
            "Step 09 tail correction — pysam-based rewrite of "
            "legacy/09_tail_correct.sh@v1.2.1"
        ),
    )
    parser.add_argument(
        "--input",
        required=True,
        type=Path,
        help="Input dir containing {barcode}/{rpi}/ subdirs (the 07_map/ dir)",
    )
    parser.add_argument(
        "--outdir",
        required=True,
        type=Path,
        help="Output dir where 09_correct/ will be created",
    )
    parser.add_argument("--ref", required=True, type=Path, help="Reference FASTA")
    parser.add_argument(
        "--var",
        type=Path,
        default=None,
        help="Optional editing sites: 123CT or CHROM<TAB>123CT (required for multiple contigs).",
    )
    parser.add_argument(
        "--variants-dir",
        type=Path,
        default=None,
        help="Directory with 08_variants output for per-sample auto-detect",
    )
    parser.add_argument(
        "--pattern",
        default="CT",
        help="Primary editing pattern(s), comma-separated (default: CT)",
    )
    parser.add_argument(
        "--count-pattern",
        default="",
        help="Optional secondary count pattern (e.g., TC for SLAM)",
    )
    parser.add_argument(
        "--exclude-conversions",
        type=Path,
        help=(
            "Known natural substitutions to omit from SC and conversion support. "
            "One CHROM<TAB>123TC per line (bare 123TC for single-contig references). "
            "Must match --count-pattern and the reference. VR and NC retain raw calls."
        ),
    )
    parser.add_argument(
        "--clip-thresh",
        type=int,
        default=50,
        help="Min soft-clip length to trigger BLAST (default: 50)",
    )
    parser.add_argument(
        "--blast-db",
        type=Path,
        default=None,
        help="ChrM BLAST database path (without extension)",
    )
    parser.add_argument(
        "--blast-db2",
        type=Path,
        default=None,
        help="cDNA BLAST database path (without extension)",
    )
    parser.add_argument(
        "--introns", default="", help="Intron spec (shorthand, BED, or GFF3)"
    )
    parser.add_argument(
        "--repair-indel-pairs",
        action="store_true",
        help=(
            "Re-read insertion + deletion pairs that a conversion next to an "
            "editing site makes at the mapping step (for 4sU runs, with "
            "--count-pattern TC). Off by default."
        ),
    )
    parser.add_argument(
        "--keep-chimeric",
        action="store_true",
        help=(
            "Keep a read whose right clip is found in the cDNA database "
            "(--blast-db2) in the corrected output, corrected like any other "
            "read and marked TL=2, instead of setting it aside as chimeric. "
            "Off by default."
        ),
    )
    parser.add_argument(
        "--restore-clipped-ends",
        action="store_true",
        help=(
            "Put back ends that the aligner clipped at a conversion: the walk "
            "into the 3' clip also tolerates --count-pattern mismatches (and "
            "the editing sites shared by the samples of the run). Conversions "
            "need non-A support, 5' clips must fit in full, and annotated "
            "introns block extension. Adds r5/r3 (-1 for reverse alignments) "
            "and <sample>_restored_ends.tsv with baseline calls. For 4sU runs. "
            "Off by default."
        ),
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=1,
        help="Worker threads (currently unused; single-threaded)",
    )
    parser.add_argument(
        "-v", "--verbose", action="store_true", help="Enable DEBUG logging"
    )

    args = parser.parse_args(argv)

    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="[%(name)s] %(message)s",
    )

    try:
        tail_correct_directory(
            input_dir=args.input,
            output_dir=args.outdir,
            ref_file=args.ref,
            var_file=args.var,
            pattern=args.pattern,
            count_pattern=args.count_pattern,
            exclude_conversions=args.exclude_conversions,
            clip_thresh=args.clip_thresh,
            chrm_db=args.blast_db,
            cdna_db=args.blast_db2,
            variants_dir=args.variants_dir,
            introns_spec=args.introns,
            repair_indels=args.repair_indel_pairs,
            keep_chimeric=args.keep_chimeric,
            restore_ends=args.restore_clipped_ends,
        )
    except (BlastError, ValueError, OSError) as exc:
        # The sample being worked on has no complete output; the BLAST search
        # decides which reads are chimeric, so the step stops here.
        _LOG.error("[Step 09py] ERROR: %s", exc)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
