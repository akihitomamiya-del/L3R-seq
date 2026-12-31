"""Right-clip walk correction for L3Rseq tail correction (step 09).

Replaces ``legacy/09c_walk_correction.sh@v1.2.1``. The bash version grep'd the
variant file once per right-clip base; this version takes a pre-loaded
frozenset of mismatch strings (loaded once by the caller), eliminating
~N grep invocations per read where N is the clip length.

This is the per-read inner loop that walks each soft-clipped base against
the reference, extending the matched region as long as bases match — or are
tolerated as known editing variants — and stopping at the first real mismatch.
"""

from __future__ import annotations

from dataclasses import dataclass


def walk_correction(
    ref_seq: str,
    ref_position: int,
    rightclip_seq: str,
    known_variants: frozenset[str],
) -> int:
    """Walk a right-clip sequence against the reference, returning matched bases.

    Mirrors ``legacy/09c_walk_correction.sh@v1.2.1:9-55`` exactly. Walks base-by-base
    from the start of the right-clip and the corresponding reference position,
    advancing both pointers on a nucleotide match (or a tolerated editing
    variant) and stopping at the first real mismatch.

    The bash version's 5th positional argument (``pattern``) is intentionally
    omitted here — it was unused inside ``run_walk_correction`` and only
    mattered for the downstream variant caller (now in :mod:`l3rseq.variants`).

    Args:
        ref_seq: Pre-loaded reference sequence as a single uppercase string.
            Indexed 0-based internally; ``ref_position`` is converted at use.
        ref_position: 1-based reference position of the FIRST clipped base.
            The caller computes this as
            ``aln_start - 1 + total_m + total_d + 1``
            (see ``legacy/09_tail_correct.sh@v1.2.1:184``).
        rightclip_seq: The right-clip nucleotide sequence (uppercase ATGC).
            Its length determines the maximum walk distance.
        known_variants: Frozen set of mismatch strings of the form
            ``"<1-based-pos><ref_base><alt_base>"`` — e.g., ``"123CT"`` for
            a C→T edit at position 123. These mismatches are tolerated as
            editing events instead of terminating the walk. Pass
            ``frozenset()`` if no variant file is configured (matches the
            bash behavior of an absent or unreadable ``ref_var`` file).

    Returns:
        Number of right-clip bases that were validated and should be
        promoted from S to M by :func:`l3rseq.cigar.rebuild_cigar`. Always
        non-negative; never exceeds ``len(rightclip_seq)``.

    Examples:
        >>> ref = "ACGTACGT" + "N" * 100
        >>> walk_correction(ref, 1, "ACGT", frozenset())
        4
        >>> walk_correction(ref, 1, "ACGTG", frozenset())  # mismatch at pos 5
        4
        >>> walk_correction(ref, 1, "ACGTG", frozenset({"5AG"}))  # tolerated
        5
    """
    rightclip_n = len(rightclip_seq)
    match_counter = 0
    rightclip_position = 0
    cur_ref_pos = ref_position  # 1-based throughout

    while rightclip_position < rightclip_n:
        # Get reference base at 1-based cur_ref_pos. Slicing returns "" on
        # out-of-bounds, matching the bash substring semantics
        # (legacy/09c_walk_correction.sh@v1.2.1:30).
        ref_base = ref_seq[cur_ref_pos - 1 : cur_ref_pos]
        clip_base = rightclip_seq[rightclip_position]

        if ref_base == clip_base:
            # Direct nucleotide match — extend the matched region
            match_counter += 1
            rightclip_position += 1
            cur_ref_pos += 1
            continue

        # Mismatch — check if it's a known editing variant.
        # Mismatch encoding matches legacy/09c_walk_correction.sh@v1.2.1:42:
        # "${ref_position}${ref_base_char}${clip_base_char}"
        mismatch = f"{cur_ref_pos}{ref_base}{clip_base}"
        if mismatch in known_variants:
            match_counter += 1
            rightclip_position += 1
            cur_ref_pos += 1
            continue

        # Real mismatch — stop correction (matches bash `stopper` increment)
        break

    return match_counter


# ============================================================================
# Ends clipped at a conversion (step 09 option --restore-clipped-ends)
# ============================================================================

#: A restored stretch may hold at most this many conversions, whatever the
#: molecule (the same number as the mismatch limit of the read-start form of
#: the indel-pair repair).
MAX_END_CONVERSIONS = 4

#: Letters of :attr:`EndWalk.kinds`.
WALK_MATCH = "M"
WALK_EDIT = "E"
WALK_CONVERSION = "C"


@dataclass(frozen=True)
class EndWalk:
    """Result of :func:`walk_end`.

    Attributes:
        restored: Number of clipped bases to move into the alignment. Counted
            from the alignment outward (3' end: the first ``restored`` bases
            of the clip; 5' end: its last ``restored`` bases).
        differences: Tolerated mismatches among the restored bases as
            ``"<pos><ref><read>"`` strings (the format of the VR tag), in
            order of reference position.
        kinds: One letter per base the walk passed before it stopped, from
            the alignment outward: ``M`` equals the reference, ``E`` listed
            editing site, ``C`` conversion. May be longer than ``restored``
            (bases the walk passed but that are not restored).
        conversions: Number of conversions among the restored bases.
    """

    restored: int
    differences: tuple[str, ...]
    kinds: str
    conversions: int = 0


def conversion_limit(conversions_elsewhere: int) -> int:
    """Largest number of conversions a restored end may hold.

    One more than the molecule carries in its aligned part, and never more
    than :data:`MAX_END_CONVERSIONS`. A molecule without any conversion
    elsewhere can have one in its last bases (a weakly labelled molecule),
    but two or three there are what a clip of foreign or shifted sequence
    looks like in a stretch of C and T: such a walk is not applied.
    """
    return min(MAX_END_CONVERSIONS, 1 + max(0, conversions_elsewhere))


def walk_end(
    ref_seq: str,
    ref_position: int,
    clip_seq: str,
    known_variants: frozenset[str],
    conversion: str = "",
    *,
    five_prime: bool = False,
) -> EndWalk:
    """Propose a walk along the reference, tolerating conversions.

    The caller (compute_correction) additionally checks non-A support,
    the molecule's conversion count and annotated intron boundaries.

    The aligner ends an alignment where going on would lower its score. With
    minimap2's scores (match +2, mismatch -4) one mismatch within the last
    three templated bases of a molecule is clipped together with the bases
    after it. :func:`walk_correction` puts such bases back when the mismatch
    is a listed editing site. This function does the same and in addition
    tolerates a mismatch of the conversion pattern (``"TC"``: reference T,
    read C, at any position), which a labelled molecule can carry anywhere.

    A clip can also be sequence that was never templated (a tail). To keep
    tails intact, bases are restored only as far as the reading is supported:

    * 3' end: up to the last walked base that equals the reference or is a
      listed editing site. A conversion with nothing behind it that fits the
      reference is NOT restored: a single C where the reference has T cannot
      be told from a tail that starts with C.
    * 5' end (``five_prime``): there is no tail, but the clip can be foreign
      sequence. It is restored only as a whole: every base of it must fit
      (equal, listed editing site, or conversion) and at least one base must
      equal the reference or be a listed editing site.

    Args:
        ref_seq: Sequence the read is aligned to (uppercase).
        ref_position: 1-based reference position of the clipped base next to
            the alignment: the first clipped base at the 3' end, the last
            clipped base at the 5' end (alignment start - 1).
        clip_seq: The clip as it stands in the read (5' to 3').
        known_variants: Editing sites as ``"<pos><ref><alt>"`` strings.
        conversion: Two letters, reference base then read base (``"TC"``);
            ``""`` tolerates no conversion (then only listed editing sites).
        five_prime: Walk a 5' clip (towards lower reference positions).

    Returns:
        :class:`EndWalk`.

    Examples:
        >>> ref = "AAGCTTGCA"
        >>> walk_end(ref, 5, "CTG", frozenset(), "TC").restored   # T5 read as C, then T G
        3
        >>> walk_end(ref, 5, "CAAA", frozenset(), "TC").restored  # C, then a tail
        0
        >>> # 5' clip "CC" before an alignment that starts at 6: C4, T5 read as C
        >>> walk_end(ref, 5, "CC", frozenset(), "TC", five_prime=True).restored
        2
    """
    conv = conversion.strip()[:2]
    if len(conv) < 2:
        conv = ""
    step = -1 if five_prime else 1
    bases = clip_seq.upper()
    if five_prime:
        bases = bases[::-1]

    kinds: list[str] = []
    found: list[tuple[int, str]] = []  # (index in the walk, mismatch string)
    pos = ref_position
    for index, base in enumerate(bases):
        if pos < 1:
            break
        ref_base = ref_seq[pos - 1 : pos]
        if not ref_base or ref_base not in "ACGT" or base not in "ACGT":
            break
        if base == ref_base:
            kinds.append(WALK_MATCH)
        else:
            mismatch = f"{pos}{ref_base}{base}"
            if conv and ref_base + base == conv:
                kinds.append(WALK_CONVERSION)
            elif mismatch in known_variants:
                kinds.append(WALK_EDIT)
            else:
                break
            found.append((index, mismatch))
        pos += step

    walked = "".join(kinds)
    supported = [i for i, kind in enumerate(kinds) if kind != WALK_CONVERSION]
    if not supported:
        return EndWalk(restored=0, differences=(), kinds=walked)
    if five_prime:
        restored = len(bases) if len(kinds) == len(bases) else 0
    else:
        restored = supported[-1] + 1
    differences = [m for i, m in found if i < restored]
    if five_prime:
        differences.reverse()
    return EndWalk(
        restored=restored,
        differences=tuple(differences),
        kinds=walked,
        conversions=walked[:restored].count(WALK_CONVERSION),
    )
