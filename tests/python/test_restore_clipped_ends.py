"""Step 09 option ``--restore-clipped-ends``: ends clipped at a conversion.

minimap2 (match +2, mismatch -4, no end bonus) soft-clips a molecule end when
one of its last three templated bases is a mismatch. With 4sU labelling the
mismatch is a T read as C, so the end of a labelled molecule is recorded 1-3
bases short, its "tail" starts with templated bases and the conversion is not
counted. These tests cover the pure functions (``walk_end``,
``extend_cigar_left``), ``compute_correction`` and the files of one sample.
"""

from __future__ import annotations

import random
from pathlib import Path

import pysam
import pytest

from l3rseq.cigar import extend_cigar_left, leading_softclip
from l3rseq.export_csv import csv_header, sam_line_to_csv
from l3rseq.tail_correct import (
    ReadKind,
    _load_reference,
    compute_correction,
    tail_correct_sample,
)
from l3rseq.walk import MAX_END_CONVERSIONS, conversion_limit, walk_correction, walk_end

#               1         2         3
#      12345678901234567890123456789012345678
REF = "GACGGTACCATGATACTTTCTGTTTTGTCGAGCCAAGG"
#: T17 T18 T19 C20 T21 G22: the 3' cases clip a molecule at T17.
assert REF[16:22] == "TTTCTG"


def _tags(result) -> dict[str, object]:
    return {name: value for name, value, _ in result.tags}


# ============================================================================
# walk_end, 3' end
# ============================================================================


class TestWalkEndThreePrime:
    def test_conversion_followed_by_template_is_restored(self) -> None:
        # reference 17.. = T T T C; clip C T T = T17 read as C, then T18 T19
        walk = walk_end(REF, 17, "CTT", frozenset(), "TC")
        assert walk.restored == 3
        assert walk.differences == ("17TC",)
        assert walk.kinds == "CMM"

    def test_single_conversion_is_not_restored(self) -> None:
        # a C where the reference has T, then nothing that fits: this is
        # also what a tail that starts with C looks like
        walk = walk_end(REF, 17, "C", frozenset(), "TC")
        assert (walk.restored, walk.differences, walk.kinds) == (0, (), "C")

    def test_conversion_then_tail_is_not_restored(self) -> None:
        # C at T17, then A's: reference 18 is T, so nothing fits behind the C
        assert walk_end(REF, 17, "CAAAAAA", frozenset(), "TC").restored == 0

    def test_two_conversions_without_a_match_are_not_restored(self) -> None:
        # "CC" where the reference has "TT" (e.g. a CC addition)
        assert walk_end(REF, 17, "CC", frozenset(), "TC").restored == 0

    def test_two_conversions_then_a_match(self) -> None:
        walk = walk_end(REF, 17, "CCT", frozenset(), "TC")
        assert walk.restored == 3
        assert walk.differences == ("17TC", "18TC")

    def test_trailing_conversion_is_left_in_the_clip(self) -> None:
        # C17, T18, C19, then the clip ends: the last C has nothing behind it
        walk = walk_end(REF, 17, "CTC", frozenset(), "TC")
        assert walk.restored == 2
        assert walk.differences == ("17TC",)
        assert walk.kinds == "CMC"

    def test_tail_after_the_template_stays(self) -> None:
        # C17 T18 T19, then a tail of A's (reference 20 is C)
        walk = walk_end(REF, 17, "CTTAAAAAA", frozenset(), "TC")
        assert walk.restored == 3

    def test_never_more_a_than_the_reference_has(self) -> None:
        # reference 26.. = T G T C G A G; T26 read as C, then G T C G A, then
        # a tail AAAA: its first A meets G32 and stays in the clip
        walk = walk_end(REF, 26, "CGTCGAAAAA", frozenset(), "TC")
        assert REF[25:32] == "TGTCGAG"
        assert walk.restored == 6

    def test_a_run_of_the_reference_limits_the_walk(self) -> None:
        ref = "GGGGTAAGCC"
        # T5 read as C, then A6 A7 fit, the third A meets G8
        walk = walk_end(ref, 5, "CAAAAAA", frozenset(), "TC")
        assert walk.restored == 3

    def test_other_mismatch_stops_the_walk(self) -> None:
        # C17, T18, then G where the reference has T19
        walk = walk_end(REF, 17, "CTGAA", frozenset(), "TC")
        assert walk.restored == 2

    def test_reverse_conversion_is_not_tolerated(self) -> None:
        # reference C20 read as T is editing, not the TC pattern
        assert REF[19] == "C"
        assert walk_end(REF, 20, "TTG", frozenset(), "TC").restored == 0

    def test_listed_editing_site_alone_is_restored(self) -> None:
        # as walk_correction: a listed C-to-T at the clip start counts
        walk = walk_end(REF, 20, "T", frozenset({"20CT"}), "TC")
        assert (walk.restored, walk.differences) == (1, ("20CT",))

    def test_conversion_then_listed_site(self) -> None:
        # T19 read as C, then the listed site 20
        walk = walk_end(REF, 19, "CT", frozenset({"20CT"}), "TC")
        assert walk.restored == 2
        assert walk.differences == ("19TC", "20CT")

    def test_end_of_reference_stops_the_walk(self) -> None:
        ref = "ACGTT"
        walk = walk_end(ref, 4, "CTAAA", frozenset(), "TC")
        assert walk.restored == 2  # C4 T5, then the reference ends

    def test_lower_case_clip(self) -> None:
        assert walk_end(REF, 17, "ctt", frozenset(), "TC").restored == 3

    def test_no_conversion_pattern(self) -> None:
        assert walk_end(REF, 17, "CTT", frozenset(), "").restored == 0
        assert walk_end(REF, 17, "CTT", frozenset(), "T").restored == 0

    @pytest.mark.parametrize("seed", range(200))
    def test_equals_walk_correction_without_a_pattern(self, seed: int) -> None:
        # Without a conversion pattern the new walk restores exactly what the
        # walk of v1.2.10 restores, for any clip and any site list.
        rng = random.Random(seed)
        ref = "".join(rng.choice("ACGT") for _ in range(60))
        start = rng.randint(1, 50)
        n = rng.randint(1, 15)
        clip = "".join(
            ref[start - 1 + i]
            if start - 1 + i < len(ref) and rng.random() < 0.8
            else rng.choice("ACGT")
            for i in range(n)
        )
        sites = frozenset(
            f"{p}{ref[p - 1]}{alt}"
            for p in range(1, len(ref) + 1)
            for alt in "ACGT"
            if alt != ref[p - 1] and rng.random() < 0.15
        )
        assert walk_end(ref, start, clip, sites, "").restored == walk_correction(
            ref, start, clip, sites
        )


# ============================================================================
# walk_end, 5' end
# ============================================================================


class TestWalkEndFivePrime:
    #  reference 9.. = C A T G A T A C T T T; a molecule that starts at 9
    def test_conversion_in_the_first_bases(self) -> None:
        # alignment starts at 13 (A); clip = C A C = positions 10-12 with
        # T12 read as C ... use positions 9-11: C A T -> C A C
        walk = walk_end(REF, 11, "CAC", frozenset(), "TC", five_prime=True)
        assert walk.restored == 3
        assert walk.differences == ("11TC",)

    def test_clip_that_fits_only_in_part_is_left(self) -> None:
        # G A C: C fits T11 as a conversion, A fits A10, G does not fit C9
        walk = walk_end(REF, 11, "GAC", frozenset(), "TC", five_prime=True)
        assert walk.restored == 0
        assert walk.kinds == "CM"

    def test_shifted_clip_is_left(self) -> None:
        # a base is missing in a T run: the clip "AC" lies against "CT"
        # (one base too far right); its C fits the T as a conversion but the
        # A does not fit, so nothing is restored and no conversion is called
        ref = "GACTTTTTCAG"
        walk = walk_end(ref, 4, "AC", frozenset(), "TC", five_prime=True)
        assert (walk.restored, walk.kinds) == (0, "C")

    def test_conversions_only_are_not_restored(self) -> None:
        assert walk_end(REF, 11, "C", frozenset(), "TC", five_prime=True).restored == 0

    def test_plain_matching_clip_is_restored(self) -> None:
        walk = walk_end(REF, 11, "CCAT", frozenset(), "TC", five_prime=True)
        assert (walk.restored, walk.differences) == (4, ())

    def test_differences_in_order_of_position(self) -> None:
        # positions 15..18 = A C T T; clip A C C C -> 17TC, 18TC
        walk = walk_end(REF, 18, "TACCC", frozenset(), "TC", five_prime=True)
        assert REF[13:18] == "TACTT"
        assert walk.restored == 5
        assert walk.differences == ("17TC", "18TC")

    def test_clip_longer_than_the_reference_before_it(self) -> None:
        assert walk_end(REF, 2, "TGA", frozenset(), "TC", five_prime=True).restored == 0

    def test_listed_site_in_a_5p_clip(self) -> None:
        # C9 read as T (listed), A10, T11
        walk = walk_end(REF, 11, "TAT", frozenset({"9CT"}), "TC", five_prime=True)
        assert (walk.restored, walk.differences) == (3, ("9CT",))


# ============================================================================
# CIGAR
# ============================================================================


class TestExtendCigarLeft:
    def test_whole_clip(self) -> None:
        assert extend_cigar_left("3S100M5S", 3) == "103M5S"

    def test_part_of_the_clip(self) -> None:
        assert extend_cigar_left("5S100M", 2) == "3S102M"

    def test_keeps_the_rest_of_the_cigar(self) -> None:
        assert extend_cigar_left("2S10M1I5M3D7M4S", 2) == "12M1I5M3D7M4S"

    def test_hard_clip_in_front(self) -> None:
        assert extend_cigar_left("20H3S100M", 3) == "20H103M"

    @pytest.mark.parametrize("cigar", ["100M", "3S2I100M", "100M3S", ""])
    def test_other_shapes_are_unchanged(self, cigar: str) -> None:
        assert extend_cigar_left(cigar, 3) == cigar

    @pytest.mark.parametrize("n", [0, -1, 4])
    def test_impossible_counts_are_unchanged(self, n: int) -> None:
        assert extend_cigar_left("3S100M", n) == "3S100M"

    def test_leading_softclip(self) -> None:
        assert leading_softclip("3S100M") == 3
        assert leading_softclip("20H3S100M") == 3
        assert leading_softclip("100M3S") == 0
        assert leading_softclip("3S2I100M") == 0


# ============================================================================
# compute_correction
# ============================================================================


def _kw(**over) -> dict:
    base = dict(
        cigar_str="10M",
        query_seq=REF[:10],
        aln_start=1,
        ref_seq=REF,
        known_variants=frozenset(),
        pattern="CT",
        count_pattern="TC",
        introns=[],
    )
    base.update(over)
    return base


class TestComputeCorrectionRestore:
    # molecule = reference 1..19, T17 read as C: the aligner stops at 16
    READ = REF[:16] + "C" + REF[17:19]

    def test_off_by_default_nothing_changes(self) -> None:
        result = compute_correction(**_kw(cigar_str="16M3S", query_seq=self.READ))
        tags = _tags(result)
        assert result.new_cigar == "16M3S"
        assert (tags["3E"], tags["RC"], tags["RS"], tags["SC"]) == (16, 3, "CTT", 0)
        assert "r3" not in tags and "r5" not in tags
        assert [name for name, _, _ in result.tags][-1] == "VR"

    def test_three_prime_end_is_restored(self) -> None:
        result = compute_correction(
            **_kw(cigar_str="16M3S", query_seq=self.READ, restore_ends=True)
        )
        tags = _tags(result)
        assert result.kind == ReadKind.CORRECTED
        assert result.new_cigar == "19M"
        assert (tags["3E"], tags["RC"], tags["RS"]) == (19, 0, "")
        assert (tags["SC"], tags["VR"]) == (1, "17TC;")
        assert (tags["r5"], tags["r3"]) == (0, 3)
        assert tags["DS"] == 190000
        assert tags["mL"] == 19
        assert result.differences_3p == ("17TC",)

    def test_tail_is_kept(self) -> None:
        read = self.READ + "AAAAAAAA"
        result = compute_correction(
            **_kw(cigar_str="16M11S", query_seq=read, restore_ends=True)
        )
        tags = _tags(result)
        assert result.new_cigar == "19M8S"
        assert (tags["3E"], tags["RC"], tags["RS"], tags["r3"]) == (19, 8, "AAAAAAAA", 3)

    def test_single_conversion_stays_in_the_tail(self) -> None:
        read = REF[:16] + "CAAAA"
        result = compute_correction(
            **_kw(cigar_str="16M5S", query_seq=read, restore_ends=True)
        )
        tags = _tags(result)
        assert result.new_cigar == "16M5S"
        assert (tags["3E"], tags["RC"], tags["RS"]) == (16, 5, "CAAAA")
        assert (tags["SC"], tags["r3"]) == (0, 0)

    def test_five_prime_end_is_restored(self) -> None:
        # molecule = reference 9..30 with T11 read as C: aligned from 12
        read = "CAC" + REF[11:30]
        result = compute_correction(
            **_kw(cigar_str="3S19M", query_seq=read, aln_start=12, restore_ends=True)
        )
        tags = _tags(result)
        assert result.new_aln_start == 9
        assert result.new_cigar == "22M"
        assert (tags["3E"], tags["SC"], tags["VR"]) == (30, 1, "11TC;")
        assert (tags["r5"], tags["r3"]) == (3, 0)
        assert tags["mL"] == 22

    def test_five_prime_clip_untouched_without_the_option(self) -> None:
        read = "CAC" + REF[11:30]
        result = compute_correction(**_kw(cigar_str="3S19M", query_seq=read, aln_start=12))
        assert result.new_aln_start == 12
        assert result.new_cigar == "3S19M"
        assert _tags(result)["SC"] == 0

    def test_both_ends(self) -> None:
        read = "CAC" + REF[11:16] + "C" + REF[17:19] + "AAAA"
        result = compute_correction(
            **_kw(cigar_str="3S5M7S", query_seq=read, aln_start=12, restore_ends=True)
        )
        tags = _tags(result)
        assert (result.new_aln_start, result.new_cigar) == (9, "11M4S")
        assert (tags["3E"], tags["RC"], tags["RS"], tags["SC"]) == (19, 4, "AAAA", 2)
        assert (tags["r5"], tags["r3"]) == (3, 3)

    def test_reverse_strand_read_is_left_as_without_the_option(self) -> None:
        off = compute_correction(**_kw(cigar_str="16M3S", query_seq=self.READ))
        on = compute_correction(
            **_kw(cigar_str="16M3S", query_seq=self.READ, restore_ends=True, reverse_strand=True)
        )
        assert on.new_cigar == off.new_cigar == "16M3S"
        assert [t for t in on.tags if t[0] not in ("r5", "r3")] == off.tags
        assert (_tags(on)["r5"], _tags(on)["r3"]) == (-1, -1)

    def test_run_sites_are_used_by_the_walk(self) -> None:
        # C20 read as T at the clip start: not in the sample list
        read = REF[:19] + "TTG"
        kw = _kw(cigar_str="19M3S", query_seq=read, restore_ends=True)
        assert compute_correction(**kw).new_cigar == "19M3S"
        with_run = compute_correction(**kw, walk_variants=frozenset({"20CT"}))
        assert with_run.new_cigar == "22M"
        assert _tags(with_run)["EC"] == 1

    def test_without_count_pattern_only_sites_are_tolerated(self) -> None:
        result = compute_correction(
            **_kw(cigar_str="16M3S", query_seq=self.READ, restore_ends=True, count_pattern="")
        )
        assert result.new_cigar == "16M3S"
        assert _tags(result)["r3"] == 0

    def test_kept_chimera_is_walked_like_any_read(self) -> None:
        result = compute_correction(
            **_kw(
                cigar_str="16M3S",
                query_seq=self.READ,
                restore_ends=True,
                blast_cdna_hit=True,
                keep_chimeric=True,
            )
        )
        assert result.new_cigar == "19M"
        assert _tags(result)["TL"] == 2

    def test_tags_come_last_after_the_splice_tags(self) -> None:
        from l3rseq.splice import Intron

        result = compute_correction(
            **_kw(
                cigar_str="16M3S",
                query_seq=self.READ,
                restore_ends=True,
                introns=[Intron(start=25, end=30)],
            )
        )
        names = [name for name, _, _ in result.tags]
        assert names[-5:] == ["SJ", "SI", "IR", "r5", "r3"]

    def test_walk_after_an_intron_written_as_n(self) -> None:
        # 10M 5N 5M 3S: aligned 1-10 and 16-20, clip = C(21: reference T) + 22-23
        assert REF[20] == "T"
        read = REF[:10] + REF[15:20] + "C" + REF[21:23]
        result = compute_correction(
            **_kw(cigar_str="10M5N5M3S", query_seq=read, restore_ends=True)
        )
        tags = _tags(result)
        assert result.new_cigar == "10M5N8M"
        assert (tags["3E"], tags["r3"], tags["VR"]) == (23, 3, "21TC;")

    def test_indel_repair_runs_first(self) -> None:
        # read-start form of the indel-pair repair (fixtures of
        # test_indel_pairs.py): the repair shifts the start and puts the two
        # clipped bases back itself; the 5' walk then finds no clip
        ref = "GACG" + "ACTTTTTCTT" + "GAACTATATCATAAACTGATC"
        read = "ACCTTTTTTT" + "GAACTATATCATAAACTGATC"
        kw = dict(
            cigar_str="2S6M1D23M",
            query_seq=read,
            aln_start=6,
            ref_seq=ref,
            known_variants=frozenset({"12CT"}),
            pattern="CT",
            count_pattern="TC",
            introns=[],
            repair_indels=True,
        )
        without = compute_correction(**kw)
        with_walk = compute_correction(**kw, restore_ends=True)
        assert (with_walk.new_aln_start, with_walk.new_cigar) == (5, "31M")
        assert (without.new_aln_start, without.new_cigar) == (5, "31M")
        assert [t for t in with_walk.tags if t[0] not in ("r5", "r3")] == without.tags
        assert (_tags(with_walk)["r5"], _tags(with_walk)["r3"]) == (0, 0)

    def test_shifted_start_is_not_read_without_gaps(self) -> None:
        # the same molecule with the repair off: the clip "AC" lies one base
        # off (C against T7) and must not be restored as a conversion
        ref = "GACG" + "ACTTTTTCTT" + "GAACTATATCATAAACTGATC"
        read = "ACCTTTTTTT" + "GAACTATATCATAAACTGATC"
        result = compute_correction(
            cigar_str="2S6M1D23M",
            query_seq=read,
            aln_start=6,
            ref_seq=ref,
            known_variants=frozenset({"12CT"}),
            pattern="CT",
            count_pattern="TC",
            introns=[],
            restore_ends=True,
        )
        assert (result.new_aln_start, result.new_cigar) == (6, "2S6M1D23M")
        assert _tags(result)["r5"] == 0


class TestConversionLimit:
    """A restored end may hold one conversion more than the rest of the molecule."""

    #  reference 17.. = T T T C T G T T T T G: T17, T18 read as C, then T19 C20
    TWO = REF[:16] + "CC" + REF[18:20]

    def test_limit(self) -> None:
        assert [conversion_limit(n) for n in (0, 1, 2, 3, 10)] == [1, 2, 3, 4, MAX_END_CONVERSIONS]
        assert MAX_END_CONVERSIONS == 4

    def test_walk_counts_the_conversions_it_restores(self) -> None:
        assert walk_end(REF, 17, "CCTC", frozenset(), "TC").conversions == 2
        assert walk_end(REF, 17, "CTC", frozenset(), "TC").conversions == 1  # trailing C left
        assert walk_end(REF, 17, "C", frozenset(), "TC").conversions == 0

    def test_two_conversions_in_a_molecule_without_any_are_not_restored(self) -> None:
        # what a clip of foreign or shifted C/T-rich sequence looks like
        result = compute_correction(
            **_kw(cigar_str="16M4S", query_seq=self.TWO, restore_ends=True)
        )
        tags = _tags(result)
        assert result.new_cigar == "16M4S"
        assert (tags["3E"], tags["RC"], tags["SC"], tags["r3"]) == (16, 4, 0, 0)

    def test_two_conversions_with_one_elsewhere_are_restored(self) -> None:
        # T6 read as C inside the alignment
        read = REF[:5] + "C" + self.TWO[6:]
        result = compute_correction(
            **_kw(cigar_str="16M4S", query_seq=read, restore_ends=True)
        )
        tags = _tags(result)
        assert result.new_cigar == "20M"
        assert (tags["3E"], tags["SC"], tags["VR"], tags["r3"]) == (20, 3, "6TC;17TC;18TC;", 4)

    def test_one_conversion_needs_no_other(self) -> None:
        read = REF[:16] + "C" + REF[17:19]
        result = compute_correction(
            **_kw(cigar_str="16M3S", query_seq=read, restore_ends=True)
        )
        assert result.new_cigar == "19M"

    def test_never_more_than_the_fixed_limit(self) -> None:
        # reference 17..28 = T T T C T G T T T T G T: six T read as C, then G28?
        ref = "GACGGTACCATGATAC" + "TGTGTGTGTGTGAC" + "GGAGCCAAGG"
        #          16 matching     T17 T19 T21 T23 T25 T27
        clip = "CGCGCGCGCGCG"
        # heavily labelled molecule: T6 and T11, T14 ... use the aligned part
        aligned = "GACGGCACCACGACAC"  # T6, T11, T14 read as C: 3 conversions
        result = compute_correction(
            cigar_str="16M12S",
            query_seq=aligned + clip,
            aln_start=1,
            ref_seq=ref,
            known_variants=frozenset(),
            pattern="CT",
            count_pattern="TC",
            introns=[],
            restore_ends=True,
        )
        # six conversions in the clip: more than MAX_END_CONVERSIONS
        assert result.new_cigar == "16M12S"
        assert _tags(result)["SC"] == 3

    def test_rejected_walk_still_restores_what_v1210_restores(self) -> None:
        # clip = listed site C20 read as T ... build: aligned 1-19, clip from 20:
        # T(20, listed) T21 G22 C(23: T) T24 C(25: T) T26
        assert REF[19:26] == "CTGTTTT"
        read = REF[:19] + "T" + "TG" + "CTCT"
        kw = _kw(
            cigar_str="19M7S",
            query_seq=read,
            restore_ends=True,
            known_variants=frozenset({"20CT"}),
        )
        result = compute_correction(**kw)
        tags = _tags(result)
        # two conversions (23, 25) and none elsewhere: the walk is done
        # without conversions and stops before 23
        assert result.new_cigar == "22M4S"
        assert (tags["3E"], tags["RS"], tags["SC"], tags["EC"], tags["r3"]) == (22, "CTCT", 0, 1, 3)
        off = compute_correction(**{**kw, "restore_ends": False})
        assert off.new_cigar == "22M4S"

    def test_five_prime_clip_with_too_many_conversions_stays(self) -> None:
        # reference 9..16 = C A T G A T A C; clip C A C G A C A C = T11 and T14 read as C
        read = "CACGAC" + REF[14:30]
        result = compute_correction(
            **_kw(cigar_str="6S16M", query_seq=read, aln_start=15, restore_ends=True)
        )
        assert (result.new_aln_start, result.new_cigar) == (15, "6S16M")
        assert _tags(result)["r5"] == 0


# ============================================================================
# Step 10 header and rows
# ============================================================================


class TestCsvColumns:
    LINE = "\t".join(
        ["r1", "0", "g", "1", "60", "18M", "*", "0", "0", "ACGT", "*"]
        + ["3E:i:18", "RC:i:0", "RS:Z:", "TL:i:0", "DS:i:180000", "EC:i:0", "SC:i:1"]
        + ["NC:i:0", "mL:i:18", "VR:Z:16TC;"]
    )

    def test_no_new_column_without_the_tags(self) -> None:
        assert "restored" not in csv_header(self.LINE)

    def test_two_columns_at_the_end(self) -> None:
        line = self.LINE + "\tr5:i:0\tr3:i:3"
        header = csv_header(line).split(",")
        assert header[-2:] == ["restored_5prime", "restored_3prime"]
        assert len(sam_line_to_csv(line).split(",")) == len(header)

    def test_after_the_splice_columns(self) -> None:
        line = self.LINE + "\tSJ:Z:S\tSI:i:1\tIR:i:0\tr5:i:0\tr3:i:3"
        header = csv_header(line).split(",")
        assert header[-5:] == [
            "splice_pattern",
            "introns_spliced",
            "introns_retained",
            "restored_5prime",
            "restored_3prime",
        ]
        assert len(sam_line_to_csv(line).split(",")) == len(header)


# ============================================================================
# Files of one sample
# ============================================================================


def _write_reference(path: Path, seqs: dict[str, str]) -> None:
    with path.open("w") as fh:
        for name, seq in seqs.items():
            fh.write(f">{name}\n{seq}\n")
    pysam.faidx(str(path))


def _run_sample(tmp_path: Path, reads: list[tuple[str, int, int, str, str]], **options):
    """reads: (QNAME, FLAG, POS, CIGAR, SEQ). Returns (records by name, output folder)."""
    ref = tmp_path / "ref.fa"
    _write_reference(ref, {"gene": REF})
    sam = tmp_path / "07_map" / "barcode01" / "barcode01_RPI_1" / "barcode01_RPI_1_mapped_only.sam"
    sam.parent.mkdir(parents=True, exist_ok=True)
    with sam.open("w") as fh:
        fh.write(f"@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:gene\tLN:{len(REF)}\n")
        for qname, flag, pos, cigar, seq in reads:
            fh.write(f"{qname}\t{flag}\tgene\t{pos}\t60\t{cigar}\t*\t0\t0\t{seq}\t*\n")
    out = tmp_path / "09_correct" / "barcode01" / "barcode01_RPI_1"
    stats = tail_correct_sample(
        input_sam_path=sam,
        output_dir=out,
        ref_seqs=_load_reference(ref),
        known_variants=frozenset(),
        pattern="CT",
        count_pattern="TC",
        clip_thresh=50,
        chrm_db=None,
        cdna_db=None,
        introns=[],
        **options,
    )
    with pysam.AlignmentFile(str(out / "barcode01_RPI_1_corrected.sam"), "r") as fh:
        records = {read.query_name: read for read in fh}
    return records, out, stats


class TestSampleFiles:
    READS = [
        ("end3", 0, 1, "16M3S", REF[:16] + "C" + REF[17:19]),
        ("end5", 0, 12, "3S19M", "CAC" + REF[11:30]),
        ("plain", 0, 1, "20M", REF[:20]),
        ("minus", 16, 1, "16M3S", REF[:16] + "C" + REF[17:19]),
    ]

    def test_option_on(self, tmp_path: Path) -> None:
        records, out, stats = _run_sample(tmp_path, self.READS, restore_ends=True)
        assert (records["end3"].reference_start, records["end3"].cigarstring) == (0, "19M")
        assert (records["end5"].reference_start, records["end5"].cigarstring) == (8, "22M")
        assert records["end5"].get_tag("SC") == 1
        assert records["minus"].cigarstring == "16M3S"
        for name in ("end3", "end5", "plain", "minus"):
            assert records[name].has_tag("r5") and records[name].has_tag("r3")
        table = (out / "barcode01_RPI_1_restored_ends.tsv").read_text().splitlines()
        assert table[0].split("\t")[:3] == ["read", "pos_mapped", "cigar_mapped"]
        rows = {line.split("\t")[0]: line.split("\t") for line in table[1:]}
        assert set(rows) == {"end3", "end5", "minus"}
        assert rows["end3"][1:9] == ["1", "16M3S", "1", "19M", "0", "", "3", "17TC"]
        assert rows["end5"][1:9] == ["12", "3S19M", "9", "22M", "3", "11TC", "0", ""]
        assert rows["end3"][9:] == ["1", "16M3S", "16", "CTT", "0", "1", "0", "inferred_end"]
        assert rows["minus"][-1] == "reverse_unsupported"
        assert (stats.restored_5p_reads, stats.restored_3p_conversion_reads) == (1, 1)
        # the sorted BAM is written from the changed records
        with pysam.AlignmentFile(str(out / "barcode01_RPI_1_corrected.sort.bam")) as bam:
            starts = {read.query_name: read.reference_start for read in bam}
        assert starts["end5"] == 8

    def test_option_off_writes_no_tag_and_no_table(self, tmp_path: Path) -> None:
        records, out, _ = _run_sample(tmp_path, self.READS)
        assert (records["end3"].cigarstring, records["end5"].cigarstring) == ("16M3S", "3S19M")
        assert records["end5"].reference_start == 11
        assert not records["end3"].has_tag("r3")
        assert not (out / "barcode01_RPI_1_restored_ends.tsv").exists()

    def test_table_of_an_earlier_run_is_removed(self, tmp_path: Path) -> None:
        _, out, _ = _run_sample(tmp_path, self.READS, restore_ends=True)
        assert (out / "barcode01_RPI_1_restored_ends.tsv").exists()
        _run_sample(tmp_path, self.READS)
        assert not (out / "barcode01_RPI_1_restored_ends.tsv").exists()
