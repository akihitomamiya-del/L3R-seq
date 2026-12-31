"""Step 05: single-base runs of the consensus get the middle length of the reads."""

from __future__ import annotations

import os
import random
import re
import signal
import subprocess
import sys
import time
from collections import Counter
from collections.abc import Iterable
from pathlib import Path

import pytest

from l3rseq import homopolymer_vote
from l3rseq.homopolymer_vote import (
    CHANGES_HEADER,
    ENDS_HEADER,
    OPEN_HEADER,
    bin_name,
    fastq_sequences,
    main,
    median_length,
    read_fasta,
    revcomp,
    settle_ends,
    vote_file,
    vote_runs,
    vote_sequence,
)

LEFT = "GATTACAGGCTCACGTTGCT"  # ends in another base than the run
RIGHT = "CGTACCTGAGGATCCATGCA"


def molecule(run: int, base: str = "A") -> str:
    return LEFT + base * run + RIGHT


def measured(read: str) -> str | None:
    """What the vote reads between the two anchors, None when the read does not show the run."""
    run = homopolymer_vote._Run(0, 0, "A", LEFT[-12:], RIGHT[:12], "")
    texts = [homopolymer_vote._between(*pair, run) for pair in
             ((read, revcomp(read)), (revcomp(read), read))]
    assert None in texts
    return next((text for text in texts if text is not None), None)


class TestReads:
    """What a read shows between the anchors."""

    def test_run_between_the_anchors(self) -> None:
        assert measured(molecule(17)) == measured(revcomp(molecule(17))) == "A" * 17

    @pytest.mark.parametrize("inside", ["", "G", "AAAAGGAAAA", "AAAANAAAA", "GAAAAAAAA"])
    def test_anything_else_is_shown_as_it_is(self, inside: str) -> None:
        assert measured(LEFT + inside + RIGHT) == inside

    def test_an_anchor_that_is_missing_or_there_twice(self) -> None:
        assert measured(LEFT + molecule(12)) is None
        assert measured(molecule(12) + revcomp(RIGHT)) is None
        assert measured("ACGT" * 20) is None
        assert measured(molecule(12)[:-20]) is None

    def test_anchors_that_overlap_or_stand_in_the_other_order(self) -> None:
        assert measured(RIGHT + LEFT) is None
        run = homopolymer_vote._Run(0, 0, "A", "GCTATTCTGAGT", "GAGTCGCTGTCA", "")
        read = "CCGCTATTCTGAGTCGCTGTCACC"
        assert homopolymer_vote._between(read, revcomp(read), run) is None


class TestMedian:
    @pytest.mark.parametrize(
        ("values", "expected"),
        [([5], 5), ([3, 9, 4], 4), ([10, 12], 11), ([10, 13], 12), ([1, 2, 3, 100], 3)],
    )
    def test_median(self, values: list[int], expected: int) -> None:
        assert median_length(values) == expected

    def test_no_values(self) -> None:
        with pytest.raises(ValueError, match="no values"):
            median_length([])


class TestVoteSequence:
    def test_run_longer_than_the_reads_is_set_to_their_median(self) -> None:
        # what racon does: the consensus follows the longest read
        reads = [molecule(n) for n in (30, 31, 31, 32, 40)]
        new, changes = vote_sequence(molecule(40), reads)
        assert new == molecule(31)
        assert len(changes) == 1
        c = changes[0]
        assert (c.start, c.base, c.old_length, c.new_length) == (len(LEFT), "A", 40, 31)
        assert (c.reads_counted, c.read_min, c.read_max) == (5, 30, 40)
        assert (c.reads_pure, c.reads) == (5, 5)
        # a read without the anchors is one of the bin, and not counted
        c = vote_sequence(molecule(40), [*reads, "ACGT" * 30])[1][0]
        assert (c.new_length, c.reads_counted, c.reads_pure, c.reads) == (31, 5, 5, 6)

    def test_the_order_of_the_reads_does_not_matter(self) -> None:
        reads = [molecule(n) for n in (20, 26, 21, 35, 22, 22, 19)]
        first, _ = vote_sequence(molecule(35), reads)
        again, _ = vote_sequence(molecule(35), list(reversed(reads)))
        assert first == again == molecule(22)

    def test_run_that_agrees_with_the_reads_is_left(self) -> None:
        assert vote_runs(molecule(25), [molecule(25)] * 4) == (molecule(25), [], [])

    def test_short_run_is_not_looked_at(self) -> None:
        assert vote_runs(molecule(9), [molecule(7)] * 4) == (molecule(9), [], [])

    @pytest.mark.parametrize("others", [2, 3])
    def test_more_than_half_of_all_reads_must_show_the_run(self, others: int) -> None:
        reads = [molecule(20), molecule(21)] + ["ACGT" * 30] * others
        new, changes, left = vote_runs(molecule(30), reads)
        assert (new, changes) == (molecule(30), [])
        assert [(r.reads, r.anchored, r.pure, r.reason) for r in left] == [
            (2 + others, 2, 2, "too_few_reads")
        ]
        assert vote_sequence(molecule(30), [*reads, molecule(20), molecule(21)])[0] == molecule(21)

    def test_one_read_is_not_enough(self) -> None:
        assert vote_sequence(molecule(30), [molecule(20)]) == (molecule(30), [])

    def test_two_reads_give_their_mean(self) -> None:
        new, _ = vote_sequence(molecule(30), [molecule(20), molecule(25)])
        assert new == molecule(23)

    def test_reads_in_the_other_orientation_count(self) -> None:
        reads = [revcomp(molecule(n)) for n in (20, 21, 22)] + [molecule(21)]
        new, changes = vote_sequence(molecule(28), reads)
        assert new == molecule(21)
        assert changes[0].reads_counted == 4

    def test_absence_of_a_run_is_not_a_vote_for_deletion(self) -> None:
        new, changes, left = vote_runs(molecule(10), [molecule(0)] * 3)
        assert (new, changes) == (molecule(10), [])
        assert [(r.anchored, r.pure, r.reason) for r in left] == [(3, 0, "other_bases")]
        # with most reads against it such a read counts as one of length 0
        assert vote_sequence(molecule(30), [molecule(n) for n in (0, 20, 24)])[0] == molecule(20)

    def test_run_at_the_end_of_the_sequence_is_left(self) -> None:
        cons = LEFT + "A" * 30
        new, changes, left = vote_runs(cons, [LEFT + "A" * 20] * 4)
        assert (new, changes, [r.reason for r in left]) == (cons, [], ["near_end"])

    def test_two_runs_are_voted_separately(self) -> None:
        middle = "CGGTCATGACCTGAATCG"

        def two(a: int, t: int) -> str:
            return LEFT + "A" * a + middle + "T" * t + RIGHT

        reads = [two(15, 40), two(15, 41), two(16, 42)]
        new, changes = vote_sequence(two(18, 50), reads)
        assert new == two(15, 41)
        assert [(c.base, c.old_length, c.new_length) for c in changes] == [
            ("T", 50, 41),
            ("A", 18, 15),
        ]

    def test_case_of_the_consensus_is_kept_outside_the_run(self) -> None:
        cons = LEFT.lower() + "A" * 30 + RIGHT
        new, _ = vote_sequence(cons, [molecule(20)] * 3)
        assert new == LEFT.lower() + "A" * 20 + RIGHT

    def test_no_reads(self) -> None:
        new, changes, left = vote_runs(molecule(30), [])
        assert (new, changes) == (molecule(30), [])
        assert [(r.reads, r.reason) for r in left] == [(0, "too_few_reads")]


# --- made-up bins: runs between two sides that are nowhere else ----------------

_L, _M, _R = "GCTATTCTGAGT", "CTGACGTACTGC", "GTAAGCGCTGTC"
_X, _Y = "GCGCTAATTTGG", "CACCTTGCGTCT"


def _run(text: str) -> str:
    """``A20CA8`` as a sequence."""
    return "".join(b * int(n or 1) for b, n in re.findall(r"([ACGT])(\d*)", text))


def _between(text: str) -> str:
    return _L + _run(text) + _R


def _compact(seq: str) -> str:
    runs = (m[0] for m in re.finditer(r"(.)\1*", seq))
    return "".join(r[0] + (str(len(r)) if len(r) > 1 else "") for r in runs)


#: Reads that earlier rules got wrong (these also wrote other bases into a run): name, what racon
#: wrote, the reads.
_LEFT_ALONE = {
    "bin-wide-length": ("A20CA20", "A20CA20 A26CA20 A26CA20 A41 A41"),
    "bin-wide-length-and-C": ("A20CA20", "A20CA20 A26CA20 A26CA20 A20CA11GA8 A20CA11GA8"),
    "control-three": ("A43", "A20CA22 A22CA20 A21CA21 A43 A43"),
    "third-longer": ("A43", "A20CA22 A22CA20 A21CA25 A43 A43"),
    "part-without-witness": ("A22CA8", "A14CA8 A22CA8 A23 A31"),
    "two-close-places": ("A43", "A17CA25 A18CA24 A24CA18 A25CA17"),
    "nearly-one-place": ("A80", "A80 A30CA49 A48CA31"),
    "base-taken-out": ("A20CA22", "A43 A43 A43 A8CA34 A33CA9"),
    "one-base-twice": ("A17CACA12", "A18CA12 A16CA13 A19CA13 A18CA12 A17CA12"),
}


@pytest.mark.parametrize("name", _LEFT_ALONE)
def test_no_other_base_is_written_or_taken_out(name: str) -> None:
    racon, texts = _LEFT_ALONE[name]
    reads = [_between(text) for text in texts.split()]
    for cons in (_between(racon), revcomp(_between(racon))):
        for order in (reads, reads[::-1], [revcomp(r) for r in reads]):
            new, changes, left = vote_runs(cons, order)
            assert (new, changes) == (cons, [])
            assert left


def test_a_majority_does_not_lose_to_the_neighbouring_run() -> None:
    """Three of five reads have racon's version of the first run, whatever the second one is."""
    for first, other in (("A20CA20", "A26CA20"), ("A20", "A26")):
        for second, third in (("T20GT20", "T41"), ("T20", "T31")):
            reads = [
                _L + _run(first) + _M + _run(second) + _R,
                *[_L + _run(other) + _M + _run(second) + _R] * 2,
                *[_L + _run(first) + _M + _run(third) + _R] * 2,
            ]
            for cons in (reads[0], revcomp(reads[0])):
                assert vote_sequence(cons, reads) == (cons, [])


class TestOtherBases:
    """Bases inside a tail: they stay as racon wrote them, and the run is listed."""

    @pytest.mark.parametrize("inside", ["A20CA22", "A20CCA21", "C43", "A42C", "A9CA9CA23"])
    def test_a_run_most_reads_have_with_other_bases(self, inside: str) -> None:
        reads = [_between(inside)] * 3 + [_between("A40")] * 2
        new, changes, left = vote_runs(_between("A50"), reads)
        assert (new, changes) == (_between("A50"), [])
        assert [(r.start, r.length, r.reads, r.anchored, r.pure, r.reason) for r in left] == [
            (len(_L), 50, 5, 5, 2, "other_bases")
        ]

    def test_reads_with_other_bases_count_for_the_length(self) -> None:
        """Three of five reads have 43 bases there: they cannot lose to the 47 of the others."""
        reads = [_between(t) for t in ("A43", "A47", "A47", "A20CA22", "A42C")]
        assert vote_runs(_between("A43"), reads) == (_between("A43"), [], [])
        new, changes, _ = vote_runs(_between("A60"), reads)
        assert new == _between("A43")
        assert [(c.reads_counted, c.reads_pure, c.reads) for c in changes] == [(5, 3, 5)]

    @pytest.mark.parametrize(
        "racon",
        ["A20CA5", "A20CA8", "A8CA20", "A20CA6CA7", "A20CA5CA5GA9", "A30CA3CA9", "A20GCA8GCA8",
         "A20GTCA8CA8", "A14CA5CA5CA22", "A20CA20", "A6TA62"],
    )
    def test_a_run_that_racon_wrote_with_other_bases_is_left(self, racon: str) -> None:
        """The length of a part is the place of the base beside it."""
        first = int(re.findall(r"\d+", racon)[0])
        reads = [_between(racon.replace(str(first), str(first - k), 1)) for k in (1, 1, 2, 3)]
        for cons in (_between(racon), revcomp(_between(racon))):
            new, changes, left = vote_runs(cons, reads)
            assert (new, changes) == (cons, [])
            assert {(r.reason, r.anchored, r.pure) for r in left} == {("interrupted", 0, 0)}
            assert [r.start for r in left] == sorted(r.start for r in left)
            assert len(left) == len([n for n in re.findall(r"A(\d+)", racon) if int(n) >= 10])

    @pytest.mark.parametrize(
        "bridge",
        # the first three: read from the first run nothing goes on in
        # CGA4TA4G; read from the last one it does, and only the last one was left alone
        ["T", "CA4CA4C", "CGA4TA4G", "C2A4CA4C", "CA4CA4C2", "C2A4CA4C2", "GTCACACACACACTG",
         "CGTA4CA5CCA4G", "CCA4CA6CA4CC"],
    )
    @pytest.mark.parametrize("sizes", [(20, 20, 21, 23, 24, 24), (19, 20, 21, 26, 27, 28, 33)])
    def test_no_long_part_of_a_tract_is_voted(self, bridge: str, sizes: tuple[int, ...]) -> None:
        """Every read has the pure first part, and other lengths of it than racon."""
        racon = _between(f"A29{bridge}A22")
        for turn in (str, revcomp):
            reads = [turn(_between(f"A{n}{bridge}A22")) for n in sizes]
            new, changes, left = vote_runs(turn(racon), reads)
            assert (new, changes) == (turn(racon), [])
            assert [r.reason for r in left] == ["interrupted", "interrupted"]

    @pytest.mark.parametrize("bases", ["GTCGATGAGTCG", "CACTGGCACACC", "CA4CCA4CACTGG"])
    def test_two_runs_with_other_bases_between_them_are_voted(self, bases: str) -> None:
        racon, read = _between(f"A29{bases}A22"), _between(f"A24{bases}A19")
        for turn in (str, revcomp):
            new, changes, left = vote_runs(turn(racon), [turn(read)] * 3)
            assert (new, len(changes), left) == (turn(read), 2, [])

    def test_the_parts_of_a_tract_are_treated_alike_in_random_ones(self) -> None:
        """The rule again, written gap by gap."""
        rng = random.Random(20261229)
        seen: Counter[str] = Counter()
        for _ in range(6000):
            parts = [rng.choice([1, 2, 4, 4, 5, 8]) for _ in range(rng.randrange(6))]
            gaps = ["".join(rng.choices("CGT", k=rng.choice([1, 1, 1, 2, 3, 4])))
                    for _ in range(len(parts) + 1)]
            between = "".join(g + "A" * n for g, n in zip(gaps, [*parts, 0], strict=True))
            sizes = [99, *parts, 99]
            tract = all(len(gap) == 1 or len(gap) < 4 and max(sizes[i : i + 2]) >= 5
                        for i, gap in enumerate(gaps))
            cons = _L + "A" * 20 + between + "A" * 17 + _R
            reads = [_L + "A" * a + between + "A" * b + _R
                     for a, b in ((18, 15), (18, 14), (17, 15))]
            for turn in (str, revcomp):
                new, changes, left = vote_runs(turn(cons), [turn(read) for read in reads])
                reasons = [r.reason for r in left]
                if tract:
                    assert (new, reasons) == (turn(cons), ["interrupted"] * 2), between
                elif len(between) < 12:
                    assert set(reasons) <= {"interrupted", "next_to_run"} and not changes, between
                    assert len(reasons) == 2
                seen["tract" if tract else "close" if len(between) < 12 else "one of them left"
                     if "interrupted" in reasons else "both voted" if len(changes) == 2
                     else "other"] += 1
        kinds = ("tract", "close", "one of them left", "both voted")
        assert all(seen[kind] > 100 for kind in kinds), seen

    @pytest.mark.parametrize("beside", ["CA4GTAAGCG", "CGTCA8", "GGGTGGA8", "CCA4GTAAG"])
    def test_bases_of_the_gene_beside_a_run_are_no_part_of_it(self, beside: str) -> None:
        reads = [_between(f"A{n}{beside}") for n in (19, 20, 21)]
        new, changes, left = vote_runs(_between(f"A24{beside}"), reads)
        assert (new, len(changes), left) == (reads[1], 1, [])

    def test_a_read_with_another_text_inside_is_read_quickly(self) -> None:
        # a pattern that can match in many ways took hours for one such read
        reads = [_between("A400CCA400")] * 3
        assert vote_sequence(_between("A800"), reads) == (_between("A800"), [])
        cons = _between("A400CCA3CA3CCA400")
        assert vote_sequence(cons, [cons] * 3) == (cons, [])


class TestNeighbours:
    """Runs that are close to each other."""

    def test_adjacent_runs_do_not_combine_disjoint_half_votes(self) -> None:
        def pair(a: int, t: int) -> str:
            return LEFT + "A" * a + "T" * t + RIGHT

        new, changes, left = vote_runs(pair(10, 10), [pair(7, 10), pair(10, 6)] * 2)
        assert (new, changes) == (pair(10, 10), [])
        assert [r.reason for r in left] == ["next_to_run"] * 2

    @pytest.mark.parametrize("gap", ["GTCG", "CGGACTGGCGC"])
    def test_a_run_inside_the_anchor_of_another(self, gap: str) -> None:
        cons, read = _between("A15" + gap + "A24"), _between("A12" + gap + "A21")
        new, changes, left = vote_runs(cons, [read] * 4)
        assert (new, changes) == (cons, [])
        assert {r.reason for r in left} == {"next_to_run"}

    def test_every_run_is_judged_by_itself(self) -> None:
        """Also runs so close that they share some of the bases beside them."""
        def two(first: str, second: str) -> str:
            return _L + _run(first) + _M + _run(second) + _R

        # two of three reads show each run, only one shows both
        cons, read = two("A20", "T24"), two("A19", "T10GT10")
        new, changes, left = vote_runs(cons, [read, read[:-1] + "A", "A" + read[1:]])
        assert (new, len(changes)) == (two("A19", "T24"), 1)
        assert [(r.base, r.anchored, r.reason) for r in left] == [("T", 2, "other_bases")]
        # an error beside the first of three runs does not keep the third from its length
        ends = "CTTGACGGATCGTTACGCTGCC"

        def three(last: int, front: str = _L) -> str:
            return front + "A" * 20 + _M + "T" * 20 + _R + "A" * last + ends

        reads = [three(15), three(15, _L[:-3] + "CCC"), three(15, _L[:-3] + "GGG")]
        new, changes, left = vote_runs(three(20), reads)
        assert (new, [c.reads_pure for c in changes]) == (three(15), [3])
        assert [(r.anchored, r.reason) for r in left] == [(1, "too_few_reads")]


class TestStrands:
    """A read has one strand, for all its runs and both its ends."""

    GAP = "TACAGTGTCACTGTGAAGTTGGCTACTCACTG"

    def test_unanimous_copies_with_an_inverted_decoy_keep_the_run(self) -> None:
        for extra in ("", _L):
            seq = _L + "A" * 10 + _M + extra + revcomp(_L + _M)
            assert vote_sequence(seq, [seq, seq]) == (seq, [])
            assert vote_sequence(seq, [seq, revcomp(seq)]) == (seq, [])

    def test_ambiguous_read_cannot_prefer_the_first_strand_tried(self) -> None:
        read = molecule(16) + revcomp(molecule(12))
        assert vote_sequence(molecule(25), [read, revcomp(read)]) == (molecule(25), [])

    def test_a_read_with_two_orientations_counts_for_no_run(self) -> None:
        cons = _L + "A" * 20 + _R + self.GAP + _X + "T" * 20 + _Y
        read = _L + "A" * 17 + _R + self.GAP + revcomp(_X + "T" * 14 + _Y)
        new, changes, left = vote_runs(cons, [read] * 4)
        assert (new, changes) == (cons, [])
        assert [(r.anchored, r.reason) for r in left] == [(0, "too_few_reads")] * 2

    def test_one_inverted_flank_is_enough_to_disqualify_a_read(self) -> None:
        """The partner of the inverted flank has an error: no pair contradicts the other run."""
        cons = _L + "A" * 22 + _R + _M + _X + "T" * 24 + _Y
        for beside in (_X, _X[:5] + revcomp(_X[5]) + _X[6:]):
            read = _L + "A" * 15 + _R + _M + beside + "T" * 24
            for seq in (cons, revcomp(cons)):
                reads = [read + revcomp(_Y)] * 3 + [cons] * 2
                assert vote_sequence(seq, reads) == (seq, [])
            # the same read without the inverted flank counts
            assert vote_sequence(cons, [read + _Y] * 3 + [cons] * 2)[0] != cons

    def test_every_part_of_a_stretch_can_tell_the_strand(self) -> None:
        """Start, quarters and end of the stretch between two runs, and of those outside them."""
        rng = random.Random(9)
        sides = ["".join(rng.choices("ACG", k=60)) for _ in range(3)]
        cons = sides[0] + "T" * 20 + sides[1] + "T" * 24 + sides[2]
        found = 0
        for k, side in enumerate(sides):
            first, last = (10 if k == 0 else 0), (38 if k == 2 else 48)
            for i in sorted({first, last, first + (last - first) // 4, (first + last) // 2,
                             last - (last - first) // 4}):
                mark = side[i : i + 12]
                assert mark in homopolymer_vote._marks(cons, 10, 12)
                turned = [*sides]
                turned[k] = side[:i] + revcomp(mark) + side[i + 12 :]
                read = turned[0] + "T" * 14 + turned[1] + "T" * 18 + turned[2]
                for seq in (cons, revcomp(cons)):
                    assert vote_sequence(seq, [read] * 3 + [cons] * 2) == (seq, [])
                    assert homopolymer_vote.oriented(seq, [read, cons])[0] == ("", "")
                found += 1
        assert found == 15

    def test_the_runs_and_the_ends_use_the_same_strand(self, tmp_path: Path) -> None:
        """A read whose middle part is inverted shortened the run backward and added a base to
        the first end forward."""
        rng = random.Random(778)
        left, right = ("".join(rng.choices("ACGT", k=k)) for k in (100, 230))
        cons = left + _between("A20") + right
        read = "G" + left + revcomp(_between("A14")) + right
        reads = [read] * 3 + [cons] * 2
        new, changes, _ = vote_runs(cons, reads)
        assert not (changes and settle_ends(new, reads)[1])
        assert (new, settle_ends(new, reads)) == (cons, (cons, []))
        # as step 05 does it, and without the inversion both are changed
        assert _step05(tmp_path, cons, reads)[0] == cons
        read = "G" + left + _between("A14") + right
        assert _step05(tmp_path, cons, [read] * 3 + [cons] * 2)[0] == read


# --- first and last bases ----------------------------------------------------

_BODY = "CAAGCAGAAGACGGCATACGAGATACCTTGGATCGTAACCGTTAGGCTTACGATCCGA"


class TestEnds:
    @pytest.mark.parametrize("flip", [False, True])
    @pytest.mark.parametrize(
        ("written", "reads", "want"),
        [
            # racon dropped a base that six of eight reads have
            (_BODY[1:], [_BODY] * 6 + [_BODY[2:]] * 2, _BODY),
            # the seed read brought a base of its own
            ("G" + _BODY, [_BODY] * 6 + ["G" + _BODY], _BODY),
            # half of the reads, or only two of them, decide nothing
            ("G" + _BODY, [_BODY] * 3 + ["G" + _BODY] * 3, "G" + _BODY),
            ("G" + _BODY, [_BODY] * 2, "G" + _BODY),
            # longer reads of other lengths do not lengthen the sequence
            (_BODY, [_BODY, "TT" + _BODY, "ACG" + _BODY, _BODY[1:], _BODY], _BODY),
            # up to ten bases, and only known ones
            (_BODY, ["G" * 10 + _BODY] * 3 + [_BODY] * 2, "G" * 10 + _BODY),
            (_BODY, ["G" * 11 + _BODY] * 3 + [_BODY] * 2, _BODY),
            (_BODY, ["N" + _BODY + "N"] * 3 + [_BODY] * 2, _BODY),
            (_BODY, ["G" + _BODY] * 3 + [_BODY] * 3, _BODY),
        ],
    )
    def test_ends_are_those_of_more_than_half_of_the_reads(
        self, written: str, reads: list[str], want: str, flip: bool
    ) -> None:
        if flip:
            written, want = revcomp(written), revcomp(want)
        mixed = [r if i % 2 else revcomp(r) for i, r in enumerate(reads)]
        new, changes = settle_ends(written, mixed)
        assert new == want
        assert len(changes) == (written != want)
        assert settle_ends(new, mixed) == (new, [])

    def test_inverted_start_is_not_a_vote_for_the_other_end(self) -> None:
        rng = random.Random(123)
        core = "C" + "".join(rng.choices("ACGT", k=512))
        tail = revcomp(_L[1:] + "A")
        original = "G" + _L + core + tail
        # The third read has an inverted copy of the last anchor at its start.
        # All five read bodies have the same orientation, only two end in CC.
        reads = [
            original,
            original,
            "G" + _L + "A" + core[1:] + "TACG" + tail[4:],
            "GAT" + _L[3:] + core + tail + "CC",
            "GCG" + _L[3:] + core + tail + "CC",
        ]
        for seq in (original, revcomp(original)):
            assert settle_ends(seq, reads) == (seq, [])
            mixed = [r if i % 2 else revcomp(r) for i, r in enumerate(reads)]
            assert settle_ends(seq, mixed[::-1]) == (seq, [])

    def test_both_ends_can_agree_when_inner_markers_are_missing(self) -> None:
        core = "TCCATTCATCGATCAGTTTACTGATCGTTACCCCTAGATTAGTCTAGTATCT"
        original = _L + core + _R
        reads = [_L + "N" * len(core) + _R] * 4 + ["G" + original] * 2
        assert settle_ends("G" + original, reads)[0] == original
        assert settle_ends(revcomp("G" + original), reads)[0] == revcomp(original)
        # one end alone, or two that contradict each other, tell nothing
        for other in ("N" * len(_R), _L[::-1], revcomp(_R)):
            reads = [_L + "N" * len(core) + other] * 4 + ["G" + original] * 2
            assert settle_ends("G" + original, reads) == ("G" + original, [])


    def test_an_end_on_the_other_strand_disqualifies_a_read(self) -> None:
        """The pieces inside a read told one strand, the last anchor, inverted at its start, the
        other one, and the read counted for the first end."""
        cons = _L + _M + _X + _Y + revcomp(_L[1:] + "A")
        read, plain = ("G" + _L + a + _M + _X + _Y + _R for a in ("A", ""))
        for turn in (str, revcomp):
            seq = turn(cons)
            assert homopolymer_vote.oriented(seq, [read, revcomp(read)]) == [("", "")] * 2
            assert settle_ends(seq, [read] * 3 + [cons] * 2) == (seq, [])
            assert settle_ends(seq, [plain] * 3 + [cons] * 2)[0] == turn("G" + cons)

    def test_two_inverted_ends_disqualify_a_read_for_the_runs_as_well(self) -> None:
        rng = random.Random(1115)
        inner = ["".join(rng.choices("ACGT", k=k)) for k in (50, 44)]
        first, last = "GTGCGTGATGCA", _M

        def seq(n: int, front: str, back: str) -> str:
            return front + inner[0] + _between(f"A{n}") + inner[1] + back

        cons = seq(17, first, last)
        for read, counts in ((seq(12, revcomp(last), revcomp(first)), False),
                             (seq(12, first, last), True)):
            for turn in (str, revcomp):
                new = vote_sequence(turn(cons), [read] * 3 + [cons] * 2)[0]
                assert new == turn(seq(12, first, last) if counts else cons)


# --- random bins ---------------------------------------------------------------


def _random_bin(rng: random.Random) -> tuple[str, list[str], list[tuple[str, str, str]], bool]:
    """A consensus with one or two runs, its reads, (left, right, base) for each run, and
    whether a read has a part of the other strand."""
    sides = ["".join(rng.choices("ACGT", k=30)) for _ in range(3)]
    gap = rng.choice([12, 15, 23, 24, 40])
    sides[1] = "".join(rng.choices("ACGT", k=gap))
    bases = [rng.choice("ACGT") for _ in range(2)]
    for base, (a, b) in zip(bases, ((0, 1), (1, 2)), strict=True):
        other = [x for x in "ACGT" if x != base]
        sides[a] = sides[a][:-1] + rng.choice(other)
        sides[b] = rng.choice(other) + sides[b][1:]
    size = [rng.choice([10, 14, 25, 60]) for _ in bases]

    def text(k: int, wild: bool) -> str:
        n = max(0 if wild else 1, size[k] + rng.choice([0, 0, 0, -1, 1, 2, 5, -4, 40]))
        run = bases[k] * n
        if n > 2 and rng.random() < (0.35 if wild else 0.12):
            i = rng.randrange(n)
            run = run[:i] + rng.choice("ACGTN" if wild else "ACGT") + run[i + 1 :]
        return run

    cons = sides[0] + text(0, False) + sides[1] + text(1, False) + sides[2]
    reads, mixed = [], False
    for _ in range(rng.randint(1, 9)):
        parts = [sides[0], text(0, True), sides[1], text(1, True), sides[2]]
        for k in (0, 2, 4):
            if rng.random() < 0.12:  # an error in a side
                i = rng.randrange(len(parts[k]))
                parts[k] = parts[k][:i] + rng.choice("ACGT") + parts[k][i + 1 :]
        if rng.random() < 0.05:
            parts[rng.randrange(5)] = revcomp(parts[1] + parts[2])
            mixed = True
        read = "".join(parts)
        reads.append(read if rng.random() < 0.5 else revcomp(read))
    runs = [(sides[k][-12:], sides[k + 1][:12], bases[k]) for k in range(2)]
    return cons, reads, runs, mixed


#: Reasons for which no read is looked at.
NOT_JUDGED = {"near_end", "interrupted", "next_to_run", "anchors_not_unique"}


def test_what_the_rule_promises_holds_in_random_bins() -> None:
    """Checked without the functions of the vote, for each run by the 12 bases beside it."""
    rng = random.Random(20261228)
    seen: Counter[str] = Counter()

    def inside(seq: str, left: str, right: str) -> str | None:
        """The text between two sides that a sequence has once each, on one strand."""
        for one, other in ((seq, revcomp(seq)), (revcomp(seq), seq)):
            if one.count(left) == one.count(right) == 1 and not (
                    left in other or right in other):
                a, b = one.index(left) + len(left), one.index(right)
                return one[a:b] if a <= b else None
        return None

    for _ in range(6000):
        cons, reads, runs, mixed = _random_bin(rng)
        new, changes, left_open = vote_runs(cons, reads)
        mirrored = vote_runs(revcomp(cons), reads[::-1])
        assert mirrored[0] == revcomp(new)
        size = len(cons)
        for ours, theirs in ((left_open, mirrored[2]), (changes, mirrored[1])):
            spans = sorted(size - r.start - getattr(r, "length", getattr(r, "old_length", 0))
                           for r in theirs)
            assert spans == sorted(r.start for r in ours)
        assert vote_runs(new, reads)[:2] == (new, [])  # a second vote changes nothing
        # everything but the lengths of the long runs is as before
        assert re.sub(r"(.)\1{0,}", r"\1", new) == re.sub(r"(.)\1{0,}", r"\1", cons)
        places = [r.start for r in changes] + [r.start for r in left_open]
        assert len(set(places)) == len(places)
        for change in changes:
            assert cons[change.start : change.start + change.old_length] == (
                change.base * change.old_length)
            assert change.new_length != change.old_length >= 10
        for left, right, base in runs:
            before, after = inside(cons, left, right), inside(new, left, right)
            if before is None or after is None or len(before) < 10 or before.strip(base):
                continue
            texts = [t for read in reads if (t := inside(read, left, right)) is not None]
            pure = [len(t) for t in texts if t and not t.strip(base)]
            half = len(reads) / 2
            for value, n in Counter(map(len, texts)).items():
                if n > half:
                    assert len(after) in (value, len(before))
                    if value == len(before):
                        assert after == before
                    seen["a length has the majority"] += 1
            start = cons.index(left) + len(left)
            judged = not any(r.start == start and r.reason in NOT_JUDGED for r in left_open)
            for text, n in Counter(texts).items():
                if n > half and text == before:
                    assert after == before
                if n > max(half, 1) and text and not text.strip(base) and judged and not mixed:
                    assert after == text  # a pure run that most reads have is written
                    seen["a run has the majority"] += 1
            if after != before:
                assert len(pure) > half and min(pure) <= len(after) <= max(pure)
                lengths = sorted(map(len, texts))
                middle = (lengths[(len(lengths) - 1) // 2], lengths[len(lengths) // 2])
                # (a read with places on both strands is not counted by the vote)
                if sum(middle) / 2 <= len(after) <= sum(middle) / 2 + 0.5:
                    seen["the middle of the reads"] += 1
                seen["changed"] += 1
            elif len(pure) <= half:
                seen["left"] += 1
    assert min(seen.values()) > 500 and len(seen) == 5, seen
    assert seen["the middle of the reads"] > 0.98 * seen["changed"], seen


# --- files -------------------------------------------------------------------


def _step05(folder: Path, cons: str, reads: list[str], *options: str) -> tuple[str, ...]:
    """The command of step 05 on a bin: the sequence and the rows of the three tables."""
    folder = folder / f"bin{len(list(folder.iterdir()))}"
    folder.mkdir()
    (folder / "umi1bins.fastq").write_text(
        "".join(f"@r{i}\n{read}\n+\n{'I' * len(read)}\n" for i, read in enumerate(reads)))
    (folder / "c.fa").write_text(f">umi1bins;ubs={len(reads)}\n{cons}\n")
    tables = [folder / f"{name}.tsv" for name in ("changes", "open", "ends")]
    words = ["--consensus", folder / "c.fa", "--bins", folder, "--out", folder / "o.fa",
             *(w for t in tables for w in (f"--{t.stem}", t)), *options]
    assert main([str(w) for w in words]) == 0
    heads = (CHANGES_HEADER, OPEN_HEADER, ENDS_HEADER)
    rows = [t.read_text().splitlines() for t in tables]
    assert [r[0] for r in rows] == list(heads)
    assert all(len(row.split("\t")) == len(r[0].split("\t")) for r in rows for row in r)
    return (folder / "o.fa").read_text().splitlines()[1], *("\n".join(r[1:]) for r in rows)


def _bins(folder: Path, n: int) -> list[str]:
    """``n`` bins of three reads each, and the words of the command for them."""
    for i in range(n):
        reads = "".join(f"@r{i}\n{molecule(20)}\n+\n{'I' * len(molecule(20))}\n" * 3)
        (folder / f"umi{i}bins.fastq").write_text(reads)
    (folder / "c.fa").write_text("".join(f">umi{i}bins;ubs=3\n{molecule(23)}\n" for i in range(n)))
    table = str(folder / "changes.tsv")
    return ["--consensus", str(folder / "c.fa"), "--bins", str(folder),
            "--out", str(folder / "c.fa"), "--changes", table]


def _runs(pid: str) -> bool:
    try:
        return Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()[0] != "Z"
    except OSError:
        return False


class TestFiles:
    def test_read_fasta_and_fastq(self) -> None:
        assert read_fasta([">a;ubs=3\n", "ACG\n", "T\n", ">b\n", "GG\n"]) == [
            ("a;ubs=3", "ACGT"),
            ("b", "GG"),
        ]
        assert fastq_sequences(["@r\n", "acgt\n", "+\n", "IIII\n"]) == ["ACGT"]
        assert bin_name("umi12bins;ubs=40") == "umi12bins"

    def _sample(self, tmp_path: Path) -> tuple[Path, Path]:
        bins = tmp_path / "UMIclusterfull" / "0"
        bins.mkdir(parents=True)
        for name, runs in (("umi1bins", (30, 31, 31, 32, 40)), ("umi2bins", (25, 25, 25)),
                           ("umi3bins", (12, 12))):
            with open(bins / f"{name}.fastq", "w") as out:
                for k, n in enumerate(runs):
                    seq = molecule(n)
                    out.write(f"@r{k}\n{seq}\n+\n{'I' * len(seq)}\n")
        cons = tmp_path / "consensus_s.fa"
        cons.write_text(
            f">umi1bins;ubs=5\n{molecule(40)}\n>umi2bins;ubs=3\n{molecule(25)}\n"
            f">umi3bins;ubs=2\n{molecule(12)}\n"
        )
        return cons, tmp_path / "UMIclusterfull"

    @pytest.mark.parametrize("threads", [1, 2])
    def test_vote_file_in_place(self, tmp_path: Path, threads: int) -> None:
        cons, bins = self._sample(tmp_path)
        changes = tmp_path / "runs.tsv"
        assert vote_file(cons, bins, cons, changes, threads=threads) == (3, 1, 0)
        assert cons.read_text() == (
            f">umi1bins;ubs=5\n{molecule(31)}\n>umi2bins;ubs=3\n{molecule(25)}\n"
            f">umi3bins;ubs=2\n{molecule(12)}\n"
        )
        assert changes.read_text().splitlines() == [
            CHANGES_HEADER,
            f"umi1bins\t{len(LEFT)}\tA\t40\t31\t5\t30\t40\t5\t5",
        ]
        assert not (tmp_path / "consensus_s.fa.tmp").exists()

    def test_main(self, tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
        cons, bins = self._sample(tmp_path)
        out = tmp_path / "voted.fa"
        assert main(["--consensus", str(cons), "--bins", str(bins), "--out", str(out)]) == 0
        assert capsys.readouterr().out == "3\t1\t0\n"
        assert molecule(31) in out.read_text()
        assert molecule(40) in cons.read_text()  # the input is not touched

    def test_a_process_that_was_killed(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capfd: pytest.CaptureFixture[str]
    ) -> None:
        """An error, no endless waiting, and the sequences stay as they were."""
        words = _bins(tmp_path, 6)
        before = (tmp_path / "c.fa").read_text()

        def no_memory(lines: Iterable[str]) -> list[str]:
            if "@r1" in list(lines)[0]:  # the second bin
                os.kill(os.getpid(), signal.SIGKILL)
            return []

        monkeypatch.setattr(homopolymer_vote, "fastq_sequences", no_memory)
        assert main([*words, "--threads", "3"]) == 1
        assert "a process of the vote ended with status -9" in capfd.readouterr().err
        assert (tmp_path / "c.fa").read_text() == before
        assert not list(tmp_path.glob("*.tsv"))

    def test_no_process_is_left_when_the_program_was_killed(self, tmp_path: Path) -> None:
        """Also with more to say than a pipe holds (64 kB)."""
        words = _bins(tmp_path, 6)
        slow = ("import sys, time\nfrom l3rseq import homopolymer_vote as v\n"
                "v._vote_record = lambda job: time.sleep(0.4) or 'x' * 300000\n"
                "v.main(sys.argv[1:])\n")
        env = dict(os.environ, PYTHONPATH=os.pathsep.join(sys.path))
        command = [sys.executable, "-c", slow, *words, "--threads", "3"]
        with subprocess.Popen(command, env=env) as run:
            children = Path(f"/proc/{run.pid}/task/{run.pid}/children")
            until = time.monotonic() + 20
            while len(found := children.read_text().split()) < 3 and time.monotonic() < until:
                time.sleep(0.01)
            run.kill()
        assert len(found) == 3
        until = time.monotonic() + 20
        while (left := [p for p in found if _runs(p)]) and time.monotonic() < until:
            time.sleep(0.05)
        assert not left

    @pytest.mark.parametrize("threads", ["1", "2"])
    def test_a_sequence_without_its_bin(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str], threads: str
    ) -> None:
        """An error: another folder was named, or files are gone. Nothing is written."""
        words = _bins(tmp_path, 3)
        before = (tmp_path / "c.fa").read_text()
        (tmp_path / "umi1bins.fastq").unlink()
        assert main([*words, "--threads", threads]) == 1
        assert "1 sequence(s) without a bin in" in capsys.readouterr().err
        assert (tmp_path / "c.fa").read_text() == before
        assert not list(tmp_path.glob("*.tsv"))

    def test_the_sequences_are_replaced_last(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """A table that cannot be written leaves them as they were."""
        words = _bins(tmp_path, 2)
        before = (tmp_path / "c.fa").read_text()
        words[-1] = str(tmp_path / "no/changes.tsv")
        assert main(words) == 1
        assert "no" in capsys.readouterr().err
        assert (tmp_path / "c.fa").read_text() == before
        assert main(_bins(tmp_path, 2)) == 0
        assert (tmp_path / "c.fa").read_text() == before.replace(molecule(23), molecule(20))

    def test_main_missing_input(self, tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
        rc = main(
            ["--consensus", str(tmp_path / "no.fa"), "--bins", str(tmp_path), "--out", "x.fa"]
        )
        assert rc == 1
        assert "ERROR" in capsys.readouterr().err

    def test_runs_that_are_left_are_listed(self, tmp_path: Path) -> None:
        new, changes, left, ends = _step05(tmp_path, molecule(70), [
            LEFT + "A" * n + "C" + "A" * (69 - n) + RIGHT for n in (10, 35, 60)])
        assert (new, changes, ends) == (molecule(70), "", "")
        assert left == f"umi1bins\t{len(LEFT)}\tA\t70\t3\t3\t0\tother_bases"
        new, changes, left, ends = _step05(tmp_path, LEFT + "A" * 30, [LEFT + "A" * 30] * 3)
        assert left == f"umi1bins\t{len(LEFT)}\tA\t30\t3\t0\t0\tnear_end"

    def test_the_rows_are_in_the_order_of_the_sequence(self, tmp_path: Path) -> None:
        def three(a: int, t: int, c: int) -> str:
            return _between(f"A{a}{_M}T{t}{_X}C{c}")

        reads = [three(12, 15, 30)] * 3
        new, changes, left, _ = _step05(tmp_path, three(20, 21, 30), reads)
        assert (new, left) == (reads[0], "")
        assert [row.split("\t")[1:5] for row in changes.splitlines()] == [
            ["12", "A", "20", "12"], ["44", "T", "21", "15"]]

    def test_the_options_count_everywhere(self, tmp_path: Path) -> None:
        run = _step05(tmp_path, molecule(23), [molecule(11)] * 3, "--min-reads", "4")
        assert (run[0], run[2].split("\t")[-1]) == (molecule(23), "too_few_reads")
        run = _step05(tmp_path, molecule(23), [molecule(11)] * 4, "--min-reads", "4")
        assert run[0] == molecule(11)
        run = _step05(tmp_path, _between("A4"), [_between("A3")] * 4, "--min-run", "3")
        assert run[0] == _between("A3")
        run = _step05(tmp_path, molecule(23), [molecule(11)], "--min-reads", "1")
        assert run[0] == molecule(11)
        # an anchor that is there twice, with 6 bases of it and not with 12
        cons = "TTCCTGAGT" + _between("A20")
        reads = ["TTCCTGAGT" + _between("A16")] * 3
        assert _step05(tmp_path, cons, reads, "--anchor", "5")[2].endswith("anchors_not_unique")
        assert _step05(tmp_path, cons, reads)[0] == reads[0]
