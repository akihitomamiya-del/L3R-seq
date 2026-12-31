"""Indel-pair repair of step 09 (``--repair-indel-pairs``).

The sequences are the two situations found in the PacBio 4sU pulse-chase
data (ccmB): an editing-site cluster inside the read (two edited C with a
converted U between them) and the editing site 7 nt after the read start.
The alignments "as mapped" are written the way minimap2 (preset lr:hq)
reports such molecules.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pysam
import pytest

from l3rseq.indel_pairs import IndelRepair, repair_indel_pairs, sites_of_the_run
from l3rseq.tail_correct import (
    CorrectionResult,
    ReadKind,
    _load_reference,
    compute_correction,
    tail_correct_directory,
    tail_correct_sample,
)
from l3rseq.variants import call_variants

pytestmark = pytest.mark.usefixtures("no_records")

# ---------------------------------------------------------------------------
# Test sequences
# ---------------------------------------------------------------------------

_LEFT = "ACGGATCCGA"  # reference positions 1-10
_RIGHT = "AGGCATGCAAGCTAGGCATCCGATCGGA"  # positions 19-46

#: Cluster as in ccmB +548..555: G T T T C T C G at positions 11-18, editing
#: sites at 15 and 17.
REF_ID = _LEFT + "GTTTCTCG" + _RIGHT
SITES_ID = frozenset({"15CT", "17CT"})
#: Molecule edited at 15 and 17 with U16 converted. True reading: 3 mismatches.
READ_ID = _LEFT + "GTTTTCTG" + _RIGHT
#: As mapped: one T inserted after 14, C17 deleted.
CIGAR_ID = "14M1I2M1D29M"

#: Mirror case, deletion first: G C T C T T T G at 11-18, sites 12 and 14.
REF_DI = _LEFT + "GCTCTTTG" + _RIGHT
SITES_DI = frozenset({"12CT", "14CT"})
#: Edited at 12 and 14 with U13 converted.
READ_DI = _LEFT + "GTCTTTTG" + _RIGHT
#: As mapped: C12 deleted, one T inserted before 18.
CIGAR_DI = "11M1D5M1I29M"

#: Read start as in ccmB (reads start at A, position 5 here; editing site at
#: 12 in C TTTTT c TT G).
_START_TAIL = "GAACTATATCATAAACTGATC"  # positions 15-35
REF_START = "GACG" + "ACTTTTTCTT" + _START_TAIL
SITES_START = frozenset({"12CT"})
#: Edited at 12 with U7 converted; mapped with 2 clipped bases and C12 deleted.
READ_START_D = "ACCTTTTTTT" + _START_TAIL
CIGAR_START_D = "2S6M1D23M"
POS_START_D = 6
#: Edited at 12 with U11 converted; mapped with 2 clipped bases and one T
#: inserted.
READ_START_I = "ACTTTTCTTT" + _START_TAIL
CIGAR_START_I = "2S5M1I23M"
POS_START_I = 8


def _repair(
    cigar: str,
    read: str,
    pos: int,
    ref: str,
    sites: frozenset[str],
    count_pattern: str = "TC",
    **limits: int,
) -> IndelRepair:
    return repair_indel_pairs(
        cigar_str=cigar,
        read_seq=read,
        aln_start=pos,
        ref_seq=ref,
        known_variants=sites,
        count_pattern=count_pattern,
        **limits,
    )


def _variants(read: str, repair: IndelRepair, ref: str) -> str:
    """Mismatches of the repaired alignment, as step 09 writes them (VR tag)."""
    return call_variants(read, repair.cigar, ref, repair.aln_start, "CT", "TC").variants_str


# ---------------------------------------------------------------------------
# Pair form
# ---------------------------------------------------------------------------


class TestPair:
    def test_the_mapped_alignment_hides_the_edits(self) -> None:
        """Without repair: no mismatch at all (sites read as unedited/deleted)."""
        assert call_variants(READ_ID, CIGAR_ID, REF_ID, 1, "CT", "TC").variants_str == ""

    def test_insertion_then_deletion(self) -> None:
        r = _repair(CIGAR_ID, READ_ID, 1, REF_ID, SITES_ID)
        assert r.cigar == "46M"
        assert r.aln_start == 1
        assert len(r.windows) == 1
        w = r.windows[0]
        assert (w.ref_start, w.ref_end, w.kind) == (15, 17, "pair")
        assert w.mismatches == ("15CT", "16TC", "17CT")
        assert _variants(READ_ID, r, REF_ID) == "15CT;16TC;17CT;"

    def test_deletion_then_insertion(self) -> None:
        r = _repair(CIGAR_DI, READ_DI, 1, REF_DI, SITES_DI)
        assert r.cigar == "46M"
        assert [(w.ref_start, w.ref_end) for w in r.windows] == [(12, 17)]
        assert _variants(READ_DI, r, REF_DI) == "12CT;13TC;14CT;"

    def test_site_not_listed_is_left_as_mapped(self) -> None:
        r = _repair(CIGAR_ID, READ_ID, 1, REF_ID, frozenset({"15CT"}))
        assert r == IndelRepair(cigar=CIGAR_ID, aln_start=1, windows=())

    def test_without_count_pattern_the_conversion_is_not_explained(self) -> None:
        r = _repair(CIGAR_ID, READ_ID, 1, REF_ID, SITES_ID, count_pattern="")
        assert r.windows == ()
        assert r.cigar == CIGAR_ID

    def test_other_mismatch_in_the_window_is_left_as_mapped(self) -> None:
        # U16 reads A instead of C: neither editing nor conversion
        read = _LEFT + "GTTTTATG" + _RIGHT
        r = _repair(CIGAR_ID, read, 1, REF_ID, SITES_ID)
        assert r.windows == ()

    def test_listed_variant_must_match_base_change(self) -> None:
        # position 15 listed as C>T; a C>G there is not an editing event
        read = _LEFT + "GTTTGCTG" + _RIGHT
        r = _repair(CIGAR_ID, read, 1, REF_ID, SITES_ID)
        assert r.windows == ()

    def test_different_lengths_are_not_a_pair(self) -> None:
        # 1 inserted, 2 deleted: a real length change, not a shifted stretch
        read = READ_ID[:-1]
        r = _repair("14M1I2M2D28M", read, 1, REF_ID, SITES_ID)
        assert r.windows == ()
        assert r.cigar == "14M1I2M2D28M"

    def test_two_insertions_are_not_a_pair(self) -> None:
        read = READ_ID[:20] + "A" + READ_ID[20:]
        r = _repair("14M1I5M1I26M", read, 1, REF_ID, SITES_ID)
        assert r.windows == ()

    def test_distance_limit(self) -> None:
        # 5 aligned bases lie between the deletion and the insertion
        assert _repair(CIGAR_DI, READ_DI, 1, REF_DI, SITES_DI, max_distance=4).windows == ()
        assert len(_repair(CIGAR_DI, READ_DI, 1, REF_DI, SITES_DI, max_distance=5).windows) == 1

    def test_intron_between_the_indels_is_not_a_pair(self) -> None:
        r = _repair("14M1I1M3N1M1D29M", READ_ID, 1, REF_ID + "ACG", SITES_ID)
        assert r.windows == ()

    def test_clips_and_other_operations_are_kept(self) -> None:
        # 3 clipped bases in front, an intron and a right clip behind
        read = "GGG" + READ_ID + "AAAAA"
        ref = REF_ID[:29] + "TTTTTTTTTT" + REF_ID[29:]
        r = _repair("3S14M1I2M1D12M10N16M5S", read, 1, ref, SITES_ID)
        assert r.cigar == "3S29M10N16M5S"
        assert r.aln_start == 1
        assert _variants(read, r, ref) == "15CT;16TC;17CT;"

    def test_lower_case_read(self) -> None:
        r = _repair(CIGAR_ID, READ_ID.lower(), 1, REF_ID, SITES_ID)
        assert r.cigar == "46M"

    def test_second_candidate_pair_after_a_refused_one(self) -> None:
        # a real 1-nt deletion (position 5) in front of the cluster: the pair
        # (deletion 5, insertion) is refused, the pair (insertion, deletion 17)
        # is repaired
        read = READ_ID[:4] + READ_ID[5:]
        r = _repair("4M1D9M1I2M1D29M", read, 1, REF_ID, SITES_ID)
        assert r.cigar == "4M1D41M"
        assert [(w.ref_start, w.ref_end) for w in r.windows] == [(15, 17)]

    def test_two_clusters_in_one_read(self) -> None:
        ref = REF_ID + "GTTTCTCG" + "ACCA"
        read = READ_ID + "GTTTTCTG" + "ACCA"
        sites = SITES_ID | {"51CT", "53CT"}
        r = _repair("14M1I2M1D29M4M1I2M1D5M", read, 1, ref, sites)
        assert r.cigar == "58M"
        assert [(w.ref_start, w.ref_end) for w in r.windows] == [(15, 17), (51, 53)]
        assert _variants(read, r, ref) == "15CT;16TC;17CT;51CT;52TC;53CT;"

    def test_only_the_explained_cluster_is_repaired(self) -> None:
        ref = REF_ID + "GTTTCTCG" + "ACCA"
        read = READ_ID + "GTTTTCTG" + "ACCA"
        r = _repair("14M1I2M1D29M4M1I2M1D5M", read, 1, ref, SITES_ID)
        assert r.cigar == "50M1I2M1D5M"
        assert [(w.ref_start, w.ref_end) for w in r.windows] == [(15, 17)]


class TestNothingToDo:
    @pytest.mark.parametrize("cigar", ["46M", "40M6S", "3S43M", "20M10N26M"])
    def test_no_indel(self, cigar: str) -> None:
        r = _repair(cigar, READ_ID, 1, REF_ID + "N" * 10, SITES_ID)
        assert r == IndelRepair(cigar=cigar, aln_start=1, windows=())

    def test_single_deletion_far_from_the_start(self) -> None:
        read = REF_ID[:20] + REF_ID[21:]
        r = _repair("20M1D25M", read, 1, REF_ID, SITES_ID)
        assert r == IndelRepair(cigar="20M1D25M", aln_start=1, windows=())

    def test_empty_cigar(self) -> None:
        r = _repair("", "", 1, REF_ID, SITES_ID)
        assert r.cigar == ""


# ---------------------------------------------------------------------------
# Read-start form
# ---------------------------------------------------------------------------


class TestReadStart:
    def test_mapped_alignments_hide_the_edit(self) -> None:
        for read, cigar, pos in (
            (READ_START_D, CIGAR_START_D, POS_START_D),
            (READ_START_I, CIGAR_START_I, POS_START_I),
        ):
            assert call_variants(read, cigar, REF_START, pos, "CT", "TC").variants_str == ""

    def test_deletion_after_the_start(self) -> None:
        r = _repair(CIGAR_START_D, READ_START_D, POS_START_D, REF_START, SITES_START)
        assert r.cigar == "31M"
        assert r.aln_start == 5
        w = r.windows[0]
        assert (w.ref_start, w.ref_end, w.kind) == (5, 12, "start")
        assert w.mismatches == ("7TC", "12CT")
        assert _variants(READ_START_D, r, REF_START) == "7TC;12CT;"

    def test_insertion_after_the_start(self) -> None:
        r = _repair(CIGAR_START_I, READ_START_I, POS_START_I, REF_START, SITES_START)
        assert r.cigar == "31M"
        assert r.aln_start == 5
        assert r.windows[0].mismatches == ("11TC", "12CT")
        assert _variants(READ_START_I, r, REF_START) == "11TC;12CT;"

    def test_reference_end_is_not_moved(self) -> None:
        """Both forms keep the last aligned reference base (the 3' end)."""
        for read, cigar, pos in (
            (READ_START_D, CIGAR_START_D, POS_START_D),
            (READ_START_I, CIGAR_START_I, POS_START_I),
        ):
            r = _repair(cigar, read, pos, REF_START, SITES_START)
            assert r.aln_start - 1 + 31 == len(REF_START)

    def test_homopolymer_deletion_is_left_as_mapped(self) -> None:
        """AC + 7 T + G: an edited molecule that lost one T (frequent)."""
        read = "ACTTTTTTT" + _START_TAIL
        r = _repair("7M1D23M", read, 5, REF_START, SITES_START)
        assert r == IndelRepair(cigar="7M1D23M", aln_start=5, windows=())

    def test_clipped_bases_that_do_not_fit_stay_clipped(self) -> None:
        read = "GG" + READ_START_D[2:]
        r = _repair(CIGAR_START_D, read, POS_START_D, REF_START, SITES_START)
        assert r.cigar == "2S29M"
        assert r.aln_start == 7
        assert (r.windows[0].ref_start, r.windows[0].ref_end) == (7, 12)
        assert _variants(read, r, REF_START) == "7TC;12CT;"

    def test_no_clip(self) -> None:
        read = READ_START_D[2:]
        r = _repair("6M1D23M", read, POS_START_D, REF_START, SITES_START)
        assert r.cigar == "29M"
        assert r.aln_start == 7

    def test_window_limit(self) -> None:
        kwargs = dict(cigar=CIGAR_START_D, read=READ_START_D, pos=POS_START_D)
        # the deletion lies 6 reference bases after the alignment start
        assert _repair(**kwargs, ref=REF_START, sites=SITES_START, start_window=5).windows == ()
        assert _repair(**kwargs, ref=REF_START, sites=SITES_START, start_window=6).windows != ()

    def test_mismatch_limit(self) -> None:
        r = _repair(
            CIGAR_START_D, READ_START_D, POS_START_D, REF_START, SITES_START,
            start_max_mismatches=1,
        )
        assert r.windows == ()

    def test_shift_beyond_the_reference_start_is_refused(self) -> None:
        # insertion form at reference position 1: nothing to shift onto
        ref = REF_START[7:]
        r = _repair("5M1I23M", READ_START_I[2:], 1, ref, frozenset({"5CT"}))
        assert r.windows == ()

    def test_start_form_and_pair_in_one_read(self) -> None:
        ref = REF_START + "GTTTCTCG" + "ACCA"
        read = READ_START_D + "GTTTTCTG" + "ACCA"
        sites = SITES_START | {"40CT", "42CT"}
        r = _repair("2S6M1D23M4M1I2M1D5M", read, POS_START_D, ref, sites)
        assert r.cigar == "43M"
        assert r.aln_start == 5
        assert [w.kind for w in r.windows] == ["start", "pair"]
        assert _variants(read, r, ref) == "7TC;12CT;40CT;41TC;42CT;"


# ---------------------------------------------------------------------------
# Step 09, per read
# ---------------------------------------------------------------------------


def _tags(result_tags: list[tuple[str, object, str]]) -> dict[str, object]:
    return {name: value for name, value, _ in result_tags}


class TestComputeCorrection:
    def _run(
        self, repair: bool, cigar: str = CIGAR_ID, read: str = READ_ID
    ) -> CorrectionResult:
        return compute_correction(
            cigar_str=cigar,
            query_seq=read,
            aln_start=1,
            ref_seq=REF_ID,
            known_variants=SITES_ID,
            pattern="CT",
            count_pattern="TC",
            introns=[],
            repair_indels=repair,
        )

    def test_off_is_the_default_and_keeps_the_alignment(self) -> None:
        default = compute_correction(
            cigar_str=CIGAR_ID, query_seq=READ_ID, aln_start=1, ref_seq=REF_ID,
            known_variants=SITES_ID, pattern="CT", count_pattern="TC", introns=[],
        )
        off = self._run(False)
        assert default == off
        assert off.new_cigar == CIGAR_ID
        assert off.indel_windows == ()
        tags = _tags(off.tags)
        assert (tags["EC"], tags["SC"], tags["VR"]) == (0, 0, "")

    def test_on_counts_edits_and_conversion(self) -> None:
        on = self._run(True)
        assert on.kind == ReadKind.CORRECTED
        assert on.new_cigar == "46M"
        assert on.new_aln_start == 1
        tags = _tags(on.tags)
        assert (tags["EC"], tags["SC"], tags["NC"]) == (2, 1, 0)
        assert tags["VR"] == "15CT;16TC;17CT;"

    def test_three_prime_end_and_length_do_not_change(self) -> None:
        on, off = _tags(self._run(True).tags), _tags(self._run(False).tags)
        for tag in ("3E", "RC", "RS", "DS", "mL", "TL"):
            assert on[tag] == off[tag]

    def test_with_right_clip(self) -> None:
        """The 3' clip walk runs on the repaired alignment."""
        # last 6 reference bases of the read replaced by a tail
        read = READ_ID[:40] + "AAAAAA"
        on = self._run(True, cigar="14M1I2M1D23M6S", read=read)
        off = self._run(False, cigar="14M1I2M1D23M6S", read=read)
        t_on, t_off = _tags(on.tags), _tags(off.tags)
        assert t_on["3E"] == t_off["3E"]
        assert t_on["RC"] == t_off["RC"]
        assert t_on["VR"] == "15CT;16TC;17CT;"
        assert "I" not in on.new_cigar and "D" not in on.new_cigar

    def test_start_form_moves_the_alignment_start(self) -> None:
        on = compute_correction(
            cigar_str=CIGAR_START_D, query_seq=READ_START_D, aln_start=POS_START_D,
            ref_seq=REF_START, known_variants=SITES_START, pattern="CT",
            count_pattern="TC", introns=[], repair_indels=True,
        )
        off = compute_correction(
            cigar_str=CIGAR_START_D, query_seq=READ_START_D, aln_start=POS_START_D,
            ref_seq=REF_START, known_variants=SITES_START, pattern="CT",
            count_pattern="TC", introns=[],
        )
        assert on.new_aln_start == 5
        assert on.new_cigar == "31M"
        assert _tags(on.tags)["3E"] == _tags(off.tags)["3E"] == len(REF_START)
        assert _tags(on.tags)["VR"] == "7TC;12CT;"

    def test_chimeric_read_is_not_touched(self) -> None:
        r = compute_correction(
            cigar_str=CIGAR_ID, query_seq=READ_ID, aln_start=1, ref_seq=REF_ID,
            known_variants=SITES_ID, pattern="CT", count_pattern="TC", introns=[],
            blast_cdna_hit=True, repair_indels=True,
        )
        assert r.kind == ReadKind.CHIMERIC
        assert r.new_cigar == CIGAR_ID
        assert r.indel_windows == ()


# ---------------------------------------------------------------------------
# Step 09, files
# ---------------------------------------------------------------------------

_SAMPLE = "barcode01_RPI_1"


def _write_inputs(tmp_path: Path) -> tuple[Path, Path, Path]:
    """Reference with two sequences and a SAM with one read of each kind."""
    seqs = {"cluster": REF_ID, "start": REF_START}
    ref = tmp_path / "ref.fa"
    with ref.open("w") as fh:
        for name, seq in seqs.items():
            fh.write(f">{name}\n{seq}\n")
    pysam.faidx(str(ref))
    reads = [
        ("plain", "cluster", 1, "46M", REF_ID),
        ("pair", "cluster", 1, CIGAR_ID, READ_ID),
        ("start_del", "start", POS_START_D, CIGAR_START_D, READ_START_D),
        ("start_ins", "start", POS_START_I, CIGAR_START_I, READ_START_I),
        ("real_del", "start", 5, "7M1D23M", "ACTTTTTTT" + _START_TAIL),
    ]
    sam = tmp_path / "07_map" / "barcode01" / _SAMPLE / f"{_SAMPLE}_mapped_only.sam"
    sam.parent.mkdir(parents=True)
    with sam.open("w") as fh:
        fh.write("@HD\tVN:1.6\tSO:unsorted\n")
        for name, seq in seqs.items():
            fh.write(f"@SQ\tSN:{name}\tLN:{len(seq)}\n")
        for qname, rname, pos, cigar, seq in reads:
            fh.write(f"{qname}\t0\t{rname}\t{pos}\t60\t{cigar}\t*\t0\t0\t{seq}\t*\n")
    return ref, sam, tmp_path / "09_correct" / "barcode01" / _SAMPLE


def _run_sample(ref: Path, sam: Path, out: Path, repair: bool) -> dict[str, pysam.AlignedSegment]:
    tail_correct_sample(
        input_sam_path=sam,
        output_dir=out,
        ref_seqs=_load_reference(ref),
        known_variants=frozenset(f"cluster\t{s}" for s in SITES_ID)
        | frozenset(f"start\t{s}" for s in SITES_START),
        pattern="CT",
        count_pattern="TC",
        clip_thresh=50,
        chrm_db=None,
        cdna_db=None,
        introns=[],
        repair_indels=repair,
    )
    with pysam.AlignmentFile(str(out / f"{_SAMPLE}_corrected.sort.bam")) as bam:
        return {r.query_name: r for r in bam if r.query_name is not None}


class TestFiles:
    def test_option_on(self, tmp_path: Path) -> None:
        ref, sam, out = _write_inputs(tmp_path)
        reads = _run_sample(ref, sam, out, repair=True)
        got = {q: (r.reference_start + 1, r.cigarstring, r.get_tag("VR")) for q, r in reads.items()}
        assert got == {
            "plain": (1, "46M", ""),
            "pair": (1, "46M", "15CT;16TC;17CT;"),
            "start_del": (5, "31M", "7TC;12CT;"),
            "start_ins": (5, "31M", "11TC;12CT;"),
            "real_del": (5, "7M1D23M", ""),
        }
        assert reads["pair"].get_tag("EC") == 2
        assert reads["pair"].get_tag("SC") == 1
        table = (out / f"{_SAMPLE}_indel_repair.tsv").read_text().splitlines()
        assert table[0].split("\t") == [
            "read", "pos_mapped", "cigar_mapped", "pos_repaired", "cigar_repaired",
            "windows", "kinds", "mismatches_in_windows",
        ]
        rows = {line.split("\t")[0]: line.split("\t")[1:] for line in table[1:]}
        assert rows == {
            "pair": ["1", CIGAR_ID, "1", "46M", "15-17", "pair", "15CT;16TC;17CT"],
            "start_del": ["6", CIGAR_START_D, "5", "31M", "5-12", "start", "7TC;12CT"],
            "start_ins": ["8", CIGAR_START_I, "5", "31M", "5-12", "start", "11TC;12CT"],
        }

    def test_option_off_changes_nothing_and_writes_no_table(self, tmp_path: Path) -> None:
        ref, sam, out = _write_inputs(tmp_path)
        reads = _run_sample(ref, sam, out, repair=False)
        got = {q: (r.reference_start + 1, r.cigarstring, r.get_tag("VR")) for q, r in reads.items()}
        assert got == {
            "plain": (1, "46M", ""),
            "pair": (1, CIGAR_ID, ""),
            "start_del": (POS_START_D, CIGAR_START_D, ""),
            "start_ins": (POS_START_I, CIGAR_START_I, ""),
            "real_del": (5, "7M1D23M", ""),
        }
        assert not (out / f"{_SAMPLE}_indel_repair.tsv").exists()

    def test_table_of_an_earlier_run_is_removed_when_off(self, tmp_path: Path) -> None:
        ref, sam, out = _write_inputs(tmp_path)
        _run_sample(ref, sam, out, repair=True)
        assert (out / f"{_SAMPLE}_indel_repair.tsv").exists()
        _run_sample(ref, sam, out, repair=False)
        assert not (out / f"{_SAMPLE}_indel_repair.tsv").exists()

    def test_table_is_written_when_no_read_is_repaired(self, tmp_path: Path) -> None:
        ref, sam, out = _write_inputs(tmp_path)
        lines = [
            line for line in sam.read_text().splitlines(keepends=True)
            if line.startswith("@") or line.startswith("plain")
        ]
        sam.write_text("".join(lines))
        _run_sample(ref, sam, out, repair=True)
        assert len((out / f"{_SAMPLE}_indel_repair.tsv").read_text().splitlines()) == 1


# ---------------------------------------------------------------------------
# Editing sites shared by the samples of a run
# ---------------------------------------------------------------------------


class TestSitesOfTheRun:
    def test_sites_listed_by_at_least_half_of_the_samples(self) -> None:
        lists = [
            frozenset({"15CT", "17CT", "99CT"}),
            frozenset({"15CT", "17CT"}),
            frozenset({"15CT"}),
            frozenset({"15CT", "17CT", "400CT"}),
        ]
        # 15: 4 of 4; 17: 3 of 4; 99 and 400: 1 of 4
        assert sites_of_the_run(lists) == frozenset({"15CT", "17CT"})

    def test_exactly_half_counts(self) -> None:
        lists = [frozenset({"15CT", "17CT"}), frozenset({"15CT"})]
        assert sites_of_the_run(lists) == frozenset({"15CT", "17CT"})
        assert sites_of_the_run(lists, min_share=0.6) == frozenset({"15CT"})

    def test_samples_without_a_list_are_not_counted(self) -> None:
        lists = [frozenset({"15CT"}), frozenset({"15CT", "17CT"}), frozenset(), frozenset()]
        assert sites_of_the_run(lists) == frozenset({"15CT", "17CT"})

    def test_one_sample_shares_nothing(self) -> None:
        assert sites_of_the_run([frozenset({"15CT", "17CT"})]) == frozenset()
        assert sites_of_the_run([]) == frozenset()


def _write_run(tmp_path: Path, lists: dict[str, list[str]]) -> tuple[Path, Path, Path]:
    """Run folder with one read (the cluster molecule) per sample and the
    given step-08 site list per sample."""
    ref = tmp_path / "ref.fa"
    ref.write_text(f">cluster\n{REF_ID}\n")
    pysam.faidx(str(ref))
    for sample, sites in lists.items():
        sam = tmp_path / "07_map" / "barcode01" / sample / f"{sample}_mapped_only.sam"
        sam.parent.mkdir(parents=True)
        sam.write_text(
            "@HD\tVN:1.6\tSO:unsorted\n"
            f"@SQ\tSN:cluster\tLN:{len(REF_ID)}\n"
            f"pair\t0\tcluster\t1\t60\t{CIGAR_ID}\t*\t0\t0\t{READ_ID}\t*\n"
        )
        var = tmp_path / "08_variants" / "barcode01" / sample / "observed_variants.txt"
        var.parent.mkdir(parents=True)
        var.write_text("".join(f"{s}\n" for s in sites))
    return ref, tmp_path / "07_map", tmp_path / "08_variants"


def _cigars(tmp_path: Path) -> dict[str, str | None]:
    out = {}
    for d in sorted((tmp_path / "09_correct" / "barcode01").iterdir()):
        with pysam.AlignmentFile(str(d / f"{d.name}_corrected.sort.bam")) as bam:
            out[d.name] = next(iter(bam)).cigarstring
    return out


class TestRunSiteList:
    LISTS = {
        "barcode01_RPI_1": ["15CT", "17CT"],
        "barcode01_RPI_2": ["15CT", "17CT", "30CT"],
        "barcode01_RPI_3": ["15CT"],  # small sample: site 17 not called
    }

    def _run(self, tmp_path: Path, repair: bool, lists: dict[str, list[str]]) -> None:
        ref, map_dir, var_dir = _write_run(tmp_path, lists)
        tail_correct_directory(
            input_dir=map_dir, output_dir=tmp_path, ref_file=ref, var_file=None,
            pattern="CT", count_pattern="TC", clip_thresh=50, chrm_db=None, cdna_db=None,
            variants_dir=var_dir, introns_spec="", repair_indels=repair,
        )

    def test_small_sample_is_repaired_with_the_sites_of_the_run(self, tmp_path: Path) -> None:
        self._run(tmp_path, True, self.LISTS)
        assert _cigars(tmp_path) == dict.fromkeys(self.LISTS, "46M")
        shared = (tmp_path / "09_correct" / "indel_repair_run_sites.txt").read_text()
        assert shared == "15CT\n17CT\n"  # 30CT: one sample of three

    def test_site_of_one_sample_only_does_not_spread(self, tmp_path: Path) -> None:
        lists = {
            "barcode01_RPI_1": ["15CT", "17CT"],
            "barcode01_RPI_2": ["15CT"],
            "barcode01_RPI_3": ["15CT"],
        }
        self._run(tmp_path, True, lists)
        assert _cigars(tmp_path) == {
            "barcode01_RPI_1": "46M",
            "barcode01_RPI_2": CIGAR_ID,
            "barcode01_RPI_3": CIGAR_ID,
        }

    def test_the_site_file_of_a_linked_copy_stays(self, tmp_path: Path) -> None:
        """A copy made with ``cp -al`` shares its files with the first run."""
        self._run(tmp_path, True, self.LISTS)
        site_file = tmp_path / "09_correct" / "indel_repair_run_sites.txt"
        first = tmp_path / "first_run.txt"
        first.hardlink_to(site_file)
        first.write_text("changed\n")
        shutil.rmtree(tmp_path / "07_map")
        shutil.rmtree(tmp_path / "08_variants")
        self._run(tmp_path, True, self.LISTS)  # the result is not intact: it is made again
        assert site_file.read_text() == "15CT\n17CT\n"
        assert first.read_text() == "changed\n"

    def test_off_writes_no_site_file_and_removes_an_old_one(self, tmp_path: Path) -> None:
        self._run(tmp_path, True, self.LISTS)
        site_file = tmp_path / "09_correct" / "indel_repair_run_sites.txt"
        assert site_file.exists()
        tail_correct_directory(
            input_dir=tmp_path / "07_map", output_dir=tmp_path, ref_file=tmp_path / "ref.fa",
            var_file=None, pattern="CT", count_pattern="TC", clip_thresh=50, chrm_db=None,
            cdna_db=None, variants_dir=tmp_path / "08_variants", introns_spec="",
        )
        assert not site_file.exists()
        assert _cigars(tmp_path) == dict.fromkeys(self.LISTS, CIGAR_ID)
