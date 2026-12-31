"""Step 09 on real SAM files (pysam I/O layer of ``tail_correct``).

``test_tail_correct.py`` covers the per-read logic without files. These tests
write a small reference and SAM, run :func:`tail_correct_sample`, and read
the tags back, so they also cover which reference sequence a read is
compared with.
"""

from __future__ import annotations

import random
from pathlib import Path

import pysam
import pytest

from l3rseq.tail_correct import _load_reference, tail_correct_sample

#: One SAM record: (QNAME, reference name, 1-based POS, CIGAR, SEQ).
Read = tuple[str, str, int, str, str]


def _random_seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _write_reference(path: Path, seqs: dict[str, str]) -> None:
    with path.open("w") as fh:
        for name, seq in seqs.items():
            fh.write(f">{name}\n{seq}\n")
    pysam.faidx(str(path))


def _write_sam(path: Path, seqs: dict[str, str], reads: list[Read]) -> None:
    """Write a SAM with one @SQ line per sequence and the given reads."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as fh:
        fh.write("@HD\tVN:1.6\tSO:unsorted\n")
        for name, seq in seqs.items():
            fh.write(f"@SQ\tSN:{name}\tLN:{len(seq)}\n")
        for qname, rname, pos, cigar, seq in reads:
            fh.write(f"{qname}\t0\t{rname}\t{pos}\t60\t{cigar}\t*\t0\t0\t{seq}\t{'I' * len(seq)}\n")


def _run(
    tmp_path: Path, seqs: dict[str, str], reads: list[Read]
) -> dict[str, dict[str, object]]:
    """Run step 09 on the reads; return ``{QNAME: {tag: value}}``."""
    ref = tmp_path / "ref.fa"
    _write_reference(ref, seqs)
    sam = tmp_path / "07_map" / "barcode01" / "barcode01_RPI_1" / "barcode01_RPI_1_mapped_only.sam"
    _write_sam(sam, seqs, reads)
    out = tmp_path / "09_correct" / "barcode01" / "barcode01_RPI_1"
    tail_correct_sample(
        input_sam_path=sam,
        output_dir=out,
        ref_seqs=_load_reference(ref),
        known_variants=frozenset(),
        pattern="CT",
        count_pattern="",
        clip_thresh=50,
        chrm_db=None,
        cdna_db=None,
        introns=[],
    )
    with pysam.AlignmentFile(str(out / "barcode01_RPI_1_corrected.sam"), "r") as fh:
        return {read.query_name: dict(read.get_tags()) for read in fh if read.query_name}


class TestReferenceWithSeveralSequences:
    """Reads on the second sequence must be compared with the second sequence."""

    def test_load_reference_keeps_sequences_apart(self, tmp_path: Path) -> None:
        seqs = {"geneA": _random_seq(300, 1), "geneB": _random_seq(300, 2)}
        ref = tmp_path / "ref.fa"
        _write_reference(ref, seqs)
        assert _load_reference(ref) == seqs

    def test_perfect_reads_on_both_sequences_have_no_mismatch(self, tmp_path: Path) -> None:
        seqs = {"geneA": _random_seq(300, 1), "geneB": _random_seq(300, 2)}
        tags = _run(
            tmp_path,
            seqs,
            [
                ("onA", "geneA", 1, "100M", seqs["geneA"][0:100]),
                ("onB", "geneB", 51, "100M", seqs["geneB"][50:150]),
            ],
        )
        for name in ("onA", "onB"):
            assert tags[name]["EC"] == 0, name
            assert tags[name]["NC"] == 0, name
            assert tags[name]["VR"] == "", name
        assert tags["onA"]["3E"] == 100
        assert tags["onB"]["3E"] == 150

    def test_edit_on_second_sequence_is_reported_at_its_own_position(self, tmp_path: Path) -> None:
        seqs = {"geneA": _random_seq(300, 1), "geneB": _random_seq(300, 2)}
        b = seqs["geneB"]
        pos0 = b.index("C", 60)  # 0-based position of a C on geneB
        read = b[50:pos0] + "T" + b[pos0 + 1 : 150]
        tags = _run(tmp_path, seqs, [("edited", "geneB", 51, "100M", read)])
        assert tags["edited"]["EC"] == 1
        assert tags["edited"]["NC"] == 0
        assert tags["edited"]["VR"] == f"{pos0 + 1}CT;"

    def test_right_clip_is_walked_along_the_reads_own_sequence(self, tmp_path: Path) -> None:
        seqs = {"geneA": _random_seq(300, 1), "geneB": _random_seq(300, 2)}
        b = seqs["geneB"]
        # 80 aligned bases, then 20 soft-clipped bases that continue geneB.
        tags = _run(tmp_path, seqs, [("clipped", "geneB", 1, "80M20S", b[0:100])])
        assert tags["clipped"]["3E"] == 100
        assert tags["clipped"]["RC"] == 0

    def test_read_on_a_sequence_missing_from_the_reference_is_an_error(
        self, tmp_path: Path
    ) -> None:
        seqs = {"geneA": _random_seq(300, 1), "geneB": _random_seq(300, 2)}
        ref = tmp_path / "only_a.fa"
        _write_reference(ref, {"geneA": seqs["geneA"]})
        sam = tmp_path / "s" / "barcode01_RPI_1" / "barcode01_RPI_1_mapped_only.sam"
        _write_sam(sam, seqs, [("onB", "geneB", 1, "50M", seqs["geneB"][0:50])])
        with pytest.raises(ValueError, match="not a sequence of the reference"):
            tail_correct_sample(
                input_sam_path=sam,
                output_dir=tmp_path / "out",
                ref_seqs=_load_reference(ref),
                known_variants=frozenset(),
                pattern="CT",
                count_pattern="",
                clip_thresh=50,
                chrm_db=None,
                cdna_db=None,
                introns=[],
            )


class TestLongReference:
    def test_read_ending_beyond_214748_keeps_its_other_tags(self, tmp_path: Path) -> None:
        """DS (3' end x 10000 + tail) cannot be a SAM integer there and is left
        out; step 10 restores it in the CSV (tests/test_shell_functions.sh)."""
        seqs = {"long": _random_seq(250_400, 3)}
        s = seqs["long"]
        tags = _run(tmp_path, seqs, [("far", "long", 250_001, "300M", s[250_000:250_300])])
        assert tags["far"]["3E"] == 250_300
        assert tags["far"]["EC"] == 0
        assert tags["far"]["NC"] == 0
        assert "DS" not in tags["far"]


class TestBlastFailureStopsStep09:
    def test_main_returns_1_and_names_the_failure(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture
    ) -> None:
        from l3rseq import tail_correct
        from l3rseq.blast import BlastError

        def boom(**kwargs: object) -> None:
            raise BlastError("blastn failed (exit status 2) on database /x/db: no such database")

        monkeypatch.setattr(tail_correct, "tail_correct_directory", boom)
        with caplog.at_level("ERROR"):
            args = ["--input", str(tmp_path), "--outdir", str(tmp_path)]
            status = tail_correct.main([*args, "--ref", str(tmp_path / "r.fa")])
        assert status == 1
        assert "blastn failed (exit status 2)" in caplog.text
