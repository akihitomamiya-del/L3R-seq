"""Copy and carry-over marks for UMI bins (``L3Rseq flag-bins``).

``TestCopies`` / ``TestCarryover`` test the rules on hand-made bins;
``TestRunFolder`` runs the step on a small run folder written to disk.
``TestTypicalReads`` / ``TestLowReads`` / ``TestLowReadsRunFolder`` do the
same for the optional third mark (``--low-reads``).
"""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import pytest

from l3rseq.bin_flags import (
    Bin,
    carryover_check,
    find_carryover,
    find_copies,
    find_low_reads,
    find_umi_pairs,
    indel_signature,
    library_check,
    typical_reads,
)
from l3rseq.flag_bins import FlagBinsError, flag_run, main, parse_sam, parse_umi_fasta

pytestmark = pytest.mark.usefixtures("no_records")

REF = "gene"
MATURE = 700  # the common 3' end


def _bin(
    sample: str,
    number: int,
    reads: int,
    *,
    end3: int = MATURE,
    variants: str = "",
    umi: str = "",
    tail: int = 0,
    barcode: str = "barcode01",
) -> Bin:
    return Bin(
        barcode=barcode,
        sample=sample,
        read=f"umi{number}bins;ubs={reads}",
        reads=reads,
        umi=umi,
        ref=REF,
        end3=end3,
        tail=tail,
        signature=(REF, end3, tail, variants, ()),
    )


def _common(sample: str, n: int, start: int = 1000) -> list[Bin]:
    """``n`` ordinary molecules: mature end, no mismatch, 5 reads each."""
    return [_bin(sample, start + i, 5) for i in range(n)]


def _marked(flags: list) -> set[tuple[str, str]]:
    return {(f.bin.sample, f.bin.read) for f in flags}


# ---------------------------------------------------------------------------
# indel signature
# ---------------------------------------------------------------------------


class TestIndelSignature:
    def test_positions_are_on_the_reference(self) -> None:
        assert indel_signature("3S10M2I5M1D20M4S", 100) == ((110, "I", 2), (115, "D", 1))

    def test_intron_is_not_listed_but_moves_positions(self) -> None:
        assert indel_signature("10M50N10M1D5M", 1) == ((71, "D", 1),)

    def test_no_indel(self) -> None:
        assert indel_signature("700M30S", 49) == ()


# ---------------------------------------------------------------------------
# copies
# ---------------------------------------------------------------------------


class TestCopies:
    def _samples(
        self, extra_s1: list[Bin], extra_s2: list[Bin] | None = None
    ) -> dict[str, list[Bin]]:
        return {
            "s1": _common("s1", 600) + extra_s1,
            "s2": _common("s2", 600) + (extra_s2 or []),
            "s3": _common("s3", 600),
        }

    def test_heavily_read_molecule_and_its_copies(self) -> None:
        family = [
            _bin("s1", 1, 300, end3=1100, variants="55TC;"),
            _bin("s1", 2, 4, end3=1100, variants="55TC;"),
            _bin("s1", 3, 2, end3=1100, variants="55TC;"),
        ]
        flags, not_tested = find_copies(self._samples(family))
        assert not_tested == {}
        assert _marked(flags) == {("s1", "umi2bins;ubs=4"), ("s1", "umi3bins;ubs=2")}
        assert {f.parent.read for f in flags} == {"umi1bins;ubs=300"}
        assert all(f.kind == "copy" and f.expected == 0 for f in flags)

    def test_common_molecules_are_never_marked(self) -> None:
        """600 identical mature molecules per sample: not copies."""
        samples = self._samples([_bin("s1", 1, 300)])  # one of them with 300 reads
        flags, _ = find_copies(samples)
        assert flags == []

    def test_content_seen_in_other_samples_is_not_private(self) -> None:
        pair = [_bin("s1", 1, 300, end3=900), _bin("s1", 2, 2, end3=900)]
        # the same 3' end in 40 molecules of sample 2: 40 * 602 / 1240 expected
        elsewhere = [_bin("s2", 10 + i, 5, end3=900) for i in range(40)]
        flags, _ = find_copies(self._samples(pair, elsewhere))
        assert flags == []

    def test_expected_number_is_reported_and_limits_the_mark(self) -> None:
        pair = [_bin("s1", 1, 300, end3=900), _bin("s1", 2, 2, end3=900)]
        elsewhere = [_bin("s2", 10, 5, end3=900)]  # seen once elsewhere
        samples = self._samples(pair, elsewhere)
        expected = 1 * 602 / 1201
        flags, _ = find_copies(samples, max_expected=0.6)
        assert len(flags) == 1
        assert flags[0].expected == pytest.approx(expected)
        assert find_copies(samples, max_expected=0.5)[0] == []

    def test_difference_in_any_part_of_the_content_separates(self) -> None:
        parent = _bin("s1", 1, 300, end3=1100, variants="55TC;")
        others = [
            _bin("s1", 2, 2, end3=1101, variants="55TC;"),  # other 3' end
            _bin("s1", 3, 2, end3=1100, variants="55TC;60CT;"),  # one more mismatch
            _bin("s1", 4, 2, end3=1100, variants="55TC;", tail=3),  # tail
        ]
        flags, _ = find_copies(self._samples([parent, *others]))
        assert flags == []

    def test_group_of_similar_bins_is_not_a_family(self) -> None:
        """Content common in one sample only (other genotype): many bins of
        similar size. Rare elsewhere, but no bin holds nearly all the reads."""
        special = [_bin("s1", i, 4 + i % 5, end3=820, variants="300GA;") for i in range(1, 80)]
        flags, _ = find_copies(self._samples(special))
        assert flags == []

    def test_read_share_condition(self) -> None:
        def run(parent: int, copies: list[int]) -> int:
            fam = [_bin("s1", 1, parent, end3=1100)] + [
                _bin("s1", 2 + i, n, end3=1100) for i, n in enumerate(copies)
            ]
            return len(find_copies(self._samples(fam))[0])

        assert run(6, [2]) == 1  # 6 >= 3 x 2
        assert run(5, [2]) == 0
        assert run(30, [4, 3, 2]) == 3  # 30 >= 3 x 9
        assert run(26, [4, 3, 2]) == 0
        assert run(4, [4]) == 0

    def test_read_ratio_parameter(self) -> None:
        fam = [_bin("s1", 1, 5, end3=1100), _bin("s1", 2, 2, end3=1100)]
        assert find_copies(self._samples(fam))[0] == []
        assert len(find_copies(self._samples(fam), read_ratio=2)[0]) == 1

    def test_only_sample_of_a_barcode_is_not_tested(self) -> None:
        fam = [_bin("s1", 1, 300, end3=1100), _bin("s1", 2, 2, end3=1100)]
        flags, not_tested = find_copies({"s1": _common("s1", 2000) + fam})
        assert flags == []
        assert not_tested == {"s1": "only sample of its barcode"}

    def test_small_pool_is_not_tested(self) -> None:
        fam = [_bin("s1", 1, 300, end3=1100), _bin("s1", 2, 2, end3=1100)]
        samples = {"s1": _common("s1", 600) + fam, "s2": _common("s2", 100)}
        flags, not_tested = find_copies(samples)
        assert flags == []
        assert "100 bins" in not_tested["s1"]
        assert "602 bins (needed: 1000)" in not_tested["s2"]
        # with a lower limit the small sample is tested; the larger one is
        # still refused: fewer bins elsewhere than in the sample itself
        relaxed = find_copies(samples, min_pool_bins=50)[1]
        assert set(relaxed) == {"s1"}
        assert "needed: 602" in relaxed["s1"]

    def test_equal_reads_parent_is_chosen_by_name(self) -> None:
        fam = [
            _bin("s1", 7, 300, end3=1100),
            _bin("s1", 3, 300, end3=1100),
        ]
        # two bins of 300 reads: neither holds nearly all reads
        assert find_copies(self._samples(fam))[0] == []
        fam.append(_bin("s1", 9, 2, end3=1100))
        flags = find_copies(self._samples(fam), read_ratio=0.9)[0]
        assert flags[0].parent.read == "umi3bins;ubs=300"


# ---------------------------------------------------------------------------
# carry-over
# ---------------------------------------------------------------------------

UMI_A = "ACGTACGTACGTACG"
UMI_B = "TTGCATTGCATTGCA"
UMI_C = "GGATCCGGATCCGGA"


def _umi(i: int) -> str:
    """A different 15-nt UMI for every ``i`` (base-4 digits as letters)."""
    letters = ""
    for _ in range(15):
        letters = "ACGT"[i % 4] + letters
        i //= 4
    return letters


class TestCarryover:
    def test_same_umi_many_more_reads_same_end(self) -> None:
        donor = _bin("s1", 1, 400, end3=1100, umi=UMI_A)
        leaked = _bin("s2", 5, 3, end3=1101, umi=UMI_A)
        pairs = find_umi_pairs([donor, leaked])
        flags = find_carryover(pairs)
        assert _marked(flags) == {("s2", "umi5bins;ubs=3")}
        assert flags[0].parent == donor
        assert flags[0].kind == "carryover"

    def test_other_end_is_a_chance_collision(self) -> None:
        donor = _bin("s1", 1, 400, end3=1100, umi=UMI_A)
        other = _bin("s2", 5, 3, end3=1104, umi=UMI_A)
        assert find_carryover(find_umi_pairs([donor, other])) == []
        assert len(find_carryover(find_umi_pairs([donor, other], end_tolerance=4))) == 1

    def test_other_reference_is_a_chance_collision(self) -> None:
        donor = _bin("s1", 1, 400, end3=1100, umi=UMI_A)
        other = replace(_bin("s2", 5, 3, end3=1100, umi=UMI_A), ref="gene2")
        assert find_carryover(find_umi_pairs([donor, other])) == []

    def test_similar_size_is_not_marked(self) -> None:
        a = _bin("s1", 1, 8, end3=1100, umi=UMI_A)
        b = _bin("s2", 5, 3, end3=1100, umi=UMI_A)
        assert find_carryover(find_umi_pairs([a, b])) == []
        assert _marked(find_carryover(find_umi_pairs([a, b]), read_ratio=2)) == {
            ("s2", "umi5bins;ubs=3")
        }

    def test_exactly_three_times_is_marked(self) -> None:
        a = _bin("s1", 1, 9, end3=1100, umi=UMI_A)
        b = _bin("s2", 5, 3, end3=1100, umi=UMI_A)
        assert len(find_carryover(find_umi_pairs([a, b]))) == 1

    def test_same_sample_is_not_a_partner(self) -> None:
        a = _bin("s1", 1, 400, end3=1100, umi=UMI_A)
        b = _bin("s1", 5, 3, end3=1100, umi=UMI_A)
        assert find_umi_pairs([a, b]) == []

    def test_other_barcode_of_the_run_is_a_partner(self) -> None:
        donor = _bin("s1", 1, 400, end3=1100, umi=UMI_A, barcode="barcode01")
        leaked = _bin("s1", 5, 3, end3=1100, umi=UMI_A, barcode="barcode02")
        flags = find_carryover(find_umi_pairs([donor, leaked]))
        assert [(f.bin.barcode, f.parent.barcode) for f in flags] == [("barcode02", "barcode01")]

    def test_largest_partner_is_used(self) -> None:
        leaked = _bin("s3", 5, 3, end3=1100, umi=UMI_A)
        small = _bin("s1", 1, 4, end3=1100, umi=UMI_A)
        big = _bin("s2", 2, 400, end3=1100, umi=UMI_A)
        pairs = {p.bin.read: p.partner.read for p in find_umi_pairs([leaked, small, big])}
        assert pairs["umi5bins;ubs=3"] == "umi2bins;ubs=400"
        assert pairs["umi1bins;ubs=4"] == "umi2bins;ubs=400"
        assert pairs["umi2bins;ubs=400"] == "umi1bins;ubs=4"

    def test_bins_without_umi_are_left_out(self) -> None:
        a = _bin("s1", 1, 400, end3=1100, umi="")
        b = _bin("s2", 5, 3, end3=1100, umi="")
        assert find_umi_pairs([a, b]) == []

    def test_result_does_not_depend_on_input_order(self) -> None:
        bins = [
            _bin("s1", 1, 400, end3=1100, umi=UMI_A),
            _bin("s2", 5, 3, end3=1100, umi=UMI_A),
            _bin("s3", 6, 400, end3=1100, umi=UMI_A),
            _bin("s1", 2, 50, end3=900, umi=UMI_B),
            _bin("s3", 7, 2, end3=900, umi=UMI_B),
        ]
        forward = [(f.bin.read, f.parent.sample) for f in find_carryover(find_umi_pairs(bins))]
        backward = [
            (f.bin.read, f.parent.sample) for f in find_carryover(find_umi_pairs(bins[::-1]))
        ]
        assert forward == backward

    def test_check_table(self) -> None:
        bins = []
        # 20 bins leaked from heavily read molecules with 20 different ends
        for i in range(20):
            bins.append(_bin("s1", i, 300, end3=1000 + 10 * i, umi=_umi(i)))
            bins.append(_bin("s2", 100 + i, 2, end3=1000 + 10 * i, umi=_umi(i)))
        pairs = find_umi_pairs(bins)
        rows = {r[1]: r for r in carryover_check(pairs)}
        big = rows["partner 10 times or more"]
        assert (big[2], big[3]) == (20, 20)
        assert big[4] == pytest.approx(0.0)  # no other partner has the same end
        small = rows["partner below 1/3"]
        assert (small[2], small[3]) == (20, 20)
        assert rows["partner 1/3 to 3 times"][2] == 0

    def test_check_table_shuffled_agreement_for_a_common_end(self) -> None:
        """All pairs at the mature end: agreement is no evidence."""
        bins = []
        for i in range(10):
            bins.append(_bin("s1", i, 300, umi=_umi(i)))
            bins.append(_bin("s2", 100 + i, 2, umi=_umi(i)))
        rows = {r[1]: r for r in carryover_check(find_umi_pairs(bins))}
        big = rows["partner 10 times or more"]
        assert big[2] == big[3] == 10
        assert big[4] == pytest.approx(10.0)


# ---------------------------------------------------------------------------
# files
# ---------------------------------------------------------------------------


def _sam_line(number: int, reads: int, end3: int, variants: str = "", cigar: str | None = None,
              flag: int = 0, tail: int = 0, seq: str = "ACGT") -> str:
    cigar = cigar or f"{end3 - 48}M"
    return "\t".join(
        (
            f"umi{number}bins;ubs={reads}", str(flag), REF, "49", "60", cigar, "*", "0", "0",
            seq, "*", f"3E:i:{end3}", f"RC:i:{tail}", "RS:Z:", "TL:i:0",
            f"DS:i:{end3 * 10000 + tail}", "EC:i:0", "NC:i:0", f"mL:i:{end3 - 48}",
            f"VR:Z:{variants}",
        )
    )


def _write_sample(
    run: Path, barcode: str, sample: str, lines: list[str], umis: dict[int, str] | None
) -> None:
    d = run / "09_correct" / barcode / sample
    d.mkdir(parents=True)
    (d / f"{sample}_corrected.sam").write_text(
        "@HD\tVN:1.6\n@SQ\tSN:gene\tLN:2000\n" + "\n".join(lines) + "\n"
    )
    if umis is not None:
        u = run / "04_umi" / barcode / sample / "umi_ref"
        u.mkdir(parents=True)
        (u / "umi_ref.fa").write_text(
            "".join(f">umi{n};size=9\n{seq}\n" for n, seq in umis.items())
        )


def _run_folder(tmp_path: Path) -> Path:
    run = tmp_path / "run"
    common = [_sam_line(1000 + i, 5, MATURE) for i in range(600)]
    # sample 1: a molecule with 300 reads, two copies, and the donor of a
    # carry-over into sample 2
    s1 = [
        _sam_line(1, 300, 1100, "55TC;"),
        _sam_line(2, 4, 1100, "55TC;"),
        _sam_line(3, 2, 1100, "55TC;"),
        _sam_line(4, 500, 1300),
        _sam_line(5, 9, 1100, "55TC;", flag=256),  # secondary: not a bin
        _sam_line(6, 2, 1100, "55TC;", cigar="500M1D551M"),  # a deletion: other content
    ]
    s2 = [_sam_line(7, 3, 1301), _sam_line(8, 4, 950)]
    _write_sample(run, "barcode01", "barcode01_RPI_1", common + s1, {4: UMI_A, 1: UMI_B})
    _write_sample(run, "barcode01", "barcode01_RPI_2", common + s2, {7: UMI_A, 8: UMI_C})
    _write_sample(run, "barcode01", "barcode01_RPI_3", common, {})
    return run


def _table(path: Path) -> list[dict[str, str]]:
    lines = path.read_text().splitlines()
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]


class TestParsing:
    def test_umi_fasta(self) -> None:
        text = ">umi1;size=438\nATCTTGCCCGATTAA\n>umi20;size=2\ncaaactacgttaacg\n"
        assert parse_umi_fasta(text.splitlines()) == {
            "umi1": "ATCTTGCCCGATTAA",
            "umi20": "CAAACTACGTTAACG",
        }

    def test_sam(self) -> None:
        lines = [
            "@HD\tVN:1.6",
            _sam_line(1, 300, 1100, "55TC;", cigar="10M1I1041M", tail=4),
            _sam_line(2, 4, 1100, flag=2048),
            "plain_read\t0\tgene\t49\t60\t10M\t*\t0\t0\tACGT\t*\t3E:i:58\tRC:i:0",
        ]
        bins, unnamed = parse_sam(lines, "barcode01", "barcode01_RPI_1", {"umi1": UMI_A})
        assert unnamed == 1
        assert len(bins) == 1
        b = bins[0]
        assert (b.read, b.reads, b.umi, b.end3, b.tail) == ("umi1bins;ubs=300", 300, UMI_A, 1100, 4)
        assert b.signature == ("gene", 1100, 4, "55TC;", ((59, "I", 1),))


class TestRunFolder:
    def test_tables(self, tmp_path: Path) -> None:
        run = _run_folder(tmp_path)
        assert flag_run(input_dir=run, output_dir=run) == (2, 1)
        flags = _table(run / "12_flags" / "bin_flags.tsv")
        got = {(r["sample"], r["read"], r["flag"]): r for r in flags}
        assert set(got) == {
            ("barcode01_RPI_1", "umi2bins;ubs=4", "copy"),
            ("barcode01_RPI_1", "umi3bins;ubs=2", "copy"),
            ("barcode01_RPI_2", "umi7bins;ubs=3", "carryover"),
        }
        copy = got[("barcode01_RPI_1", "umi2bins;ubs=4", "copy")]
        assert (copy["parent_read"], copy["parent_reads"], copy["expected_by_chance"]) == (
            "umi1bins;ubs=300", "300", "0",
        )
        carry = got[("barcode01_RPI_2", "umi7bins;ubs=3", "carryover")]
        assert (carry["parent_sample"], carry["parent_read"]) == (
            "barcode01_RPI_1", "umi4bins;ubs=500",
        )
        assert (carry["end3"], carry["parent_end3"]) == ("1301", "1300")
        assert carry["expected_by_chance"] == ""

        summary = {r["sample"]: r for r in _table(run / "12_flags" / "bin_flags_summary.tsv")}
        s1 = summary["barcode01_RPI_1"]
        assert (s1["bins"], s1["bins_with_umi"]) == ("605", "2")
        assert (s1["copy"], s1["carryover"], s1["bins_marked"]) == ("2", "0", "2")
        assert summary["barcode01_RPI_2"]["carryover"] == "1"
        assert all(r["copy_test"] == "done" for r in summary.values())

        check = {r["read_ratio"]: r for r in _table(run / "12_flags" / "carryover_check.tsv")}
        assert check["partner 10 times or more"]["pairs_same_umi"] == "1"
        assert check["partner 10 times or more"]["same_3end"] == "1"

    def test_other_output_folder_and_inputs_untouched(self, tmp_path: Path) -> None:
        run = _run_folder(tmp_path)
        before = {p: p.read_bytes() for p in run.rglob("*") if p.is_file()}
        out = tmp_path / "elsewhere"
        flag_run(input_dir=run, output_dir=out)
        assert (out / "12_flags" / "bin_flags.tsv").is_file()
        assert not (run / "12_flags").exists()
        assert {p: p.read_bytes() for p in run.rglob("*") if p.is_file()} == before

    def test_missing_umi_files_only_switch_off_carryover(self, tmp_path: Path) -> None:
        run = _run_folder(tmp_path)
        for f in (run / "04_umi").rglob("umi_ref.fa"):
            f.unlink()
        assert flag_run(input_dir=run, output_dir=run) == (2, 0)

    def test_single_sample_is_reported_as_not_tested(self, tmp_path: Path) -> None:
        run = tmp_path / "run"
        _write_sample(
            run, "barcode01", "barcode01_RPI_1",
            [_sam_line(1, 300, 1100), _sam_line(2, 2, 1100)], {},
        )
        assert flag_run(input_dir=run, output_dir=run) == (0, 0)
        summary = _table(run / "12_flags" / "bin_flags_summary.tsv")
        assert summary[0]["copy_test"] == "not possible: only sample of its barcode"

    def test_no_step_09_output_is_an_error(self, tmp_path: Path) -> None:
        with pytest.raises(FlagBinsError, match="run step 09 first"):
            flag_run(input_dir=tmp_path, output_dir=tmp_path)
        (tmp_path / "09_correct").mkdir()
        with pytest.raises(FlagBinsError, match="no <sample>_corrected.sam"):
            flag_run(input_dir=tmp_path, output_dir=tmp_path)

    def test_command_line(self, tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
        run = _run_folder(tmp_path)
        assert main(["--input", str(run), "--copy-read-ratio", "1000"]) == 0
        flags = _table(run / "12_flags" / "bin_flags.tsv")
        assert {r["flag"] for r in flags} == {"carryover"}
        assert main(["--input", str(tmp_path / "nothing")]) == 1
        assert "run step 09 first" in capsys.readouterr().err


# ---------------------------------------------------------------------------
# library check
# ---------------------------------------------------------------------------


class TestLibraryCheck:
    def _bins(self) -> list[Bin]:
        bins = [_bin("s1", i, 4) for i in range(10)]  # mature end, 4 reads each
        bins += [_bin("s2", 20 + i, 6, end3=MATURE - 1) for i in range(5)]
        bins += [_bin("s1", 40, 300, end3=MATURE + 150), _bin("s1", 41, 2, end3=MATURE + 150)]
        bins += [_bin("s1", 50, 100, end3=MATURE + 100)]
        bins += [_bin("s1", 60, 8, end3=MATURE - 100)]
        return bins

    def test_rows(self) -> None:
        rows = {r.end_class: r for r in library_check(self._bins())}
        assert list(rows) == ["all", "-199 to -100", "-99 to +0", "+1 to +100", "+101 to +200"]
        total = 10 * 4 + 5 * 6 + 302 + 100 + 8
        everything = rows["all"]
        assert (everything.barcode, everything.ref, everything.most_common_end3) == (
            "barcode01", REF, MATURE,
        )
        assert (everything.bins, everything.reads, everything.heavy_bins) == (19, total, 2)
        assert everything.median_reads_per_bin == 4
        assert everything.share_of_reads == 1
        assert everything.share_of_reads_in_heavy_bins == pytest.approx(400 / total)
        mature = rows["-99 to +0"]
        assert (mature.bins, mature.reads, mature.median_reads_per_bin) == (15, 70, 4)
        assert mature.heavy_bins == 0
        # a 3' end exactly 100 nt downstream belongs to the first class
        assert (rows["+1 to +100"].bins, rows["+1 to +100"].heavy_bins) == (1, 1)
        long = rows["+101 to +200"]
        assert (long.bins, long.reads, long.median_reads_per_bin) == (2, 302, 151)
        assert long.share_of_reads_in_heavy_bins == pytest.approx(300 / 302)
        assert long.share_of_reads == pytest.approx(302 / total)
        assert rows["-199 to -100"].bins == 1

    def test_one_block_per_barcode(self) -> None:
        bins = self._bins() + [_bin("s9", 1, 3, end3=500, barcode="barcode02")]
        rows = library_check(bins)
        assert [r.barcode for r in rows if r.end_class == "all"] == ["barcode01", "barcode02"]
        other = [r for r in rows if r.barcode == "barcode02"]
        assert [(r.end_class, r.most_common_end3, r.bins) for r in other] == [
            ("all", 500, 1), ("-99 to +0", 500, 1),
        ]

    def test_limits_are_parameters(self) -> None:
        table = library_check(self._bins(), heavy_reads=6, class_width=1000)
        rows = {r.end_class: r for r in table}
        assert list(rows) == ["all", "-999 to +0", "+1 to +1000"]
        assert rows["all"].heavy_bins == 8

    def test_no_bins(self) -> None:
        assert library_check([]) == []


def test_cut_umi_file_gives_a_warning(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    run = _run_folder(tmp_path)
    fasta = sorted((run / "04_umi").rglob("umi_ref.fa"))[0]
    fasta.write_text("".join(fasta.read_text().splitlines(keepends=True)[:2]))
    with caplog.at_level("WARNING"):
        flag_run(input_dir=run, output_dir=run)
    assert f"{fasta} has no UMI for 604 of the 605 bins" in caplog.text


def test_library_table_is_written(tmp_path: Path) -> None:
    run = _run_folder(tmp_path)
    flag_run(input_dir=run, output_dir=run)
    table = _table(run / "12_flags" / "library_check.tsv")
    everything = table[0]
    assert (everything["end3_from_most_common"], everything["most_common_end3"]) == ("all", "700")
    # 3 x 600 ordinary bins + 5 of sample 1 (the secondary record is no bin) + 2 of sample 2
    assert everything["bins"] == "1807"
    assert everything["bins_100_reads_or_more"] == "2"
    assert {r["end3_from_most_common"] for r in table} >= {"-99 to +0", "+301 to +400"}


# ---------------------------------------------------------------------------
# low reads (the optional third mark)
# ---------------------------------------------------------------------------


class TestTypicalReads:
    def test_a_length_that_many_bins_share_uses_its_own_bins(self) -> None:
        bins = [(500, 40)] * 100 + [(900, 400)] * 100
        assert typical_reads(bins) == {500: 40.0, 900: 400.0}

    def test_many_bins_with_few_reads_do_not_lower_it(self) -> None:
        # 10 molecules with 1,000 reads and 300 bins of 3 reads: the small
        # bins are 30 times as many but hold 8% of the reads
        bins = [(500, 1000)] * 10 + [(500, 3)] * 300
        assert typical_reads(bins) == {500: 1000.0}

    def test_one_bin_with_very_many_reads_does_not_raise_it(self) -> None:
        bins = [(500, 100)] * 80 + [(500, 8000)]
        assert typical_reads(bins) == {500: 100.0}

    def test_it_is_the_median_of_the_bins_not_far_below_the_molecules(self) -> None:
        # the median of all 70 bins is 80; the level of the molecules is 80
        # (up to 80 reads the bins hold 2,450 of 5,450 reads), and without
        # the ten bins of 5 reads (fewer than 80 / 8) the median is 90
        bins = [(500, 80)] * 30 + [(500, 100)] * 30 + [(500, 5)] * 10
        assert typical_reads(bins) == {500: 90.0}

    def test_two_kinds_of_bins_do_not_meet_in_the_middle(self) -> None:
        # 40 bins of 400 reads and 40 of 30 reads: the typical number is that
        # of the bins that hold the reads (until v1.2.10 it was 215, the
        # median of all 80 bins, and no bin was marked)
        bins = [(500, 400)] * 40 + [(500, 30)] * 40
        assert typical_reads(bins) == {500: 400.0}
        # within 8-fold of the level a bin counts as a molecule
        bins = [(500, 400)] * 40 + [(500, 60)] * 40
        assert typical_reads(bins) == {500: 230.0}

    def test_copies_a_base_shorter_than_their_molecules_are_judged_by_them(self) -> None:
        # 70 bins of 3 reads at 1,288 bases; the four molecules are one and
        # two bases longer (the consensus of a bin with thousands of reads
        # can differ by a base from that of its copies)
        bins = [(1288, 3)] * 70 + [(1289, 5000)] * 2 + [(1290, 6000)] * 2
        assert typical_reads(bins) == {1288: 5500.0, 1289: 5500.0, 1290: 5500.0}
        # the neighbourhood of v1.2.10: 61 bins or more of one length were
        # compared with themselves
        assert typical_reads(bins, span=0)[1288] == 3.0

    def test_one_bin_more_or_fewer_at_a_length_changes_nothing(self) -> None:
        # found in a real run: 59 bins of one length were all marked, in a
        # run with two bins more at that length none of them was
        molecules = [(1287, 5800), (1289, 3300), (1289, 6000)]
        for n in (59, 60, 61, 62, 200):
            assert typical_reads([(1288, 4)] * n + molecules)[1288] == 5800.0
        old = [typical_reads([(1288, 4)] * n + molecules, span=0)[1288] for n in (60, 61)]
        assert old == [5800.0, 4.0]

    def test_a_bin_that_moves_by_a_base_leaves_the_other_marks(self) -> None:
        def marked(pairs: list[tuple[int, int]], **options: int) -> list[bool]:
            typical = typical_reads(pairs, **options)
            return [reads * 8 < typical[length] for length, reads in pairs]

        # molecules of 300 to 418 reads over 60 bases, three per length, each
        # with two small bins a base below; 61 small bins lie a base above
        # the longest molecules
        bins: list[tuple[int, int]] = []
        for i in range(60):
            bins += [(700 + i, 300 + 2 * i)] * 3 + [(699 + i, 2 + i % 5)] * 2
        bins += [(760, 3)] * 61
        before = marked(bins)
        assert sum(before) == 2 * 60 + 61
        for i, (length, reads) in enumerate(bins):
            for step in (-1, 1):
                moved = [*bins[:i], (length + step, reads), *bins[i + 1 :]]
                after = marked(moved)
                assert after[:i] + after[i + 1 :] == before[:i] + before[i + 1 :]
        # with the neighbourhood of v1.2.10 the 61 bins were compared with
        # themselves and not marked; when one of them moved, the other 60 were
        assert marked(bins, span=0)[-61:] == [False] * 61
        assert marked([*bins[:-1], (761, 3)], span=0)[-61:-1] == [True] * 60

    def test_span(self) -> None:
        bins = [(500, 50)] * 70 + [(504, 500)] * 70
        # 4 bases apart: one neighbourhood with the span of 25 bases, two
        # with a span of 3
        assert typical_reads(bins) == {500: 500.0, 504: 500.0}
        assert typical_reads(bins, span=3) == {500: 50.0, 504: 500.0}

    def test_order_of_the_bins_does_not_matter(self) -> None:
        bins = (
            [(500, 300 - i) for i in range(200)]
            + [(500, 2)] * 150
            + [(650 + i % 7, 20 + i) for i in range(90)]
        )
        expected = typical_reads(bins)
        assert typical_reads(bins[::-1]) == expected
        assert typical_reads(sorted(bins, key=lambda b: (b[1], -b[0]))) == expected

    def test_a_rare_length_takes_the_nearest_bins_same_distance_together(self) -> None:
        # 700 is 190 from 510 and 200 from both 500 and 900: after 510 the
        # window is too small, so 500 and 900 come in together
        bins = [(500, 50)] * 70 + [(510, 60)] * 3 + [(700, 100)] * 2 + [(900, 400)] * 70
        typical = typical_reads(bins)
        assert typical[500] == 50.0
        assert typical[900] == 400.0
        assert typical[510] == 50.0  # its own 3 bins and the 70 at 500
        assert typical[700] == 60.0  # median of all 145 bins

    def test_window_size(self) -> None:
        bins = [(500, 50)] * 10 + [(600, 500)] * 10
        assert typical_reads(bins, window=10) == {500: 50.0, 600: 500.0}
        # with a window of 20 both lengths are taken together: the level is
        # 500 (the bins of 500 reads hold ten elevenths of the reads) and the
        # bins of 50 reads are more than 8-fold below it
        assert typical_reads(bins, window=20) == {500: 500.0, 600: 500.0}
        # 5-fold below it they count: the median of the 20 bins
        bins = [(500, 100)] * 10 + [(600, 500)] * 10
        assert typical_reads(bins, window=20) == {500: 300.0, 600: 300.0}


def _sized(sample: str, number: int, reads: int, length: int, *, ref: str = REF) -> Bin:
    return Bin(
        barcode="barcode01",
        sample=sample,
        read=f"umi{number}bins;ubs={reads}",
        reads=reads,
        umi="",
        ref=ref,
        end3=MATURE,
        tail=0,
        signature=(ref, MATURE, 0, "", ()),
        length=length,
    )


class TestLowReads:
    def test_fewer_than_an_eighth_is_marked(self) -> None:
        bins = [_sized("s1", i, 80, 600) for i in range(100)]
        bins += [_sized("s1", 200, 9, 600), _sized("s1", 201, 10, 600), _sized("s1", 202, 2, 600)]
        result = find_low_reads(bins)
        assert [(m.bin.read, m.typical) for m in result.marks] == [
            ("umi200bins;ubs=9", 80.0),
            ("umi202bins;ubs=2", 80.0),
        ]
        assert result.not_tested == {}
        assert result.typical == {("barcode01", "s1", REF): {600: 80.0}}

    def test_thinly_read_library_gets_no_mark(self) -> None:
        # typical 13 reads: 13 / 8 is below 2, the fewest reads a bin has
        bins = [_sized("s1", i, 13, 600) for i in range(300)]
        bins += [_sized("s1", 1000 + i, 2, 600) for i in range(40)]
        assert find_low_reads(bins).marks == []

    def test_the_typical_number_follows_the_length(self) -> None:
        bins = [_sized("s1", i, 10, 300) for i in range(80)]
        bins += [_sized("s1", 100 + i, 400, 900) for i in range(80)]
        bins += [_sized("s1", 300, 5, 300), _sized("s1", 301, 20, 900)]
        marked = {m.bin.read for m in find_low_reads(bins).marks}
        # 5 reads are usual for a short molecule here; 20 are far too few for a long one
        assert marked == {"umi301bins;ubs=20"}

    def test_samples_and_references_are_judged_apart(self) -> None:
        deep = [_sized("deep", i, 400, 600) for i in range(70)] + [_sized("deep", 99, 20, 600)]
        thin = [_sized("thin", i, 30, 600) for i in range(70)] + [_sized("thin", 99, 20, 600)]
        other = [_sized("deep", 500 + i, 30, 600, ref="other") for i in range(70)]
        other.append(_sized("deep", 599, 20, 600, ref="other"))
        result = find_low_reads(deep + thin + other)
        assert [(m.bin.sample, m.bin.ref, m.bin.read) for m in result.marks] == [
            ("deep", REF, "umi99bins;ubs=20")
        ]

    def test_sample_with_few_bins_is_not_tested(self) -> None:
        bins = [_sized("s1", i, 400, 600) for i in range(59)] + [_sized("s1", 99, 2, 600)]
        result = find_low_reads(bins)
        assert result.marks == []
        assert result.not_tested == {("barcode01", "s1", REF): "60 bins (needed: 61)"}
        assert len(find_low_reads(bins, window=60).marks) == 1

    def test_bins_without_a_length_are_left_out(self) -> None:
        bins = [_sized("s1", i, 80, 600) for i in range(100)]
        bins.append(_sized("s1", 200, 2, 0))
        assert find_low_reads(bins).marks == []

    def test_other_ratio(self) -> None:
        bins = [_sized("s1", i, 80, 600) for i in range(100)]
        bins += [_sized("s1", 200, 15, 600), _sized("s1", 201, 25, 600)]
        assert len(find_low_reads(bins).marks) == 0  # 15 * 8 = 120 >= 80
        assert [m.bin.reads for m in find_low_reads(bins, ratio=4).marks] == [15]

    def test_ratio_and_window_must_make_sense(self) -> None:
        bins = [(500, 40)] * 100
        for ratio in (1.0, 0.5, float("nan"), float("inf")):
            with pytest.raises(ValueError, match="ratio"):
                typical_reads(bins, ratio=ratio)
        with pytest.raises(ValueError, match="window"):
            typical_reads(bins, window=0)
        with pytest.raises(ValueError, match="span"):
            typical_reads(bins, span=-1)


def _low_reads_folder(tmp_path: Path) -> Path:
    """The run folder of ``_run_folder`` with sequence lengths.

    600 common molecules of 652 bases with 40 reads each per sample; sample 1
    also has the molecule with 300 reads and its two copies (1,052 bases), a
    molecule with 500 reads (1,252 bases) and a bin of 3 reads of the common
    length. A sample of another barcode has 60 bins: too few for the test.
    """
    run = tmp_path / "run"
    common = [_sam_line(1000 + i, 40, MATURE, seq="A" * 652) for i in range(600)]
    long_ = "A" * 1052
    s1 = [
        _sam_line(1, 300, 1100, "55TC;", seq=long_),
        _sam_line(2, 4, 1100, "55TC;", seq=long_),
        _sam_line(3, 2, 1100, "55TC;", seq=long_),
        _sam_line(4, 500, 1300, seq="A" * 1252),
        _sam_line(9, 3, MATURE, "60TC;", seq="A" * 652),
    ]
    s2 = [_sam_line(7, 3, 1301, seq="A" * 1253), _sam_line(8, 4, 950, seq="*")]
    _write_sample(run, "barcode01", "barcode01_RPI_1", common + s1, {4: UMI_A, 1: UMI_B})
    _write_sample(run, "barcode01", "barcode01_RPI_2", common + s2, {7: UMI_A, 8: UMI_C})
    _write_sample(run, "barcode01", "barcode01_RPI_3", common, {})
    _write_sample(run, "barcode02", "barcode02_RPI_1", common[:60], {})
    return run


class TestLowReadsRunFolder:
    def test_length_is_read_from_the_sequence(self) -> None:
        lines = [_sam_line(1, 300, 1100, seq="A" * 1052), _sam_line(2, 4, 1100, seq="*")]
        bins, _ = parse_sam(lines, "barcode01", "barcode01_RPI_1", {})
        assert [b.length for b in bins] == [1052, 0]

    def test_without_the_option_the_tables_are_as_before(self, tmp_path: Path) -> None:
        run = _low_reads_folder(tmp_path)
        assert flag_run(input_dir=run, output_dir=run) == (2, 1)
        flags = (run / "12_flags" / "bin_flags.tsv").read_text().splitlines()
        assert flags[0].split("\t")[-1] == "expected_by_chance"
        assert len(flags) == 4
        summary = (run / "12_flags" / "bin_flags_summary.tsv").read_text().splitlines()
        assert summary[0].split("\t")[-1] == "copy_test"

    def test_tables_with_the_option(self, tmp_path: Path) -> None:
        run = _low_reads_folder(tmp_path)
        plain = tmp_path / "plain"
        flag_run(input_dir=run, output_dir=plain)
        assert flag_run(input_dir=run, output_dir=run, low_reads=True) == (2, 1)
        flags = _table(run / "12_flags" / "bin_flags.tsv")
        got = {(r["sample"], r["read"], r["flag"]): r for r in flags}
        # the bin of 3 reads among molecules of 40 reads; the two copies and
        # the carried-over bin are also far below the molecules of their
        # length (nearest in length: 300 and 500 reads, then the 600 of 40)
        assert set(got) == {
            ("barcode01_RPI_1", "umi2bins;ubs=4", "copy"),
            ("barcode01_RPI_1", "umi2bins;ubs=4", "low_reads"),
            ("barcode01_RPI_1", "umi3bins;ubs=2", "copy"),
            ("barcode01_RPI_1", "umi3bins;ubs=2", "low_reads"),
            ("barcode01_RPI_1", "umi9bins;ubs=3", "low_reads"),
            ("barcode01_RPI_2", "umi7bins;ubs=3", "carryover"),
            ("barcode01_RPI_2", "umi7bins;ubs=3", "low_reads"),
        }
        low = got[("barcode01_RPI_1", "umi9bins;ubs=3", "low_reads")]
        assert low["typical_reads"] == "40"
        assert (low["parent_sample"], low["parent_read"], low["expected_by_chance"]) == ("", "", "")
        assert (low["reads"], low["reference"], low["end3"]) == ("3", REF, str(MATURE))
        # the rows of the two other marks are the rows written without the
        # option, with the typical number of their bin behind them
        old_rows = (plain / "12_flags" / "bin_flags.tsv").read_text().splitlines()[1:]
        new_rows = (run / "12_flags" / "bin_flags.tsv").read_text().splitlines()[1:]
        kept = [r.rsplit("\t", 1)[0] for r in new_rows if "\tlow_reads\t" not in r]
        assert kept == old_rows
        assert got[("barcode01_RPI_1", "umi2bins;ubs=4", "copy")]["typical_reads"] == "40"

        summary = {r["sample"]: r for r in _table(run / "12_flags" / "bin_flags_summary.tsv")}
        s1 = summary["barcode01_RPI_1"]
        # the columns that were there before the option keep their values:
        # bins_marked counts the bins with a copy or carry-over mark
        old_summary = _table(plain / "12_flags" / "bin_flags_summary.tsv")
        for old in old_summary:
            new = summary[old["sample"]]
            assert {k: new[k] for k in old} == old
        assert (s1["copy"], s1["carryover"], s1["bins_marked"]) == ("2", "0", "2")
        assert (s1["low_reads"], s1["low_reads_also_copy_or_carryover"]) == ("3", "2")
        assert s1["bins_with_any_mark"] == "3"
        assert (s1["typical_reads_most_common_length"], s1["low_reads_test"]) == ("40", "done")
        s2 = summary["barcode01_RPI_2"]
        assert (s2["low_reads"], s2["low_reads_also_copy_or_carryover"]) == ("1", "1")
        assert (s2["bins_marked"], s2["bins_with_any_mark"]) == ("1", "1")
        s3 = summary["barcode02_RPI_1"]
        assert (s3["low_reads"], s3["typical_reads_most_common_length"]) == ("0", "")
        assert s3["low_reads_test"] == "not possible: 60 bins (needed: 61)"
        # the two other tables do not change
        for name in ("carryover_check.tsv", "library_check.tsv"):
            with_option = (run / "12_flags" / name).read_bytes()
            assert with_option == (plain / "12_flags" / name).read_bytes()

    def test_sample_without_sequences_is_not_tested(self, tmp_path: Path) -> None:
        run = tmp_path / "run"
        lines = [_sam_line(i, 40, MATURE, seq="*") for i in range(1, 81)]
        _write_sample(run, "barcode01", "barcode01_RPI_1", lines, {})
        flag_run(input_dir=run, output_dir=run, low_reads=True)
        summary = _table(run / "12_flags" / "bin_flags_summary.tsv")
        assert summary[0]["low_reads"] == "0"
        assert summary[0]["typical_reads_most_common_length"] == ""
        assert summary[0]["low_reads_test"] == "not possible: no bin with a known length"

    def test_sample_with_a_second_small_reference(self, tmp_path: Path) -> None:
        # 80 bins on the gene, 5 on another reference: the gene is tested,
        # and the status says that one of the two references was not
        run = tmp_path / "run"
        lines = [_sam_line(i, 40, MATURE, seq="A" * 652) for i in range(1, 81)]
        lines.append(_sam_line(100, 3, MATURE, seq="A" * 652))
        lines += [
            _sam_line(200 + i, 40, MATURE, seq="A" * 300).replace(f"\t{REF}\t", "\tother\t")
            for i in range(5)
        ]
        _write_sample(run, "barcode01", "barcode01_RPI_1", lines, {})
        flag_run(input_dir=run, output_dir=run, low_reads=True)
        summary = _table(run / "12_flags" / "bin_flags_summary.tsv")[0]
        assert (summary["low_reads"], summary["typical_reads_most_common_length"]) == ("1", "40")
        assert summary["low_reads_test"] == (
            "done for 1 of 2 references (too few bins for the others)"
        )

    def test_command_line(self, tmp_path: Path) -> None:
        run = _low_reads_folder(tmp_path)
        assert main(["--input", str(run), "--low-reads", "--low-reads-ratio", "20"]) == 0
        flags = _table(run / "12_flags" / "bin_flags.tsv")
        # 40 / 20 = 2: the bin of 3 reads is no longer below it
        assert ("barcode01_RPI_1", "umi9bins;ubs=3") not in {
            (r["sample"], r["read"]) for r in flags if r["flag"] == "low_reads"
        }
        for bad in ("1", "0.5", "nan", "inf"):
            with pytest.raises(SystemExit):
                main(["--input", str(run), "--low-reads", "--low-reads-ratio", bad])
        with pytest.raises(SystemExit):
            main(["--input", str(run), "--low-reads", "--low-reads-window", "1"])
        with pytest.raises(SystemExit):
            main(["--input", str(run), "--low-reads", "--low-reads-span", "-1"])

    def test_small_bins_a_base_shorter_than_their_molecules(self, tmp_path: Path) -> None:
        # 61 bins of 3 reads, one base shorter than the two molecules of 400
        # reads: marked; compared with themselves, and not marked, when the
        # bins of the same length come first (--low-reads-span 0)
        run = tmp_path / "run"
        lines = [_sam_line(1000 + i, 40, MATURE, seq="A" * 652) for i in range(600)]
        lines += [_sam_line(1 + i, 400, 1100, seq="A" * 1052) for i in range(2)]
        lines += [_sam_line(100 + i, 3, 1100, seq="A" * 1051) for i in range(61)]
        _write_sample(run, "barcode01", "barcode01_RPI_1", lines, {})
        flag_run(input_dir=run, output_dir=run, low_reads=True)
        summary = _table(run / "12_flags" / "bin_flags_summary.tsv")[0]
        assert (summary["low_reads"], summary["typical_reads_most_common_length"]) == ("61", "40")
        flags = _table(run / "12_flags" / "bin_flags.tsv")
        assert {r["typical_reads"] for r in flags if r["flag"] == "low_reads"} == {"400"}
        assert main(["--input", str(run), "--low-reads", "--low-reads-span", "0"]) == 0
        assert _table(run / "12_flags" / "bin_flags_summary.tsv")[0]["low_reads"] == "0"
