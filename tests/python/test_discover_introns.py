"""Tests for l3rseq.discover_introns (`L3Rseq discover-introns`).

The expected files under tests/data/discover_introns/expected_v1.2.3/ were
written by v1.2.3 (Python text inside scripts/discover_introns.sh); the module
has to reproduce them byte for byte. tests/benchmarks/diff_discover_introns.sh
makes the same comparison on whole run folders.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from l3rseq.discover_introns import (
    Candidate,
    DiscoverError,
    Discovery,
    assess,
    bed_text,
    cluster_deletions,
    discover,
    discover_sample,
    main,
    report_text,
    scan_sam,
)

DATA = Path(__file__).resolve().parents[1] / "data" / "discover_introns"
EXPECTED = DATA / "expected_v1.2.3"

SQ = "@SQ\tSN:chrT\tLN:2000\n"


def read(pos: int, cigar: str, name: str = "r") -> str:
    return f"{name}\t0\tchrT\t{pos}\t60\t{cigar}\t*\t0\t0\t*\t*\n"


# --------------------------------------------------------------------------
# Same bytes as v1.2.3
# --------------------------------------------------------------------------


class TestSameAsV123:
    @pytest.mark.parametrize("sample", ["mixed", "no_clusters", "no_reads"])
    @pytest.mark.parametrize("setting", [(50, 5.0, 10), (30, 1.0, 5), (100, 20.0, 2)])
    def test_bed_and_report(
        self,
        sample: str,
        setting: tuple[int, float, int],
        tmp_path: Path,
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        min_del, min_pct, tolerance = setting
        expected_dir = EXPECTED / f"{min_del}_{min_pct:.0f}_{tolerance}"
        sam_path = DATA / "07_map" / "bcD" / sample / f"{sample}_mapped_only.sam"
        # The report prints the BED path as given: the expected files were
        # written to the relative folder "out".
        monkeypatch.chdir(tmp_path)
        Path("out").mkdir()
        bed = Path("out") / f"bcD_{sample}_candidate_introns.bed"
        report = Path("out") / f"bcD_{sample}_intron_discovery_report.txt"

        discover_sample(sam_path, bed, report, f"bcD / {sample}", min_del, min_pct, tolerance)

        assert bed.read_bytes() == (expected_dir / bed.name).read_bytes()
        assert report.read_bytes() == (expected_dir / report.name).read_bytes()

    def test_fixture_gives_each_kind_of_result(self) -> None:
        """Guards the fixture: candidates of both kinds, and the two empty cases."""
        default = EXPECTED / "50_5_10"
        mixed = (default / "bcD_mixed_intron_discovery_report.txt").read_text()
        assert "HIGH CONFIDENCE" in mixed and "LOW (below 5% threshold)" in mixed
        bed = (default / "bcD_mixed_candidate_introns.bed").read_text()
        assert bed.startswith("chrT\t300\t500\tintron1\t50\n")
        no_clusters = (default / "bcD_no_clusters_intron_discovery_report.txt").read_text()
        assert no_clusters.endswith("No large deletion clusters found.\n")
        assert (default / "bcD_no_reads_intron_discovery_report.txt").read_text() == (
            "No mapped reads found.\n"
        )
        assert (default / "bcD_no_reads_candidate_introns.bed").read_bytes() == b""


# --------------------------------------------------------------------------
# Reading the SAM
# --------------------------------------------------------------------------


class TestScanSam:
    def test_positions_are_0_based_end_excluded(self) -> None:
        # POS 201 (1-based) + 100M -> deletion starts at 0-based 300
        ref, total, deletions = scan_sam([SQ, read(201, "100M200N150M")], 50)
        assert (ref, total, deletions) == ("chrT", 1, [(300, 500)])

    def test_d_and_n_are_both_deletions(self) -> None:
        _, _, deletions = scan_sam([read(1, "10M60D10M70N10M")], 50)
        assert deletions == [(10, 70), (80, 150)]

    def test_short_deletions_move_the_position_but_are_not_kept(self) -> None:
        _, _, deletions = scan_sam([read(1, "10M20D10M60D5M")], 50)
        assert deletions == [(40, 100)]

    def test_min_length_is_inclusive(self) -> None:
        assert scan_sam([read(1, "10M50D5M")], 50)[2] == [(10, 60)]
        assert scan_sam([read(1, "10M49D5M")], 50)[2] == []

    def test_only_reference_consuming_operations_move(self) -> None:
        # S, I, H and P do not move; =, X and M do
        _, _, deletions = scan_sam([read(1, "5S10M3I10=5X2P100D10M4H")], 50)
        assert deletions == [(25, 125)]

    def test_reference_name_is_the_last_sq_line(self) -> None:
        lines = ["@HD\tVN:1.6\n", "@SQ\tSN:first\tLN:5\n", "@SQ\tSN:last\tLN:9\n", read(1, "5M")]
        assert scan_sam(lines, 50)[0] == "last"

    def test_no_sq_line(self) -> None:
        assert scan_sam([read(1, "5M")], 50)[0] == ""

    def test_lines_with_fewer_than_six_fields_are_not_reads(self) -> None:
        assert scan_sam(["a\t0\tchrT\t1\t60\n", read(1, "5M"), "\n"], 50)[1] == 1

    def test_position_that_is_not_a_number(self) -> None:
        with pytest.raises(DiscoverError, match=r"^line 2: POS is not an integer: 'x'$"):
            scan_sam([SQ, "r\t0\tchrT\tx\t60\t5M\n"], 50)


# --------------------------------------------------------------------------
# Grouping
# --------------------------------------------------------------------------


class TestClusterDeletions:
    def test_within_tolerance_is_one_group(self) -> None:
        groups = cluster_deletions([(300, 500), (305, 495), (298, 503)], 10)
        assert groups == [([298, 300, 305], [503, 500, 495])]

    def test_both_boundaries_must_be_close(self) -> None:
        groups = cluster_deletions([(300, 500), (300, 520)], 10)
        assert groups == [([300], [500]), ([300], [520])]

    def test_distance_is_measured_from_the_running_mean(self) -> None:
        # sorted: 0, 10, 16. Mean of the first two is 5; 16 is 11 away -> new group
        groups = cluster_deletions([(16, 116), (0, 100), (10, 110)], 10)
        assert groups == [([0, 10], [100, 110]), ([16], [116])]

    def test_tolerance_is_inclusive(self) -> None:
        assert len(cluster_deletions([(0, 100), (10, 110)], 10)) == 1
        assert len(cluster_deletions([(0, 100), (11, 111)], 10)) == 2

    def test_first_matching_group_wins(self) -> None:
        groups = cluster_deletions([(0, 100), (0, 300), (5, 105)], 10)
        assert groups == [([0, 5], [100, 105]), ([0], [300])]

    def test_empty(self) -> None:
        assert cluster_deletions([], 10) == []

    def test_many_identical_deletions(self) -> None:
        """50,000 deletions in one group: seconds with running sums, far
        longer when the group is summed again for every deletion."""
        groups = cluster_deletions([(300, 500)] * 50_000, 10)
        assert len(groups) == 1 and len(groups[0][0]) == 50_000


# --------------------------------------------------------------------------
# Labels
# --------------------------------------------------------------------------


class TestAssess:
    def test_high_confidence(self) -> None:
        (c,) = assess([([300, 300, 302], [500, 500, 500])], 10, 50, 5.0, 10)
        assert (c.start, c.end, c.length, c.count) == (300, 500, 200, 3)
        assert c.pct == 30.0
        assert c.confidence == "HIGH CONFIDENCE" and c.is_high

    def test_median_is_the_upper_middle_value(self) -> None:
        (c,) = assess([([10, 20, 30, 40], [110, 120, 130, 140])], 4, 50, 5.0, 100)
        assert (c.start, c.end) == (30, 130)

    def test_low_support(self) -> None:
        (c,) = assess([([300], [500])], 100, 50, 5.0, 10)
        assert c.confidence == "LOW (below 5% threshold)" and not c.is_high

    def test_support_equal_to_the_threshold_passes(self) -> None:
        (c,) = assess([([300] * 5, [500] * 5)], 100, 50, 5.0, 10)
        assert c.confidence == "HIGH CONFIDENCE"

    def test_fuzzy_boundaries(self) -> None:
        (c,) = assess([([300, 340, 380], [500, 500, 500])], 3, 50, 5.0, 10)
        assert c.confidence == "LOW (fuzzy boundaries)"
        (c,) = assess([([300, 300, 300], [500, 540, 580])], 3, 50, 5.0, 10)
        assert c.confidence == "LOW (fuzzy boundaries)"

    def test_too_short_is_tested_first(self) -> None:
        # medians 100 and 120: 20 bases, under min_del 50; support is also low
        (c,) = assess([([0, 100, 100], [60, 120, 160])], 1000, 50, 5.0, 10)
        assert c.confidence == "REJECTED (too short)"

    def test_single_deletion_has_no_scatter(self) -> None:
        (c,) = assess([([300], [500])], 1, 50, 5.0, 10)
        assert (c.start_std, c.end_std) == (0.0, 0.0)

    def test_sorted_by_start(self) -> None:
        result = assess([([900], [1000]), ([300], [500])], 2, 50, 5.0, 10)
        assert [c.start for c in result] == [300, 900]


# --------------------------------------------------------------------------
# Output text
# --------------------------------------------------------------------------


def _candidate(start: int, end: int, count: int, confidence: str) -> Candidate:
    return Candidate(start, end, end - start, count, 100 * count / 20, 0.0, 1.25, confidence)


class TestOutputText:
    RESULT = Discovery(
        ref_name="chrT",
        total_reads=20,
        n_deletions=1234,
        candidates=[
            _candidate(100, 180, 1, "LOW (below 10% threshold)"),
            _candidate(300, 1500, 12, "HIGH CONFIDENCE"),
            _candidate(1700, 1800, 5, "HIGH CONFIDENCE"),
        ],
    )

    def test_bed_has_only_high_confidence_and_report_numbers(self) -> None:
        assert bed_text(self.RESULT) == (
            "chrT\t300\t1500\tintron2\t12\nchrT\t1700\t1800\tintron3\t5\n"
        )

    def test_report(self) -> None:
        assert report_text(self.RESULT, "bc / s", 50, "out/x.bed") == (
            "L3Rseq Intron Discovery Report: bc / s\n"
            "============================================================\n"
            "Reference: chrT\n"
            "Mapped reads: 20\n"
            "Large deletions found (>=50bp): 1,234\n"
            "Clusters formed: 3\n"
            "\n"
            "Candidate introns:\n"
            "  #1  Position 100-180 (80bp)    1/20 reads (5.0%)  LOW (below 10% threshold)\n"
            "      Start cluster: 100 +/- 0.0bp\n"
            "      End cluster:   180 +/- 1.2bp\n"
            "  #2  Position 300-1500 (1,200bp)    12/20 reads (60.0%)  HIGH CONFIDENCE\n"
            "      Start cluster: 300 +/- 0.0bp\n"
            "      End cluster:   1500 +/- 1.2bp\n"
            "  #3  Position 1700-1800 (100bp)    5/20 reads (25.0%)  HIGH CONFIDENCE\n"
            "      Start cluster: 1700 +/- 0.0bp\n"
            "      End cluster:   1800 +/- 1.2bp\n"
            "\n"
            "High-confidence candidates written to: out/x.bed\n"
            "Review and use with: L3Rseq run --introns out/x.bed\n"
        )

    def test_report_without_high_confidence(self) -> None:
        result = Discovery("", 20, 1, [_candidate(100, 180, 1, "LOW (fuzzy boundaries)")])
        text = report_text(result, "bc / s", 50, "x.bed")
        assert "Reference:" not in text
        assert text.endswith("\nNo high-confidence intron candidates found.\n")
        assert bed_text(result) == ""

    def test_report_without_clusters(self) -> None:
        text = report_text(Discovery("chrT", 7, 0, []), "bc / s", 30, "x.bed")
        assert "Large deletions found (>=30bp): 0\n" in text
        assert text.endswith("Clusters formed: 0\n\nNo large deletion clusters found.\n")

    def test_report_without_reads(self) -> None:
        assert report_text(Discovery("chrT", 0, 0, []), "bc / s", 50, "x.bed") == (
            "No mapped reads found.\n"
        )


class TestDiscover:
    def test_end_to_end(self) -> None:
        lines = [SQ] + [read(201, "100M200N150M")] * 9 + [read(1, "400M")]
        result = discover(lines, 50, 5.0, 10)
        assert result.total_reads == 10 and result.n_deletions == 9
        (c,) = result.candidates
        assert (c.start, c.end, c.count, c.pct, c.is_high) == (300, 500, 9, 90.0, True)

    def test_no_reads(self) -> None:
        assert discover([SQ], 50, 5.0, 10) == Discovery("chrT", 0, 0, [])


# --------------------------------------------------------------------------
# Command line
# --------------------------------------------------------------------------


class TestMain:
    def _argv(self, tmp_path: Path) -> list[str]:
        return [
            "--sam", str(tmp_path / "s_mapped_only.sam"),
            "--bed", str(tmp_path / "s.bed"),
            "--report", str(tmp_path / "s.txt"),
            "--label", "bc / s",
        ]  # fmt: skip

    def test_success_with_defaults(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        (tmp_path / "s_mapped_only.sam").write_text(SQ + read(201, "100M200N150M") * 4)
        assert main(self._argv(tmp_path)) == 0
        captured = capsys.readouterr()
        assert captured.out == "" and captured.err == ""
        assert (tmp_path / "s.bed").read_text() == "chrT\t300\t500\tintron1\t4\n"
        assert "(>=50bp)" in (tmp_path / "s.txt").read_text()

    def test_options_reach_the_analysis(self, tmp_path: Path) -> None:
        (tmp_path / "s_mapped_only.sam").write_text(
            SQ + read(201, "100M40D150M") * 2 + read(1, "400M") * 98
        )
        argv = self._argv(tmp_path)
        assert main(argv) == 0
        assert (tmp_path / "s.bed").read_text() == ""
        assert main(argv + ["--min-del-length", "40", "--min-support-pct", "1.5"]) == 0
        assert (tmp_path / "s.bed").read_text() == "chrT\t300\t340\tintron1\t2\n"
        assert main(argv + ["--min-del-length", "40", "--min-support-pct", "2.5"]) == 0
        assert (tmp_path / "s.bed").read_text() == ""

    def test_bad_line_is_exit_1_with_the_reason(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        (tmp_path / "s_mapped_only.sam").write_text(SQ + "r\t0\tchrT\tPOS\t60\t5M\n")
        assert main(self._argv(tmp_path)) == 1
        err = capsys.readouterr().err
        assert err.startswith("[l3rseq.discover_introns] ERROR: ")
        assert "s_mapped_only.sam: line 2: POS is not an integer: 'POS'" in err

    def test_missing_input_is_exit_1(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert main(self._argv(tmp_path)) == 1
        assert "s_mapped_only.sam" in capsys.readouterr().err
