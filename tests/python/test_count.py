"""Tests for l3rseq.count — gene counting CIGAR overlap + splice extraction.

Mirrors the Phase 1 test style (test_cigar.py): class-per-function, inline
synthetic data, hand-computed expected values for every edge case.
"""

from __future__ import annotations

import os
from pathlib import Path

import pysam
import pytest

from l3rseq.count import (
    CountInputError,
    Region,
    compute_region_overlap,
    count_directory,
    count_gene_reads,
    extract_splice_pattern,
    generate_coverage,
    load_regions,
)
from l3rseq.count import main as count_main

pytestmark = pytest.mark.usefixtures("no_records")

# ---------------------------------------------------------------------------
# TestComputeRegionOverlap
# ---------------------------------------------------------------------------

class TestComputeRegionOverlap:
    """Mirrors the awk CIGAR walk in scripts/11_count.sh:55-71."""

    def test_read_fully_inside_region(self) -> None:
        """100M read at pos 100, region [50, 500] → overlap = 100."""
        ops = [(100, "M")]
        assert compute_region_overlap(ops, 100, 50, 500) == 100

    def test_read_spanning_region_start(self) -> None:
        """100M read at pos 1, region [50, 500] → overlap = 51 (pos 50..100)."""
        ops = [(100, "M")]
        assert compute_region_overlap(ops, 1, 50, 500) == 51

    def test_read_spanning_region_end(self) -> None:
        """100M read at pos 450, region [50, 500] → overlap = 51 (pos 450..500)."""
        ops = [(100, "M")]
        assert compute_region_overlap(ops, 450, 50, 500) == 51

    def test_read_fully_upstream(self) -> None:
        """100M read at pos 1, region [200, 500] → overlap = 0."""
        ops = [(100, "M")]
        assert compute_region_overlap(ops, 1, 200, 500) == 0

    def test_read_fully_downstream(self) -> None:
        """100M read at pos 600, region [50, 500] → overlap = 0."""
        ops = [(100, "M")]
        assert compute_region_overlap(ops, 600, 50, 500) == 0

    def test_n_op_skips_region_interior(self) -> None:
        """50M 200N 50M at pos 100, region [100, 400].

        First 50M covers 100–149: overlap with [100,400] = 50.
        200N covers 150–349: no overlap (intron skip).
        Second 50M covers 350–399: overlap with [100,400] = 50.
        Total overlap = 100.
        """
        ops = [(50, "M"), (200, "N"), (50, "M")]
        assert compute_region_overlap(ops, 100, 100, 400) == 100

    def test_d_op_consumes_ref_and_counts(self) -> None:
        """50M 10D 40M at pos 100, region [100, 250].

        50M: 100–149, overlap = 50.
        10D: 150–159, overlap = 10.
        40M: 160–199, overlap = 40.
        Total = 100.
        """
        ops = [(50, "M"), (10, "D"), (40, "M")]
        assert compute_region_overlap(ops, 100, 100, 250) == 100

    def test_insertion_does_not_move_ref(self) -> None:
        """50M 5I 50M at pos 100, region [100, 250].

        50M: 100–149, overlap = 50.
        5I: no ref movement.
        50M: 150–199, overlap = 50.
        Total = 100.
        """
        ops = [(50, "M"), (5, "I"), (50, "M")]
        assert compute_region_overlap(ops, 100, 100, 250) == 100

    def test_soft_clip_ignored(self) -> None:
        """10S 80M 10S at pos 100, region [100, 250] → overlap = 80.

        S does not move ref; only the 80M counts.
        """
        ops = [(10, "S"), (80, "M"), (10, "S")]
        assert compute_region_overlap(ops, 100, 100, 250) == 80


# ---------------------------------------------------------------------------
# TestExtractSplicePattern
# ---------------------------------------------------------------------------

class TestExtractSplicePattern:
    """Mirrors scripts/11_count.sh:76-82."""

    def test_no_n_ops(self) -> None:
        ops = [(100, "M")]
        assert extract_splice_pattern(ops, 100) == "none"

    def test_one_n_op(self) -> None:
        """50M 200N 50M at pos 100.

        After 50M: rpos = 150. N at rpos 150 with len 200 → "150:200".
        """
        ops = [(50, "M"), (200, "N"), (50, "M")]
        assert extract_splice_pattern(ops, 100) == "150:200"

    def test_two_n_ops(self) -> None:
        """30M 100N 30M 200N 30M at pos 100.

        After 30M: rpos=130. N1 at 130 len 100 → rpos=230.
        After 30M: rpos=260. N2 at 260 len 200 → rpos=460.
        Pattern: "130:100,260:200".
        """
        ops = [(30, "M"), (100, "N"), (30, "M"), (200, "N"), (30, "M")]
        assert extract_splice_pattern(ops, 100) == "130:100,260:200"

    def test_n_position_uses_aln_start(self) -> None:
        """50M 100N 50M at pos 500.

        After 50M: rpos=550. N at 550 len 100.
        """
        ops = [(50, "M"), (100, "N"), (50, "M")]
        assert extract_splice_pattern(ops, 500) == "550:100"


# ---------------------------------------------------------------------------
# TestLoadRegions
# ---------------------------------------------------------------------------

class TestLoadRegions:
    """Mirrors region loading in scripts/11_count.sh:130-145."""

    def test_standard_tsv(self, tmp_path: Path) -> None:
        f = tmp_path / "regions.tsv"
        f.write_text(
            "#gene_name\tchr\tstart\tend\tstrand\tsource\n"
            "geneA\tchr1\t100\t500\t+\tmanual\n"
            "geneB\tchr2\t200\t800\t-\tgff\n"
        )
        regions = load_regions(f)
        assert len(regions) == 2
        assert regions[0] == Region("geneA", "chr1", 100, 500)
        assert regions[1] == Region("geneB", "chr2", 200, 800)

    def test_skips_comments_and_blank_lines(self, tmp_path: Path) -> None:
        f = tmp_path / "regions.tsv"
        f.write_text(
            "# comment line\n"
            "\n"
            "gene\tchr\tstart\tend\n"  # non-# header variant
            "geneA\tchr1\t100\t500\n"
        )
        regions = load_regions(f)
        assert len(regions) == 1
        assert regions[0].name == "geneA"

    def test_empty_file(self, tmp_path: Path) -> None:
        f = tmp_path / "empty.tsv"
        f.write_text("")
        regions = load_regions(f)
        assert regions == []


# ---------------------------------------------------------------------------
# TestRegion
# ---------------------------------------------------------------------------

class TestRegion:
    def test_length(self) -> None:
        r = Region("g", "c", 100, 200)
        assert r.length == 101


# ---------------------------------------------------------------------------
# BAM-backed tests: errors that used to look like "0 reads"
# ---------------------------------------------------------------------------
# Until v1.2.2 a BAM without index, an unreadable BAM and a region on a
# sequence that is not in the BAM all gave a count of 0 (N5 of the
# 2026-11-28 report), and the coverage ignored --min-mapq.

def _write_bam(
    path: Path,
    reads: list[tuple[str, int, str, int]],
    contig: str = "chr1",
    index: bool = True,
) -> Path:
    """Write a sorted BAM with *reads* = (name, 1-based start, CIGAR, MAPQ)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": contig, "LN": 1000}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for name, start, cigar, mapq in sorted(reads, key=lambda r: r[1]):
            seg = pysam.AlignedSegment()
            seg.query_name = name
            seg.reference_id = 0
            seg.reference_start = start - 1
            seg.mapping_quality = mapq
            seg.cigarstring = cigar
            qlen = seg.infer_query_length() or 0
            seg.query_sequence = "A" * qlen
            seg.query_qualities = pysam.qualitystring_to_array("I" * qlen)
            bam.write(seg)
    if index:
        pysam.index(str(path))
    return path


_GENE = Region("geneA", "chr1", 101, 200)
# Two reads over the whole gene (MAPQ 60 and 5) and one over a quarter of it.
_READS = [("hi", 101, "100M", 60), ("lo", 101, "100M", 5), ("part", 176, "100M", 60)]


def _sample_dir(tmp_path: Path, contig: str = "chr1", index: bool = True) -> Path:
    """<tmp>/run/07_map/bc01/bc01_RPI_1/bc01_RPI_1_primary.sort.bam"""
    run = tmp_path / "run"
    _write_bam(run / "07_map" / "bc01" / "bc01_RPI_1" / "bc01_RPI_1_primary.sort.bam",
               _READS, contig=contig, index=index)
    return run


class TestCountGeneReads:
    def test_counts_reads_covering_min_frac(self, tmp_path: Path) -> None:
        bam = _write_bam(tmp_path / "a.bam", _READS)
        assert count_gene_reads(bam, _GENE, 0.95, 0).total == 2
        assert count_gene_reads(bam, _GENE, 0.20, 0).total == 3

    def test_min_mapq(self, tmp_path: Path) -> None:
        bam = _write_bam(tmp_path / "a.bam", _READS)
        assert count_gene_reads(bam, _GENE, 0.95, 20).total == 1

    def test_exactly_the_limits_are_enough(self, tmp_path: Path) -> None:
        bam = _write_bam(tmp_path / "a.bam", [("half", 101, "50M", 20)])
        assert count_gene_reads(bam, _GENE, 0.50, 20).total == 1
        assert count_gene_reads(bam, _GENE, 0.51, 20).total == 0
        assert count_gene_reads(bam, _GENE, 0.50, 21).total == 0

    def test_sequence_not_in_bam_is_flagged_not_an_ordinary_zero(self, tmp_path: Path) -> None:
        bam = _write_bam(tmp_path / "a.bam", _READS)
        result = count_gene_reads(bam, Region("geneA", "Chr1", 101, 200), 0.95, 0)
        assert (result.total, result.chrom_missing) == (0, True)
        assert count_gene_reads(bam, _GENE, 0.95, 0).chrom_missing is False

    def test_bam_without_index_is_an_error(self, tmp_path: Path) -> None:
        bam = _write_bam(tmp_path / "a.bam", _READS, index=False)
        with pytest.raises(CountInputError, match="no index"):
            count_gene_reads(bam, _GENE, 0.95, 0)

    def test_unreadable_bam_is_an_error(self, tmp_path: Path) -> None:
        bam = tmp_path / "a.bam"
        bam.write_text("not a BAM\n")
        with pytest.raises(CountInputError, match="cannot read"):
            count_gene_reads(bam, _GENE, 0.95, 0)


class TestGenerateCoverage:
    @staticmethod
    def _depth_at(path: Path, pos: int) -> int:
        for line in path.read_text().splitlines():
            _chrom, p, d = line.split("\t")
            if int(p) == pos:
                return int(d)
        raise AssertionError(f"position {pos} not in {path}")

    def test_all_reads_by_default(self, tmp_path: Path) -> None:
        bam = _write_bam(tmp_path / "a.bam", _READS)
        out = tmp_path / "cov.tsv"
        generate_coverage(bam, _GENE, out)
        assert len(out.read_text().splitlines()) == 100
        assert self._depth_at(out, 150) == 2
        assert self._depth_at(out, 190) == 3

    def test_min_mapq_is_applied(self, tmp_path: Path) -> None:
        bam = _write_bam(tmp_path / "a.bam", _READS)
        out = tmp_path / "cov.tsv"
        generate_coverage(bam, _GENE, out, min_mapq=20)
        assert self._depth_at(out, 150) == 1
        assert self._depth_at(out, 190) == 2

    def test_sequence_not_in_bam_gives_empty_file(self, tmp_path: Path) -> None:
        bam = _write_bam(tmp_path / "a.bam", _READS)
        out = tmp_path / "cov.tsv"
        generate_coverage(bam, Region("g", "Chr1", 101, 200), out, chrom_missing=True)
        assert out.read_text() == ""

    def test_other_failures_are_errors(self, tmp_path: Path) -> None:
        bam = tmp_path / "a.bam"
        bam.write_text("not a BAM\n")
        with pytest.raises(CountInputError, match="samtools depth failed"):
            generate_coverage(bam, _GENE, tmp_path / "cov.tsv")


class TestCountDirectory:
    def test_counts_and_coverage(self, tmp_path: Path) -> None:
        run = _sample_dir(tmp_path)
        count_directory(run, run, [_GENE], 0.95, 20, "")
        merged = (run / "11_count" / "gene_counts_all.tsv").read_text().splitlines()
        assert merged[1].split("\t")[:3] == ["geneA", "bc01/bc01_RPI_1", "1"]
        cov = run / "11_count" / "coverage" / "bc01_bc01_RPI_1_geneA.depth.tsv"
        assert TestGenerateCoverage._depth_at(cov, 150) == 1

    def test_no_region_name_in_the_bams_stops_before_writing(self, tmp_path: Path) -> None:
        run = _sample_dir(tmp_path)
        regions = [Region("geneA", "Chr1", 101, 200), Region("geneB", "Chr1", 300, 400)]
        with pytest.raises(CountInputError, match=r"Chr1.*have: chr1"):
            count_directory(run, run, regions, 0.95, 0, "")
        assert not (run / "11_count").exists()

    def test_some_region_names_missing_is_a_warning(
        self, tmp_path: Path, caplog: pytest.LogCaptureFixture,
    ) -> None:
        run = _sample_dir(tmp_path)
        regions = [_GENE, Region("geneM", "chrM", 1, 50)]
        with caplog.at_level("WARNING", logger="l3rseq.count"):
            count_directory(run, run, regions, 0.95, 0, "")
        assert "sequence 'chrM' (1 region(s)) is not in 1 of 1 BAM file(s)" in caplog.text
        rows = [line.split("\t") for line in
                (run / "11_count" / "gene_counts_all.tsv").read_text().splitlines()[1:]]
        assert [(r[0], r[2]) for r in rows] == [("geneA", "2"), ("geneM", "0")]

    def test_bam_without_index_stops_before_writing(self, tmp_path: Path) -> None:
        run = _sample_dir(tmp_path, index=False)
        with pytest.raises(CountInputError, match="no index"):
            count_directory(run, run, [_GENE], 0.95, 0, "")
        assert not (run / "11_count").exists()

    def test_cli_returns_1_and_says_why(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
        caplog: pytest.LogCaptureFixture,
    ) -> None:
        run = _sample_dir(tmp_path)
        regions_tsv = tmp_path / "regions.tsv"
        regions_tsv.write_text("geneA\tChr1\t101\t200\n")
        monkeypatch.setattr("sys.argv", [
            "count", "--input", str(run), "--outdir", str(run),
            "--regions", str(regions_tsv),
        ])
        with caplog.at_level("ERROR", logger="l3rseq.count"):
            assert count_main() == 1
        assert "ERROR: none of the sequence names in the regions file" in caplog.text

    @pytest.mark.parametrize(("regions", "text"), [
        ("", "ERROR: No regions found in"),
        ("geneA\tchr1\t101\t200\n", "ERROR: No 09_correct or 07_map directory found in"),
    ])
    def test_errors_can_be_searched_for(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
        caplog: pytest.LogCaptureFixture, regions: str, text: str,
    ) -> None:
        """An empty folder, or no region: exit status 1 and the word ERROR, as in every step."""
        regions_tsv = tmp_path / "regions.tsv"
        regions_tsv.write_text(regions)
        monkeypatch.setattr("sys.argv", [
            "count", "--input", str(tmp_path), "--outdir", str(tmp_path / "out"),
            "--regions", str(regions_tsv),
        ])
        with caplog.at_level("ERROR", logger="l3rseq.count"):
            try:
                status: object = count_main()
            except SystemExit as exc:
                status = exc.code
        assert status == 1
        assert text in caplog.text


@pytest.mark.parametrize("flag", [0x100, 0x800])
def test_secondary_and_supplementary_cannot_double_depth(tmp_path: Path, flag: int) -> None:
    original = _write_bam(tmp_path / "primary.bam", [_READS[0]])
    bam = tmp_path / "both.bam"
    with pysam.AlignmentFile(str(original), "rb") as src, pysam.AlignmentFile(
        str(bam), "wb", template=src
    ) as dst:
        read = next(src)
        dst.write(read)
        read.flag |= flag
        dst.write(read)
    pysam.index(str(bam))
    out = tmp_path / "depth.tsv"
    generate_coverage(bam, _GENE, out)
    assert TestGenerateCoverage._depth_at(out, 150) == 1
    assert count_gene_reads(bam, _GENE, 0.95, 0).total == 1


def test_skip_correct_ignores_stale_corrected_bam(tmp_path: Path) -> None:
    run = _sample_dir(tmp_path)
    old = run / "09_correct/bc01/bc01_RPI_1/bc01_RPI_1_corrected.sort.bam"
    _write_bam(old, [])
    count_directory(run, run, [_GENE], 0.95, 0, "", source="07_map")
    rows = (run / "11_count/gene_counts_all.tsv").read_text().splitlines()
    assert rows[1].split("\t")[2] == "2"


def test_tables_of_an_earlier_run_are_replaced(tmp_path: Path) -> None:
    """One of an option that is off now goes; a hard link to another run is not written to."""
    run = _sample_dir(tmp_path / "it's $5")  # (names that bash must not read as its own words)
    count_directory(run, run, [_GENE], 0.95, 0, _GENE.name)
    out = run / "11_count"
    old = {p: p.read_text() for p in out.rglob("*.tsv")}
    assert out / "gene_counts_normalized.tsv" in old
    for i, path in enumerate(old):
        os.link(path, tmp_path / f"other{i}")
    count_directory(run, run, [_GENE], 0.95, 61, "")
    assert not (out / "gene_counts_normalized.tsv").exists()
    assert [(tmp_path / f"other{i}").read_text() for i in range(len(old))] == list(old.values())


def test_missing_sample_is_not_a_zero_count(tmp_path: Path) -> None:
    run = _sample_dir(tmp_path)
    (run / "07_map/bc01/bc01_RPI_2").mkdir()
    with pytest.raises(CountInputError, match="Missing sample BAM"):
        count_directory(run, run, [_GENE], 0.95, 0, "")
    assert not (run / "11_count").exists()
