"""Regressions at the mapping, correction and export boundaries."""

import csv
import shutil
from pathlib import Path

import pysam
import pytest

from l3rseq.blast import BatchBlastResult
from l3rseq.export_csv import csv_header, export_sample, quality_report
from l3rseq.indel_pairs import sites_of_the_run
from l3rseq.splice import Intron
from l3rseq.tail_correct import (
    _collect_blast_queries,
    _load_conversion_mask,
    compute_correction,
    main,
    tail_correct_sample,
)


def _correct(path: Path, sites: frozenset[str] = frozenset()) -> Path:
    tail_correct_sample(
        input_sam_path=path,
        output_dir=path.parent,
        ref_seqs={"A": "GCTG", "B": "GCTG"},
        known_variants=sites,
        pattern="CT",
        count_pattern="TC",
        clip_thresh=0,
        chrm_db=None,
        cdna_db=None,
        introns=[],
        repair_indels=True,
        repair_variants=sites,
        walk_variants=sites,
        restore_ends=True,
    )
    return path.parent / f"{path.parent.name}_corrected.sam"


HEADER = "@SQ\tSN:A\tLN:4\n@SQ\tSN:B\tLN:4\n"


def _read(name: str, flag: int, contig: str) -> str:
    return f"{name}\t{flag}\t{contig}\t1\t60\t1M1S\t*\t0\t0\tGT\t*\n"


def test_split_and_secondary_do_not_create_molecules(tmp_path: Path) -> None:
    path = tmp_path / "in.sam"
    path.write_text(
        HEADER + _read("same", 2048, "A") + _read("same", 256, "B") + _read("same", 0, "A")
    )
    assert _collect_blast_queries(path, 0) == [(3, "T")]
    sam = _correct(path)
    with pysam.AlignmentFile(str(sam)) as fh:
        assert [(r.query_name, r.flag) for r in fh] == [("same", 0)]
    # A standalone export can also read a pre-fix SAM with split records.
    with sam.open("a") as f:
        f.write(_read("same", 2048, "A") + _read("same", 256, "B"))
    report = tmp_path / "report"
    assert export_sample(sam, tmp_path / "out.csv", report, "sample") == 1
    assert "Reads:                    1\n" in report.read_text()


def test_listed_edit_on_a_does_not_consume_b_tail(tmp_path: Path) -> None:
    path = tmp_path / "in.sam"
    path.write_text(HEADER + _read("first", 0, "A") + _read("second", 0, "B"))
    sam = _correct(path, frozenset({"A\t2CT"}))
    with pysam.AlignmentFile(str(sam)) as fh:
        assert [(r.cigarstring, r.get_tag("EC")) for r in fh] == [("2M", 1), ("1M1S", 0)]
    with pytest.raises(ValueError, match="CHROM"):
        _correct(path, frozenset({"2CT"}))


def test_zero_hits_removes_stale_bam(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    path = tmp_path / "in.sam"
    path.write_text(HEADER + _read("x", 0, "A"))
    chimera = tmp_path / f"{tmp_path.name}_chimeric_rightclip.sort.bam"
    idx = Path(str(chimera) + ".bai")
    with monkeypatch.context() as m:
        m.setattr(
            "l3rseq.tail_correct.run_batch_blast",
            lambda *args: BatchBlastResult(frozenset(), frozenset({1}), None, None, None),
        )
        _correct(path)
    assert chimera.exists() and idx.exists()
    _correct(path)
    assert not chimera.exists() and not idx.exists()


def test_empty_header_uses_actual_schema_even_if_cli_disagrees(tmp_path: Path) -> None:
    path = tmp_path / "in.sam"
    headers = []
    for record in (_read("x", 0, "A"), ""):
        path.write_text(HEADER + record)
        sam = _correct(path)
        out = tmp_path / "out.csv"
        export_sample(sam, out, tmp_path / "report", "sample", splice_columns=True)
        headers.append(out.read_text().splitlines()[0])
    assert headers[0] == headers[1]
    assert "secondary_editing_count" in headers[1] and "restored_5prime" in headers[1]
    assert "splice_pattern" not in headers[1]


def test_conversion_is_not_editing_when_most_frequent() -> None:
    sam = _read("x", 0, "A").strip() + "\tVR:Z:1TC;2TC;3CT;\tEC:i:1\tSC:i:2"
    report = quality_report([sam], "sample", pattern="CT")
    assert "T→C:       2\n" in report and "C→T:       1  (editing)" in report


def test_read_name_cannot_introduce_extra_columns() -> None:
    assert csv_header(_read("SC:i:1-SJ:Z:S", 0, "A")) == csv_header("")


@pytest.mark.skipif(not shutil.which("blastdbcmd"), reason="BLAST is required")
def test_missing_db_fails_even_before_any_queries(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    ref = tmp_path / "ref.fa"
    ref.write_text(">A\nGCTG\n")
    assert main([
        "--input", str(tmp_path), "--outdir", str(tmp_path), "--ref", str(ref),
        "--blast-db", str(tmp_path / "absent"),
    ]) == 1
    assert "blast_db: Cannot open BLAST database" in caplog.text
    assert not (tmp_path / "09_correct").exists()


def test_cdna_search_needs_the_organelle_search(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """Only clips without a hit in the first database are looked for in the second one."""
    (tmp_path / "ref.fa").write_text(">A\nGCTG\n")
    assert main([
        "--input", str(tmp_path), "--outdir", str(tmp_path / "out"),
        "--ref", str(tmp_path / "ref.fa"), "--blast-db2", "cdna",
    ]) == 1
    assert "--blast-db2 requires --blast-db" in caplog.text
    assert not (tmp_path / "out" / "09_correct").exists()


def test_shared_walk_requires_half_of_all_lists() -> None:
    lists = [frozenset({"2CT"}), frozenset({"3CT"}), frozenset()]
    assert sites_of_the_run(lists, include_empty=True) == frozenset()
    assert sites_of_the_run(lists) == frozenset({"2CT", "3CT"})


@pytest.mark.parametrize(
    "ref, seq, cigar, pos, sites",
    [
        ("GTA", "GCA", "1M2S", 1, []),
        ("GTAA", "GCAAAAA", "1M6S", 1, []),
        ("GTN", "GCN", "1M2S", 1, []),
        ("ATG", "ACG", "2S1M", 3, []),
        ("GTTTTTG", "GCCCCCG", "1M6S", 1, ["2TC", "3TC", "4TC", "5TC", "6TC"]),
    ],
)
def test_ambiguous_support_and_conversion_cap(
    ref: str, seq: str, cigar: str, pos: int, sites: list[str]
) -> None:
    result = compute_correction(
        cigar_str=cigar, aln_start=pos, ref_seq=ref, query_seq=seq, known_variants=frozenset(sites),
        pattern="CT", count_pattern="TC", introns=[], restore_ends=True,
    )
    assert result.new_cigar == cigar
    assert ("SC", 0, "i") in result.tags


def test_annotated_donor_blocks_extension() -> None:
    result = compute_correction(
        cigar_str="1M3S", aln_start=1, ref_seq="GTGT" + "A" * 80 + "GT",
        query_seq="GCGT", known_variants=frozenset(), pattern="CT", count_pattern="TC",
        introns=[Intron(2, 84)], restore_ends=True,
    )
    assert result.new_cigar == "1M3S"
    assert "intron_3p" in result.restore_notes


@pytest.mark.parametrize("tail", ["", "AA"])
def test_a_deletion_that_is_an_intron_becomes_an_n(tail: str) -> None:
    result = compute_correction(
        cigar_str="9M80D9M" + ("2S" if tail else ""), aln_start=1,
        ref_seq="GCGTGCGTG" + "A" * 80 + "GCGTGCGTGCC", query_seq="GCGTGCGTG" * 2 + tail,
        known_variants=frozenset(), pattern="CT", count_pattern="TC", introns=[Intron(9, 89)],
    )
    assert result.new_cigar == "9M80N9M" + ("2S" if tail else "")


def test_reverse_legacy_walk_is_not_reported_as_molecular_rescue(tmp_path: Path) -> None:
    path = tmp_path / "in.sam"
    path.write_text(HEADER + _read("rev", 16, "A"))
    sam = _correct(path, frozenset({"A\t2CT"}))
    with pysam.AlignmentFile(str(sam)) as fh:
        r = next(fh)
        assert r.cigarstring == "2M" and r.get_tag("r5") == r.get_tag("r3") == -1
    with next(tmp_path.glob("*_restored_ends.tsv")).open() as f:
        row = next(csv.DictReader(f, delimiter="\t"))
    assert row["legacy_right_walk"] == "1"
    assert row["SC_change"] == "0" and "reverse_unsupported" in row["notes"]


@pytest.mark.usefixtures("no_records")
def test_conversion_mask_contig_and_restoration_baseline(tmp_path: Path) -> None:
    ref = tmp_path / "ref.fa"
    ref.write_text(">A\nGCTG\n>B\nGCTG\n")
    sample = tmp_path / "input" / "bc" / "sample"
    sample.mkdir(parents=True)
    (sample / "sample_mapped_only.sam").write_text(
        HEADER
        + "mapped\t0\tA\t1\t60\t4M\t*\t0\t0\tATCG\t*\n"
        + "clipped\t0\tA\t1\t60\t2M2S\t*\t0\t0\tGCCG\t*\n"
        + "control\t0\tB\t1\t60\t2M2S\t*\t0\t0\tGCCG\t*\n"
        + "other\t0\tA\t1\t60\t3M1S\t*\t0\t0\tGCCG\t*\n"
    )
    mask = tmp_path / "mask.tsv"
    mask.write_text("# one-based\n\nA\t3TC\n")
    args = [
        "--input", str(tmp_path / "input"), "--outdir", str(tmp_path),
        "--ref", str(ref), "--count-pattern", "TC", "--exclude-conversions", str(mask),
    ]
    output = tmp_path / "09_correct" / "bc" / "sample"
    assert main(args) == 0
    with pysam.AlignmentFile(str(output / "sample_corrected.sam")) as fh:
        mapped = next(fh)
        assert tuple(mapped.get_tag(t) for t in ("VR", "EC", "SC", "NC")) == (
            "1GA;2CT;3TC;", 1, 0, 1,
        )
    before = {p: p.read_bytes() for p in (tmp_path / "09_correct").rglob("*") if p.is_file()}
    assert main([*args, "--blast-db", str(tmp_path / "missing")]) == 1  # refused: nothing changes
    assert before == {
        p: p.read_bytes() for p in (tmp_path / "09_correct").rglob("*") if p.is_file()
    }
    assert main([*args, "--restore-clipped-ends"]) == 0
    with pysam.AlignmentFile(str(output / "sample_corrected.sam")) as fh:
        assert [r.get_tag("SC") for r in fh] == [0, 0, 1, 0]
    with (output / "sample_restored_ends.tsv").open() as f:
        rows = {r["read"]: r for r in csv.DictReader(f, delimiter="\t")}
    assert rows["clipped"]["differences_3p"] == "3TC"
    assert rows["clipped"]["SC_change"] == "0"
    assert rows["control"]["SC_change"] == "1"
    assert rows["other"]["SC_without_restoration"] == "0"


def test_conversion_mask_cannot_support_additional_conversions(tmp_path: Path) -> None:
    mask = tmp_path / "mask"
    mask.write_text("1TC\n")
    excluded = _load_conversion_mask(mask, {"A": "TTTG"}, "TC")
    for sites, expected in [(frozenset(), "4M"), (excluded["A"], "1M3S")]:
        result = compute_correction(
            cigar_str="1M3S", aln_start=1, ref_seq="TTTG", query_seq="CCCG",
            known_variants=frozenset(), pattern="CT", count_pattern="TC",
            introns=[], restore_ends=True, exclude_conversions=sites,
        )
        assert result.new_cigar == expected


@pytest.mark.parametrize(
    "contents, pattern, message",
    [
        (None, "TC", "Cannot read"),
        ("# empty", "TC", "No sites"),
        ("A\t3TC", "", "count-pattern"),
        ("3TC", "TC", "CHROM"),
        ("X\t3TC", "TC", "Unknown contig"),
        ("A\t0TC", "TC", "1-based"),
        ("A\t2CT", "TC", "ending in TC"),
        ("A\t2TC", "TC", "reference"),
        ("A\t5TC", "TC", "reference"),
    ],
)
def test_conversion_mask_rejects_bad_input(
    tmp_path: Path, contents: str | None, pattern: str, message: str
) -> None:
    mask = tmp_path / "mask"
    if contents is not None:
        mask.write_text(contents)
    with pytest.raises(ValueError, match=message):
        _load_conversion_mask(mask, {"A": "GCTG", "B": "GCTG"}, pattern)


def test_legacy_input_with_extended_cigar_or_duplicate_primary(tmp_path: Path) -> None:
    path = tmp_path / "in.sam"
    primary = _read("same", 0, "A")
    path.write_text(HEADER + primary.replace("1M", "1="))
    with pytest.raises(ValueError, match="Extended CIGAR"):
        _correct(path)
    path.write_text(HEADER + primary + primary)
    with pytest.raises(ValueError, match="duplicate primary"):
        _correct(path)
