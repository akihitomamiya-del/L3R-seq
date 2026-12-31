"""Tests for l3rseq.export_csv (step 10: corrected SAM to CSV + quality report).

The expected files under tests/data/step10/expected_v1.2.3/ were written by
step 10 of v1.2.3 (awk and Python text inside scripts/10_export_csv.sh); the
module has to reproduce them byte for byte. tests/benchmarks/diff_step10.sh
makes the same comparison on whole run folders.
"""

from __future__ import annotations

import io
from pathlib import Path

import pytest

from l3rseq.export_csv import (
    CSV_HEADER_BASE,
    ExportError,
    csv_header,
    export_sample,
    main,
    quality_report,
    sam_line_to_csv,
    write_csv,
)

DATA = Path(__file__).resolve().parents[1] / "data" / "step10"
EXPECTED = DATA / "expected_v1.2.3"

CORE = "r1\t0\tchrT\t100\t60\t50M\t*\t0\t0\tACGT\tIIII"
BASE_HEADER = ",".join(CSV_HEADER_BASE)


DEFAULT_TAGS = "3E:i:733\tRC:i:0\tRS:Z:\tTL:i:0\tDS:i:7330000\tEC:i:1\tNC:i:0\tmL:i:50\tVR:Z:61CT;"


def sam(name: str = "r1", cigar: str = "50M", tags: str = DEFAULT_TAGS) -> str:
    return f"{name}\t0\tchrT\t100\t60\t{cigar}\t*\t0\t0\tACGT\tIIII\t{tags}"


# --------------------------------------------------------------------------
# Same bytes as v1.2.3
# --------------------------------------------------------------------------


class TestSameAsV123:
    @pytest.mark.parametrize("sample", ["plain", "sc_sj", "no_reads"])
    def test_csv_and_report(self, sample: str, tmp_path: Path) -> None:
        sam_path = DATA / "09_correct" / "bc10" / sample / f"{sample}_corrected.sam"
        csv_path = tmp_path / f"bc10_{sample}.csv"
        report_path = tmp_path / f"bc10_{sample}_quality_report.txt"

        rows = export_sample(sam_path, csv_path, report_path, f"bc10 / {sample}")

        expected_csv = (EXPECTED / csv_path.name).read_bytes()
        assert csv_path.read_bytes() == expected_csv
        assert report_path.read_bytes() == (EXPECTED / report_path.name).read_bytes()
        assert rows == expected_csv.count(b"\n") - 1
        assert not (tmp_path / f"bc10_{sample}.csv.tmp").exists()

    def test_fixture_has_the_cases_it_is_meant_to_have(self) -> None:
        """Guards the fixture: a missing DS tag, SC, splice tags, no reads."""
        plain = (DATA / "09_correct/bc10/plain/plain_corrected.sam").read_text()
        reads = [line for line in plain.splitlines() if not line.startswith("@")]
        assert sum("\tDS:i:" not in line for line in reads) == 2
        sc_sj = (DATA / "09_correct/bc10/sc_sj/sc_sj_corrected.sam").read_text()
        assert "\tSC:i:" in sc_sj and "\tSJ:Z:" in sc_sj
        no_reads = (DATA / "09_correct/bc10/no_reads/no_reads_corrected.sam").read_text()
        assert all(line.startswith("@") for line in no_reads.splitlines())


# --------------------------------------------------------------------------
# Header
# --------------------------------------------------------------------------


class TestCsvHeader:
    def test_plain(self) -> None:
        assert csv_header(sam()) == BASE_HEADER + ",noise_count,matched_length,All_mismatches"

    def test_no_read(self) -> None:
        assert csv_header("") == BASE_HEADER + ",noise_count,matched_length,All_mismatches"

    def test_secondary_count(self) -> None:
        line = sam(tags="3E:i:7\tRC:i:0\tRS:Z:\tTL:i:0\tDS:i:70000\tEC:i:1\tSC:i:2\tNC:i:0")
        assert csv_header(line) == (
            BASE_HEADER + ",secondary_editing_count,noise_count,matched_length,All_mismatches"
        )

    def test_splice(self) -> None:
        line = sam(tags="3E:i:7\tRC:i:0\tRS:Z:\tTL:i:0\tDS:i:70000\tEC:i:1\tNC:i:0\tSJ:Z:S")
        assert csv_header(line).endswith(
            ",All_mismatches,splice_pattern,introns_spliced,introns_retained"
        )
        assert "secondary_editing_count" not in csv_header(line)

    def test_both(self) -> None:
        line = sam(tags="EC:i:1\tSC:i:2\tNC:i:0\tmL:i:5\tVR:Z:\tSJ:Z:SR\tSI:i:1\tIR:i:1")
        assert csv_header(line).split(",")[17:] == [
            "secondary_editing_count",
            "noise_count",
            "matched_length",
            "All_mismatches",
            "splice_pattern",
            "introns_spliced",
            "introns_retained",
        ]

    def test_column_count_matches_a_row(self) -> None:
        for tags in (
            "3E:i:7\tRC:i:0\tRS:Z:\tTL:i:0\tDS:i:70000\tEC:i:1\tNC:i:0\tmL:i:5\tVR:Z:",
            "3E:i:7\tRC:i:0\tRS:Z:\tTL:i:0\tDS:i:70000\tEC:i:1\tSC:i:0\tNC:i:0\tmL:i:5\tVR:Z:"
            "\tSJ:Z:S\tSI:i:1\tIR:i:0",
        ):
            line = sam(tags=tags)
            assert len(csv_header(line).split(",")) == len(sam_line_to_csv(line).split(","))


# --------------------------------------------------------------------------
# One line
# --------------------------------------------------------------------------


class TestSamLineToCsv:
    def test_tabs_become_commas(self) -> None:
        assert sam_line_to_csv(sam()) == sam().replace("\t", ",")

    def test_ds_put_back_when_missing(self) -> None:
        line = sam(tags="3E:i:250012\tRC:i:3\tRS:Z:AAA\tTL:i:0\tEC:i:2\tNC:i:0\tmL:i:50\tVR:Z:")
        row = sam_line_to_csv(line).split(",")
        assert row[15] == "DS:i:2500120003"
        assert row[14] == "TL:i:0" and row[16] == "EC:i:2"
        assert len(row) == len(line.split("\t")) + 1

    def test_ds_present_is_left_alone(self) -> None:
        line = sam(tags="3E:i:7\tRC:i:3\tRS:Z:AAA\tTL:i:0\tDS:i:99\tEC:i:2")
        assert sam_line_to_csv(line) == line.replace("\t", ",")

    def test_value_beyond_32_bit(self) -> None:
        line = sam(tags="3E:i:2000000000\tRC:i:9999\tRS:Z:\tTL:i:0\tEC:i:0")
        assert sam_line_to_csv(line).split(",")[15] == "DS:i:20000000009999"

    def test_row_with_13_fields_is_padded(self) -> None:
        line = CORE + "\t3E:i:300000\tRC:i:5"
        assert sam_line_to_csv(line) == CORE.replace("\t", ",") + (
            ",3E:i:300000,RC:i:5,,,DS:i:3000000005"
        )

    def test_row_with_14_fields_is_padded(self) -> None:
        line = CORE + "\t3E:i:300001\tRC:i:0\tRS:Z:"
        assert sam_line_to_csv(line).endswith(",RC:i:0,RS:Z:,,DS:i:3000010000")

    def test_no_repair_without_the_two_tags(self) -> None:
        assert sam_line_to_csv(CORE) == CORE.replace("\t", ",")
        other = CORE + "\tNM:i:0\tRC:i:5\tRS:Z:\tTL:i:0\tEC:i:1"
        assert sam_line_to_csv(other) == other.replace("\t", ",")

    def test_empty_line(self) -> None:
        assert sam_line_to_csv("") == ""

    @pytest.mark.parametrize("tags", ["3E:i:12x\tRC:i:0", "3E:i:12\tRC:i:", "3E:i:1.5\tRC:i:0"])
    def test_number_that_is_not_one(self, tags: str) -> None:
        with pytest.raises(ExportError, match="is not an integer"):
            sam_line_to_csv(CORE + "\t" + tags)


# --------------------------------------------------------------------------
# A file
# --------------------------------------------------------------------------


def _csv(lines: list[str]) -> tuple[str, int]:
    out = io.StringIO()
    rows = write_csv(lines, out)
    return out.getvalue(), rows


class TestWriteCsv:
    def test_header_lines_are_skipped(self) -> None:
        text, rows = _csv(["@HD\tVN:1.6\n", "@SQ\tSN:chrT\tLN:9\n", sam() + "\n"])
        assert text == csv_header(sam()) + "\n" + sam().replace("\t", ",") + "\n"
        assert rows == 1

    def test_no_reads(self) -> None:
        text, rows = _csv(["@HD\tVN:1.6\n"])
        assert text == csv_header("") + "\n"
        assert rows == 0

    def test_empty_file(self) -> None:
        assert _csv([]) == (csv_header("") + "\n", 0)

    def test_file_without_reads_gets_the_columns_of_the_run(self) -> None:
        # count_pattern set: every CSV of the run has secondary_editing_count,
        # also the CSV of a sample without reads (such files had 20 columns,
        # the others 21).
        out = io.StringIO()
        rows = write_csv(["@HD\tVN:1.6\n"], out, secondary_count=True)
        with_sc = sam("a", tags="3E:i:7\tRC:i:0\tRS:Z:\tTL:i:0\tDS:i:70000\tEC:i:1\tSC:i:2")
        assert (out.getvalue(), rows) == (csv_header(with_sc) + "\n", 0)
        assert "secondary_editing_count" in out.getvalue()
        out = io.StringIO()
        write_csv([], out, secondary_count=True, splice_columns=True)
        assert out.getvalue().rstrip("\n").split(",")[-3:] == [
            "splice_pattern",
            "introns_spliced",
            "introns_retained",
        ]

    def test_file_without_reads_gets_the_restored_end_columns_of_the_run(self) -> None:
        # restore_clipped_ends on: every CSV of the run ends with the two
        # restored_* columns, also the CSV of a sample without reads.
        out = io.StringIO()
        write_csv([], out, secondary_count=True, restored_columns=True)
        header = out.getvalue().rstrip("\n").split(",")
        assert header[-2:] == ["restored_5prime", "restored_3prime"]
        assert "secondary_editing_count" in header
        out = io.StringIO()
        write_csv([], out, secondary_count=True)
        assert "restored_5prime" not in out.getvalue()

    def test_with_reads_the_first_read_decides_whatever_the_options(self) -> None:
        out = io.StringIO()
        write_csv([sam() + "\n"], out, secondary_count=True, splice_columns=True)
        assert out.getvalue() == csv_header(sam()) + "\n" + sam().replace("\t", ",") + "\n"
        assert "secondary_editing_count" not in out.getvalue()

    def test_last_line_without_newline(self) -> None:
        text, rows = _csv([sam("a") + "\n", sam("b")])
        assert text.endswith(sam("b").replace("\t", ",") + "\n")
        assert rows == 2

    def test_header_is_decided_by_the_first_read_only(self) -> None:
        with_sc = sam("b", tags="3E:i:7\tRC:i:0\tRS:Z:\tTL:i:0\tDS:i:70000\tEC:i:1\tSC:i:2")
        text, _ = _csv([sam("a") + "\n", with_sc + "\n"])
        assert "secondary_editing_count" not in text.splitlines()[0]

    def test_blank_line_is_a_row_but_does_not_decide_the_header(self) -> None:
        with_sc = sam("a", tags="3E:i:7\tRC:i:0\tRS:Z:\tTL:i:0\tDS:i:70000\tEC:i:1\tSC:i:2")
        text, rows = _csv(["@HD\n", "\n", with_sc + "\n", "\n"])
        lines = text.split("\n")
        assert "secondary_editing_count" in lines[0]
        assert lines[1] == "" and lines[2].startswith("a,0,chrT") and lines[3] == ""
        assert rows == 3

    def test_only_blank_lines(self) -> None:
        assert _csv(["\n", "\n"]) == (csv_header("") + "\n\n\n", 2)

    def test_carriage_return_stays_in_the_last_field(self) -> None:
        text, _ = _csv([sam() + "\r\n"])
        assert text.endswith("VR:Z:61CT;\r\n")

    def test_error_names_the_line(self) -> None:
        with pytest.raises(ExportError, match=r"^line 3: 3E tag is not an integer"):
            _csv(["@HD\n", sam() + "\n", CORE + "\t3E:i:x\tRC:i:0\n"])


# --------------------------------------------------------------------------
# Quality report
# --------------------------------------------------------------------------


def _tags(ec: int = 0, nc: int = 0, vr: str = "", extra: str = "") -> str:
    return (
        f"3E:i:733\tRC:i:0\tRS:Z:\tTL:i:0\tDS:i:7330000\tEC:i:{ec}\tNC:i:{nc}\tmL:i:50\tVR:Z:{vr}"
        + extra
    )


class TestQualityReport:
    def test_no_reads(self) -> None:
        assert quality_report(["@HD\tVN:1.6\n"], "bc / s") == "No reads found.\n"
        assert quality_report([], "bc / s") == "No reads found.\n"

    def test_title_and_totals(self) -> None:
        lines = [
            sam("a", "50M", _tags(ec=2, nc=1, vr="10CT;20CT;30GA;")) + "\n",
            sam("b", "20M2I28M3D10M", _tags(ec=1, vr="10CT;")) + "\n",
        ]
        report = quality_report(lines, "barcode01 / RPI_1")
        assert report.startswith("L3Rseq Quality Report: barcode01 / RPI_1\n" + "=" * 60 + "\n")
        assert "  Reads:                    2\n" in report
        # aligned = M + I + D: 50 + (20 + 28 + 10 + 2 + 3)
        assert "  Total aligned bases:      113\n" in report
        assert "  Mean read length:         56 bp\n" in report
        assert "  Total mismatches (VR):    4\n" in report
        assert "  RNA editing (EC):         3\n" in report
        assert "  Noise substitutions (NC): 1\n" in report
        assert "  Insertions:               2 bases  (1 events)\n" in report
        assert "  Deletions:                3 bases  (1 events)\n" in report
        assert "  Error-free reads:         0 / 2  (0.0%)\n" in report
        assert "    C\u2192T:       3  (editing)\n" in report
        assert "    G\u2192A:       1\n" in report
        assert "Secondary count" not in report
        assert "Splicing analysis" not in report

    def test_accuracy_figures(self) -> None:
        # 1 noise substitution and 1 inserted base in 1000 aligned bases
        lines = [sam("a", "999M1I", _tags(nc=1, vr="5GA;")) + "\n"]
        report = quality_report(lines, "x")
        assert "  Q (subs only):            Q30.0  (error rate 0.001000)\n" in report
        assert "  Q (subs + indels):        Q27.0  (error rate 0.002000)\n" in report

    def test_no_error_is_q99(self) -> None:
        report = quality_report([sam("a", "100M", _tags()) + "\n"], "x")
        assert "  Q (subs only):            Q99.0  (error rate 0.000000)\n" in report
        assert "  Q (subs + indels):        Q99.0  (error rate 0.000000)\n" in report
        assert "  Error-free reads:         1 / 1  (100.0%)\n" in report

    def test_introns_are_not_aligned_bases(self) -> None:
        report = quality_report([sam("a", "40M200N60M", _tags()) + "\n"], "x")
        assert "  Total aligned bases:      100\n" in report

    def test_secondary_count_line(self) -> None:
        tags = "3E:i:7\tRC:i:0\tRS:Z:\tTL:i:0\tDS:i:70000\tEC:i:1\tSC:i:4\tNC:i:0\tmL:i:5\tVR:Z:"
        report = quality_report([sam(tags=tags) + "\n"], "x")
        assert "  Secondary count (SC):     4\n" in report

    def test_editing_mark_needs_the_top_type_to_reach_ec(self) -> None:
        # EC says 5, the most frequent type has 2: nothing is marked
        report = quality_report([sam("a", "50M", _tags(ec=5, vr="1CT;2CT;3GA;")) + "\n"], "x")
        assert "(editing)" not in report

    def test_types_with_equal_counts_keep_first_seen_order(self) -> None:
        lines = [
            sam("a", "50M", _tags(vr="1AG;2CT;")) + "\n",
            sam("b", "50M", _tags(vr="3CT;4AG;")) + "\n",
        ]
        report = quality_report(lines, "x")
        assert report.index("A\u2192G") < report.index("C\u2192T")

    def test_unreadable_vr_items_are_ignored(self) -> None:
        report = quality_report([sam("a", "50M", _tags(vr="7GA;x;;9ZZ; 12TC ;")) + "\n"], "x")
        assert "  Total mismatches (VR):    2\n" in report

    def test_short_lines_are_not_reads(self) -> None:
        report = quality_report(["short\t0\tchrT\n", sam() + "\n"], "x")
        assert "  Reads:                    1\n" in report

    def test_read_without_tags_counts_with_zeros(self) -> None:
        report = quality_report([CORE + "\n"], "x")
        assert "  Reads:                    1\n" in report
        assert "  RNA editing (EC):         0\n" in report

    def test_splicing_section(self) -> None:
        def spliced(name: str, pattern: str) -> str:
            return sam(name, "50M", _tags(extra=f"\tSJ:Z:{pattern}\tSI:i:0\tIR:i:0")) + "\n"

        lines = (
            [spliced(f"s{i}", "SS") for i in range(3)]
            + [spliced("r0", "RR"), spliced("m0", "SR"), spliced("n0", "--"), spliced("p0", "S-")]
        )
        report = quality_report(lines, "x")
        assert "  Splicing analysis (2 intron(s) annotated)\n" in report
        # the read with "--" reaches no intron: counted as a read, not as spanning
        assert "  Reads spanning intron(s):  6 / 7\n" in report
        assert "    Intron 1:  spliced 5/6 (83.3%)\n" in report
        assert "    Intron 2:  spliced 3/5 (60.0%)\n" in report
        assert "    SS       3  ( 50.0%)  fully spliced\n" in report
        assert "    RR       1  ( 16.7%)  unspliced\n" in report
        assert "    SR       1  ( 16.7%)  \n" in report

    def test_at_most_ten_patterns_are_listed(self) -> None:
        patterns = "SSS RRR SRS SSR RSS S-- -S- --S R-- -R- SR- RS-".split()
        lines = [
            sam(f"r{i}", "50M", _tags(extra=f"\tSJ:Z:{p}\tSI:i:0\tIR:i:0")) + "\n"
            for i, p in enumerate(patterns)
        ]
        report = quality_report(lines, "x")
        listed = report.split("Splice pattern distribution:\n")[1].splitlines()
        assert [row.split()[0] for row in listed] == patterns[:10]

    @pytest.mark.parametrize("tag", ["EC", "SC", "NC"])
    def test_tag_that_is_not_a_number(self, tag: str) -> None:
        bad = sam("b", "50M", f"3E:i:7\tRC:i:0\tRS:Z:\tTL:i:0\tDS:i:70000\t{tag}:i:many")
        with pytest.raises(ExportError, match=rf"^line 3: {tag} tag is not an integer: 'many'$"):
            quality_report(["@HD\n", sam() + "\n", bad + "\n"], "x")

    def test_noise_without_aligned_bases(self) -> None:
        with pytest.raises(ExportError, match="no aligned base"):
            quality_report([sam("a", "*", _tags(nc=2)) + "\n"], "x")


# --------------------------------------------------------------------------
# Files and command line
# --------------------------------------------------------------------------


def _paths(tmp_path: Path) -> tuple[Path, Path, Path]:
    return tmp_path / "s_corrected.sam", tmp_path / "bc_s.csv", tmp_path / "bc_s_quality_report.txt"


class TestExportSample:
    def test_bytes_that_are_not_utf8_pass_through(self, tmp_path: Path) -> None:
        sam_path, csv_path, report_path = _paths(tmp_path)
        sam_path.write_bytes(b"@HD\n" + sam("r\xff\xfe").encode("latin-1") + b"\n")
        assert export_sample(sam_path, csv_path, report_path, "bc / s") == 1
        assert b"\nr\xff\xfe,0,chrT," in csv_path.read_bytes()
        assert "  Reads:                    1\n" in report_path.read_text(encoding="utf-8")

    def test_crlf_file(self, tmp_path: Path) -> None:
        sam_path, csv_path, report_path = _paths(tmp_path)
        sam_path.write_bytes((sam("a") + "\r\n" + sam("b") + "\r\n").encode())
        assert export_sample(sam_path, csv_path, report_path, "bc / s") == 2
        assert csv_path.read_bytes().count(b"\r\n") == 2
        assert "  Reads:                    2\n" in report_path.read_text(encoding="utf-8")

    def test_report_is_utf8(self, tmp_path: Path) -> None:
        sam_path, csv_path, report_path = _paths(tmp_path)
        sam_path.write_text(sam() + "\n")
        export_sample(sam_path, csv_path, report_path, "bc / s")
        assert "C\u2192T".encode() in report_path.read_bytes()

    def test_failed_export_leaves_no_output(self, tmp_path: Path) -> None:
        sam_path, csv_path, report_path = _paths(tmp_path)
        csv_path.write_text("csv of an earlier run\n")
        report_path.write_text("report of an earlier run\n")
        sam_path.write_text(sam() + "\n" + sam("b", "50M", "EC:i:oops") + "\n")
        with pytest.raises(ExportError, match=r"s_corrected\.sam: line 2: EC tag"):
            export_sample(sam_path, csv_path, report_path, "bc / s")
        assert sorted(p.name for p in tmp_path.iterdir()) == ["s_corrected.sam"]

    def test_failure_while_writing_the_csv(self, tmp_path: Path) -> None:
        # passes the report (no EC/SC/NC problem), fails in the DS repair
        sam_path, csv_path, report_path = _paths(tmp_path)
        sam_path.write_text(sam() + "\n" + CORE + "\t3E:i:x\tRC:i:0\n")
        with pytest.raises(ExportError, match=r"s_corrected\.sam: line 2: 3E tag"):
            export_sample(sam_path, csv_path, report_path, "bc / s")
        assert sorted(p.name for p in tmp_path.iterdir()) == ["s_corrected.sam"]

    def test_missing_sam(self, tmp_path: Path) -> None:
        sam_path, csv_path, report_path = _paths(tmp_path)
        with pytest.raises(OSError):
            export_sample(sam_path, csv_path, report_path, "bc / s")
        assert list(tmp_path.iterdir()) == []


class TestMain:
    def _argv(self, tmp_path: Path) -> list[str]:
        sam_path, csv_path, report_path = _paths(tmp_path)
        return [
            "--sam", str(sam_path), "--csv", str(csv_path),
            "--report", str(report_path), "--label", "bc / s",
        ]  # fmt: skip

    def test_success(self, tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
        _paths(tmp_path)[0].write_text("@HD\n" + sam() + "\n")
        assert main(self._argv(tmp_path)) == 0
        captured = capsys.readouterr()
        assert captured.out == "" and captured.err == ""
        assert _paths(tmp_path)[1].read_text().count("\n") == 2
        assert _paths(tmp_path)[2].read_text().startswith("L3Rseq Quality Report: bc / s\n")

    def test_bad_tag_is_exit_1_with_the_reason(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        _paths(tmp_path)[0].write_text(sam("a", "50M", "NC:i:1.5") + "\n")
        assert main(self._argv(tmp_path)) == 1
        err = capsys.readouterr().err
        assert err.startswith("[l3rseq.export_csv] ERROR: ")
        assert "s_corrected.sam: line 1: NC tag is not an integer: '1.5'" in err
        assert not _paths(tmp_path)[1].exists() and not _paths(tmp_path)[2].exists()

    def test_missing_input_is_exit_1(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert main(self._argv(tmp_path)) == 1
        assert "s_corrected.sam" in capsys.readouterr().err

    def test_sam_that_is_a_directory(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        _paths(tmp_path)[0].mkdir()
        assert main(self._argv(tmp_path)) == 1
        assert "[l3rseq.export_csv] ERROR: " in capsys.readouterr().err
