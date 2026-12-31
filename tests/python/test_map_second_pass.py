"""Step 07, second mapping pass: merge of the two minimap2 outputs."""

from __future__ import annotations

import pytest

from l3rseq.map_second_pass import SECOND_PASS_TAG, merge, unmapped_fasta

HEADER = [
    "@HD\tVN:1.6\tSO:unsorted\tGO:query",
    "@SQ\tSN:test_gene\tLN:1520",
    "@PG\tID:minimap2\tPN:minimap2\tVN:2.28-r1209\tCL:minimap2 -ax lr:hq ref.fa in.fa",
]
MAPPED = "plain_400\t0\ttest_gene\t101\t60\t400M\t*\t0\t0\tACGT\t*\tNM:i:0\tAS:i:800"
UNMAPPED_A = "labelled_150\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGT\t*\trl:i:0"
UNMAPPED_B = "shuffled_150\t4\t*\t0\t0\t*\t*\t0\t0\tTTGCA\t*\trl:i:0"
EMPTY = "empty_insert\t4\t*\t0\t0\t*\t*\t0\t0\t\t*\trl:i:0"

HEADER2 = [
    "@HD\tVN:1.6\tSO:unsorted\tGO:query",
    "@SQ\tSN:test_gene\tLN:1520",
    "@PG\tID:minimap2\tPN:minimap2\tVN:2.28-r1209\tCL:minimap2 -ax lr:hq -k11 -w5 ref.fa second.fa",
]
FOUND = (
    "labelled_150\t0\ttest_gene\t101\t35\t150M\t*\t0\t0\tACGTACGT\t*\t"
    "NM:i:17\tms:i:198\tAS:i:198"
)
FOUND_SUPP = "labelled_150\t2048\ttest_gene\t900\t12\t100S50M\t*\t0\t0\tACGT\t*\tNM:i:1\tAS:i:94"
STILL = "shuffled_150\t4\t*\t0\t0\t*\t*\t0\t0\tTTGCA\t*\trl:i:0"


def test_unmapped_fasta_takes_unmapped_reads_with_a_sequence() -> None:
    lines = [*HEADER, MAPPED, UNMAPPED_A, EMPTY, UNMAPPED_B]
    assert list(unmapped_fasta(lines)) == [">labelled_150", "ACGTACGT", ">shuffled_150", "TTGCA"]


def test_mapped_records_stay_byte_identical_and_in_place() -> None:
    first = [*HEADER, MAPPED, UNMAPPED_A, UNMAPPED_B]
    lines, table = merge(first, [*HEADER2, FOUND, STILL])
    assert lines[:3] == HEADER
    assert lines[4] == MAPPED
    assert lines[5] == f"{FOUND}\t{SECOND_PASS_TAG}"
    assert lines[6] == UNMAPPED_B
    assert table == ["labelled_150\t0\t101\t35\t150M\t17\t198"]


def test_second_program_line_is_added_once_after_the_header() -> None:
    lines, _ = merge([*HEADER, MAPPED, UNMAPPED_A], [*HEADER2, FOUND])
    assert lines[3] == (
        "@PG\tID:minimap2.2\tPP:minimap2\tPN:minimap2\tVN:2.28-r1209\t"
        "CL:minimap2 -ax lr:hq -k11 -w5 ref.fa second.fa"
    )
    assert sum(line.startswith("@PG") for line in lines) == 2


def test_nothing_found_leaves_the_first_pass_unchanged() -> None:
    first = [*HEADER, MAPPED, UNMAPPED_A, UNMAPPED_B]
    second = [*HEADER2, UNMAPPED_A, STILL]
    lines, table = merge(first, second)
    assert lines == first
    assert table == []


def test_supplementary_records_follow_their_primary_and_are_not_in_the_table() -> None:
    lines, table = merge([*HEADER, UNMAPPED_A, MAPPED], [*HEADER2, FOUND, FOUND_SUPP])
    assert lines[4] == f"{FOUND}\t{SECOND_PASS_TAG}"
    assert lines[5] == f"{FOUND_SUPP}\t{SECOND_PASS_TAG}"
    assert lines[6] == MAPPED
    assert len(table) == 1


def test_trailing_newlines_are_accepted() -> None:
    first = [line + "\n" for line in (*HEADER, MAPPED, UNMAPPED_A)]
    second = [line + "\n" for line in (*HEADER2, FOUND)]
    lines, table = merge(first, second)
    assert lines[-1] == f"{FOUND}\t{SECOND_PASS_TAG}"
    assert len(table) == 1


def test_a_read_that_is_not_unmapped_in_the_first_pass_is_an_error() -> None:
    stray = FOUND.replace("labelled_150", "plain_400")
    with pytest.raises(ValueError, match="not unmapped reads of the first pass"):
        merge([*HEADER, MAPPED, UNMAPPED_A], [*HEADER2, stray])


def test_primary_accounting_includes_unmapped_and_empty():
    from l3rseq.map_second_pass import check_primaries

    fasta = [">plain_400", ">labelled_150 comment", ">empty_insert"]
    check_primaries(fasta, [*HEADER, MAPPED, FOUND, FOUND_SUPP, EMPTY])
    for malformed in ([MAPPED, FOUND], [FOUND, MAPPED, MAPPED], [MAPPED, FOUND_SUPP, EMPTY]):
        with pytest.raises(ValueError):
            check_primaries(fasta, malformed)
    with pytest.raises(ValueError, match="duplicate FASTA ID"):
        check_primaries([">a", ">a"], [])
    with pytest.raises(ValueError, match="extended CIGAR"):
        check_primaries([">plain_400"], [MAPPED.replace("400M", "400=")])
