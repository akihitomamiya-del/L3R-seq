"""Step 10: CSV table and quality report from one corrected SAM file (step 09).

For one sample this module writes two files:

* ``<barcode>_<sample>.csv``: one row per primary mapped alignment.
  The eleven SAM columns and the step-09 tags, with tabs replaced by commas,
  under a header line.
* ``<barcode>_<sample>_quality_report.txt``: read count, substitution and
  indel totals, accuracy figures and, when introns are annotated, splicing
  figures.

Until v1.2.3 this work was done inside ``scripts/10_export_csv.sh`` by an awk
program (the CSV) and by Python text passed to ``python3 -c`` (the report).
This module reads the step-09 schema alongside the SAM, so empty samples
retain their columns and editing labels use the configured pattern. Older
files without schema metadata still use the supplied column options.
Comments written as
``10_export_csv.sh@v1.2.3`` point to the old code at that tag.

Two things differ from the old code, both for input that step 09 does not
write:

* A problem in the input (a tag that should be a number and is not) stops the
  export with a message that names the file and the line. The old report code
  ran with its error output discarded: the CSV was written, the report was not,
  and the only trace was a warning that python3 is required.
* A carriage return inside a line is kept as part of the line. The old report
  code read the file with universal newlines and counted such a line as two.

Only the standard library is used, so the module runs under any Python 3
without the pysam environment.
"""

from __future__ import annotations

import argparse
import collections
import contextlib
import csv
import io
import json
import math
import re
import sys
from collections.abc import Iterable, Iterator, Sequence
from pathlib import Path
from typing import TextIO

from l3rseq.records import replacing

#: CSV header. ``secondary_editing_count`` (SC tag) and the three splice
#: columns (SJ, SI, IR tags) are present only when step 09 wrote those tags,
#: which it does for every read of a run or for none (``--count-pattern`` and
#: ``--introns`` are options of the run). See :func:`csv_header`.
CSV_HEADER_BASE: tuple[str, ...] = (
    "QNAME",
    "FLAG",
    "RNAME",
    "POS",
    "MAPQ",
    "CIGAR",
    "RNEXT",
    "PNEXT",
    "TLEN",
    "SEQ",
    "QUAL",
    "ThreePrime_end",
    "ThreePrime_tail_length",
    "ThreePrime_tail_seq",
    "translocation",
    "double_sorter",
    "editing_count",
)
CSV_HEADER_SC = "secondary_editing_count"
CSV_HEADER_TAIL: tuple[str, ...] = ("noise_count", "matched_length", "All_mismatches")
CSV_HEADER_SJ: tuple[str, ...] = ("splice_pattern", "introns_spliced", "introns_retained")
#: Present only when step 09 ran with ``--restore-clipped-ends`` (r5 and r3
#: tags, written for every read of such a run).
CSV_HEADER_RESTORED: tuple[str, ...] = ("restored_5prime", "restored_3prime")

_INTEGER = re.compile(r"-?\d+")
_VR_ITEM = re.compile(r"(\d+)([ACGT])([ACGT])")
_CIGAR_I = re.compile(r"(\d+)I")
_CIGAR_D = re.compile(r"(\d+)D")
_CIGAR_M = re.compile(r"(\d+)M")

_RULE = "─"  # box-drawing line used under the section titles
_ARROW = "→"


class ExportError(Exception):
    """The corrected SAM holds something step 10 cannot export."""


def _skip_record(line: str) -> bool:
    """Use the primary mapped alignment, including for older step-09 SAMs."""
    if line.startswith("@"):
        return True
    fields = line.split("\t", 2)
    return len(fields) > 1 and fields[1].isdigit() and bool(int(fields[1]) & 0x904)


def csv_header(
    first_read: str,
    *,
    secondary_count: bool = False,
    splice_columns: bool = False,
    restored_columns: bool = False,
) -> str:
    """Return the CSV header line (no newline) for a corrected SAM file.

    Args:
        first_read: The first read line of the file, or ``""`` when the file
            has no read. With a read, the optional columns are decided from
            this line alone, as in ``10_export_csv.sh@v1.2.3``.
        secondary_count: Used only when ``first_read`` is empty: the run
            writes SC tags (``count_pattern`` is set), so the header of a
            file without reads gets the column too.
        splice_columns: The same for the three splice columns (``introns``).
        restored_columns: The same for the two columns of
            ``restore_clipped_ends``.

    A file without reads has no line to decide from. Until v1.2.10 its header
    then lacked the optional columns, so the empty CSV of a sample had fewer
    columns than the other CSVs of the same run.
    """
    if first_read:
        tags = {tag[:5] for tag in first_read.split("\t")[11:]}
        secondary_count = "SC:i:" in tags
        splice_columns = "SJ:Z:" in tags
        restored_columns = "r5:i:" in tags
    columns = list(CSV_HEADER_BASE)
    if secondary_count:
        columns.append(CSV_HEADER_SC)
    columns.extend(CSV_HEADER_TAIL)
    if splice_columns:
        columns.extend(CSV_HEADER_SJ)
    if restored_columns:
        columns.extend(CSV_HEADER_RESTORED)
    return ",".join(columns)


def _tag_number(field: str, what: str) -> int:
    """Integer value of a ``XX:i:<n>`` field, for the DS repair."""
    text = field[5:]
    if not _INTEGER.fullmatch(text):
        raise ExportError(f"{what} is not an integer: {field!r}")
    return int(text)


def sam_line_to_csv(line: str) -> str:
    """Turn one SAM read line (without its newline) into one CSV row.

    Quote fields containing CSV delimiters. Step 09 leaves the DS tag out when
    its value (3' end x 10000 + tail length) does not fit a SAM integer, which
    happens for reads that end beyond position ~214,748 of a long reference.
    Such a row would have one column fewer than the header and every later
    column would be shifted, so the value is put back here from the 3E and RC
    tags (columns 12 and 13).
    """
    fields = line.split("\t")
    if (
        len(fields) >= 13
        and fields[11].startswith("3E:i:")
        and fields[12].startswith("RC:i:")
        and not (len(fields) >= 16 and fields[15].startswith("DS:"))
    ):
        ds = _tag_number(fields[11], "3E tag") * 10000 + _tag_number(fields[12], "RC tag")
        while len(fields) < 15:
            fields.append("")
        fields.insert(15, f"DS:i:{ds}")
    if "," in line or '"' in line:
        row = io.StringIO()
        csv.writer(row, lineterminator="\n").writerow(fields)
        return row.getvalue().removesuffix("\n")
    return ",".join(fields)


def write_csv(
    lines: Iterable[str],
    out: TextIO,
    *,
    secondary_count: bool = False,
    splice_columns: bool = False,
    restored_columns: bool = False,
) -> int:
    """Write header and rows for the SAM ``lines`` to ``out``.

    Returns the number of rows written (the header not counted).
    ``secondary_count``, ``splice_columns`` and ``restored_columns`` say which
    optional columns the header of a file without reads gets (see
    :func:`csv_header`).

    Lines that start with ``@`` are skipped. An empty line becomes an empty
    row, and it is not used to decide the header: both as the awk program of
    ``10_export_csv.sh@v1.2.3`` did. Rows are therefore held back until the
    first line with content is seen.
    """
    held_back = 0
    header_written = False
    rows = 0
    for lineno, raw in enumerate(lines, 1):
        line = raw[:-1] if raw.endswith("\n") else raw
        if _skip_record(line):
            continue
        if not header_written:
            if line == "":
                held_back += 1
                continue
            out.write(csv_header(line) + "\n")
            out.write("\n" * held_back)
            rows += held_back
            header_written = True
        try:
            out.write(sam_line_to_csv(line) + "\n")
        except ExportError as exc:
            raise ExportError(f"line {lineno}: {exc}") from None
        rows += 1
    if not header_written:
        header = csv_header(
            "",
            secondary_count=secondary_count,
            splice_columns=splice_columns,
            restored_columns=restored_columns,
        )
        out.write(header + "\n")
        out.write("\n" * held_back)
        rows += held_back
    return rows


def _int_tag(tags: dict[str, str], name: str, lineno: int) -> int:
    """Value of an integer tag, 0 when the read does not have it."""
    text = tags.get(name, "0")
    try:
        return int(text)
    except ValueError:
        raise ExportError(f"line {lineno}: {name} tag is not an integer: {text!r}") from None


def quality_report(lines: Iterable[str], label: str, pattern: str | None = None) -> str:
    """Return the text of the quality report for the SAM ``lines``.

    A port of the Python text in ``10_export_csv.sh@v1.2.3``; the wording and
    the number formats are part of the output and must not change.

    Per read: EC, SC and NC come from the tags, the substitution types from
    the VR tag, insertions and deletions from the CIGAR. Introns (N in the
    CIGAR) are not counted as aligned bases or as errors. ``aligned`` is
    M + I + D.

    Args:
        lines: Lines of a corrected SAM file, with or without newlines.
        label: Sample name for the title line (``<barcode> / <sample>``).
    """
    n_reads = 0
    total_aligned = 0
    total_ec = 0
    total_sc = 0
    total_nc = 0
    total_ins_b = 0
    total_del_b = 0
    total_ins_e = 0
    total_del_e = 0
    perfect = 0
    sub_types: collections.Counter[str] = collections.Counter()
    sj_patterns: collections.Counter[str] = collections.Counter()
    sj_reads = 0

    for lineno, line in enumerate(lines, 1):
        if _skip_record(line):
            continue
        fields = line.strip().split("\t")

        # Splice pattern: the first SJ tag of the read. A pattern made only of
        # "-" (the read reaches no intron) is counted as a read, not as a
        # pattern.
        for field in fields[11:]:
            if field.startswith("SJ:Z:"):
                sj_pattern = field[5:]
                if sj_pattern and sj_pattern != "-" * len(sj_pattern):
                    sj_patterns[sj_pattern] += 1
                sj_reads += 1
                break

        if len(fields) < 11:
            continue
        cigar = fields[5]
        tags: dict[str, str] = {}
        for field in fields[11:]:
            parts = field.split(":")
            if len(parts) >= 3:
                tags[parts[0]] = parts[2]

        ec = _int_tag(tags, "EC", lineno)
        sc = _int_tag(tags, "SC", lineno)
        nc = _int_tag(tags, "NC", lineno)

        for item in tags.get("VR", "").split(";"):
            match = _VR_ITEM.match(item.strip())
            if match:
                sub_types[match.group(2) + match.group(3)] += 1

        insertions = [int(length) for length in _CIGAR_I.findall(cigar)]
        deletions = [int(length) for length in _CIGAR_D.findall(cigar)]
        ins_b = sum(insertions)
        del_b = sum(deletions)
        match_b = sum(int(length) for length in _CIGAR_M.findall(cigar))

        n_reads += 1
        total_aligned += match_b + ins_b + del_b
        total_ec += ec
        total_sc += sc
        total_nc += nc
        total_ins_b += ins_b
        total_del_b += del_b
        total_ins_e += len(insertions)
        total_del_e += len(deletions)
        if nc + ins_b + del_b == 0:
            perfect += 1

    if n_reads == 0:
        return "No reads found.\n"

    total_mm = sum(sub_types.values())
    total_err = total_nc + total_ins_b + total_del_b
    if total_aligned == 0 and total_err > 0:
        raise ExportError(
            f"{total_err} noise substitutions and indel bases but no aligned base: "
            "the CIGAR strings and the NC tags do not belong together"
        )
    err_sub = total_nc / total_aligned if total_nc > 0 else 0.0
    err_all = total_err / total_aligned if total_err > 0 else 0.0
    q_sub = -10 * math.log10(err_sub) if err_sub > 0 else 99.0
    q_all = -10 * math.log10(err_all) if err_all > 0 else 99.0

    # New runs supply the actual pattern. With older SAMs mark a type
    # only when it alone can account for all observed edits.
    sorted_types = sub_types.most_common()
    if pattern is not None:
        ec_types = {pair.strip()[:2] for pair in pattern.split(",")}
    else:
        ec_types = {pair for pair, n in sorted_types if n == total_ec}
        if len(ec_types) != 1:
            ec_types.clear()

    out: list[str] = []
    w = out.append
    w(f"L3Rseq Quality Report: {label}\n")
    w("=" * 60 + "\n")
    w(f"  Reads:                    {n_reads:,}\n")
    w(f"  Total aligned bases:      {total_aligned:,}\n")
    w(f"  Mean read length:         {total_aligned // n_reads:,} bp\n")
    w("\n")
    w("  Substitution analysis\n")
    w("  " + _RULE * 24 + "\n")
    w(f"  Total mismatches (VR):    {total_mm:,}\n")
    w(f"  RNA editing (EC):         {total_ec:,}\n")
    if total_sc > 0:
        w(f"  Secondary count (SC):     {total_sc:,}\n")
    w(f"  Noise substitutions (NC): {total_nc:,}\n")
    w("\n")
    w("  Indel analysis (from CIGAR)\n")
    w("  " + _RULE * 28 + "\n")
    w(f"  Insertions:               {total_ins_b:,} bases  ({total_ins_e:,} events)\n")
    w(f"  Deletions:                {total_del_b:,} bases  ({total_del_e:,} events)\n")
    w("\n")
    w("  Aggregate accuracy (excluding biological editing)\n")
    w("  " + _RULE * 50 + "\n")
    w(f"  Q (subs only):            Q{q_sub:.1f}  (error rate {err_sub:.6f})\n")
    w(f"  Q (subs + indels):        Q{q_all:.1f}  (error rate {err_all:.6f})\n")
    w(f"  Error-free reads:         {perfect:,} / {n_reads:,}  ({100 * perfect / n_reads:.1f}%)\n")
    w("\n")
    w("  All substitution types\n")
    w("  " + _RULE * 24 + "\n")
    for pair, count in sorted_types:
        marker = "  (editing)" if pair in ec_types else ""
        w(f"    {pair[0]}{_ARROW}{pair[1]}:  {count:>6,}{marker}\n")

    if sj_reads > 0:
        n_introns = len(next(iter(sj_patterns), ""))
        spanning = sum(sj_patterns.values())
        w("\n")
        w(f"  Splicing analysis ({n_introns} intron(s) annotated)\n")
        w("  " + _RULE * 40 + "\n")
        w(f"  Reads spanning intron(s):  {spanning:,} / {sj_reads:,}\n")
        if n_introns > 0:
            w("\n  Per-intron splicing efficiency:\n")
            for idx in range(n_introns):
                spliced = sum(
                    count
                    for pattern, count in sj_patterns.items()
                    if len(pattern) > idx and pattern[idx] == "S"
                )
                covered = sum(
                    count
                    for pattern, count in sj_patterns.items()
                    if len(pattern) > idx and pattern[idx] in "SR"
                )
                if covered > 0:
                    w(
                        f"    Intron {idx + 1}:  spliced {spliced:,}/{covered:,}"
                        f" ({100 * spliced / covered:.1f}%)\n"
                    )
        w("\n  Splice pattern distribution:\n")
        for pattern, count in sj_patterns.most_common(10):
            pct = 100 * count / spanning if spanning > 0 else 0.0
            if all(c == "S" for c in pattern):
                meaning = "fully spliced"
            elif all(c == "R" for c in pattern):
                meaning = "unspliced"
            else:
                meaning = ""
            w(f"    {pattern}  {count:>6,}  ({pct:>5.1f}%)  {meaning}\n")

    return "".join(out)


def _sam_lines(path: Path) -> Iterator[str]:
    """Lines of a SAM file. Bytes that are not UTF-8 pass through unchanged."""
    with open(path, encoding="utf-8", errors="surrogateescape", newline="\n") as handle:
        yield from handle


def _remove_quietly(*paths: Path) -> None:
    for path in paths:
        with contextlib.suppress(OSError):
            path.unlink()


def export_sample(
    sam_path: Path,
    csv_path: Path,
    report_path: Path,
    label: str,
    *,
    secondary_count: bool = False,
    splice_columns: bool = False,
    restored_columns: bool = False,
) -> int:
    """Write the CSV and the quality report of one sample.

    The report text is worked out first, so that a problem in the input is
    found before any file is written. The CSV is written under a temporary
    name and moved into place when it is complete.

    When the export fails, neither a CSV nor a report is left for the sample:
    files of an earlier run at the same paths are removed, so that they cannot
    be taken for the result of this run.

    Returns:
        The number of CSV rows (the header not counted).

    Raises:
        ExportError: The SAM holds something that cannot be exported. The
            message names the file and the line.
        OSError: A file cannot be read or written.
    """
    try:
        # A standalone export has no access to the run configuration.
        # Prefer the schema step 09 actually used, including parsed introns.
        schema_path = sam_path.with_suffix(".schema.json")
        pattern = None
        if schema_path.is_file():
            try:
                schema = json.loads(schema_path.read_text())
                secondary_count = schema["secondary_count"]
                splice_columns = schema["splice_columns"]
                restored_columns = schema["restored_columns"]
                pattern = schema["pattern"]
                if not isinstance(pattern, str) or not all(
                    isinstance(v, bool) for v in (secondary_count, splice_columns, restored_columns)
                ):
                    raise ValueError("invalid field types")
            except (KeyError, ValueError, TypeError) as exc:
                raise ExportError(f"invalid schema {schema_path}: {exc}") from None
        report = quality_report(_sam_lines(sam_path), label, pattern)
        with replacing(csv_path, errors="surrogateescape") as out:
            rows = write_csv(
                _sam_lines(sam_path),
                out,
                secondary_count=secondary_count,
                splice_columns=splice_columns,
                restored_columns=restored_columns,
            )
        with replacing(report_path) as out:
            out.write(report)
    except ExportError as exc:
        _remove_quietly(csv_path, report_path)
        raise ExportError(f"{sam_path}: {exc}") from None
    except OSError:
        _remove_quietly(csv_path, report_path)
        raise
    return rows


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="python -m l3rseq.export_csv",
        description="Step 10 for one sample: corrected SAM to CSV and quality report.",
    )
    parser.add_argument("--sam", required=True, type=Path, help="<sample>_corrected.sam (step 09)")
    parser.add_argument("--csv", required=True, type=Path, help="CSV file to write")
    parser.add_argument("--report", required=True, type=Path, help="Quality report to write")
    parser.add_argument("--label", required=True, help="Sample name for the report title")
    parser.add_argument(
        "--secondary-count",
        action="store_true",
        help="The run writes SC tags (count_pattern is set): a CSV without rows gets the "
        "secondary_editing_count column too. With rows, the first read decides.",
    )
    parser.add_argument(
        "--splice-columns",
        action="store_true",
        help="The run writes SJ, SI and IR tags (introns are given): a CSV without rows gets "
        "the three splice columns too. With rows, the first read decides.",
    )
    parser.add_argument(
        "--restored-columns",
        action="store_true",
        help="The run writes r5 and r3 tags (restore_clipped_ends is on): a CSV without rows "
        "gets the two restored_* columns too. With rows, the first read decides.",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """Command line entry. Returns 0, or 1 after an error message on stderr."""
    args = _build_parser().parse_args(argv)
    try:
        export_sample(
            args.sam,
            args.csv,
            args.report,
            args.label,
            secondary_count=args.secondary_count,
            splice_columns=args.splice_columns,
            restored_columns=args.restored_columns,
        )
    except (ExportError, OSError) as exc:
        print(f"[l3rseq.export_csv] ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
