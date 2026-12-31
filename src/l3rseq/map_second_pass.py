"""Step 07, second mapping pass: put the alignments of inserts that the first
pass left unmapped into the SAM file of the first pass.

The first pass (``minimap2 -ax <map_preset>``, by default ``lr:hq`` = 19-base
seeds, one in ten positions, at least three seeds on a chain) finds no
alignment for an insert whose intact stretches are shorter than the seeds:
short inserts, and inserts with many mismatches, which in a 4sU run are the
labelled ones (T read as C) and in every run the edited ones (the reference
is genomic). Step 07 therefore maps the unmapped inserts a second time with
shorter seeds and lower limits (``map_rescue``) and this module merges the
result:

* every record of a read that the first pass mapped is written as it is,
  byte for byte, in the same place;
* the unmapped record of a read that the second pass mapped is replaced by
  the records of the second pass (primary, then its supplementary and
  secondary records, in minimap2's order), each marked with the tag
  ``XP:i:2`` ("found in mapping pass 2");
* a read that neither pass mapped keeps its unmapped record;
* the ``@PG`` line of the second pass is added to the header as
  ``ID:minimap2.2`` with ``PP:minimap2``.

A table lists the reads of the second pass (one row per read, its primary
record): ``read, flag, pos, mapq, cigar, NM, AS``. Later steps do not need
it; it is there so that a user can tell these reads apart (step 09 replaces
all tags, so ``XP`` is only in the files of step 07).

Only the standard library is used: step 07 runs in the mapping environment.
The functions take and return lines; files are read and written in
:func:`main` only.
"""

from __future__ import annotations

import argparse
import sys
from collections.abc import Iterable, Iterator

#: Tag put on every record that comes from the second pass.
SECOND_PASS_TAG = "XP:i:2"

#: Header of the table of second-pass reads.
TABLE_HEADER = "read\tflag\tpos\tmapq\tcigar\tNM\tAS"

_UNMAPPED = 0x4
_NOT_PRIMARY = 0x900


def unmapped_fasta(sam_lines: Iterable[str]) -> Iterator[str]:
    """FASTA records (two lines each, no newline) of the unmapped reads.

    A read is taken when its record has flag 4 and a sequence. minimap2
    writes an insert of length 0 with an empty SEQ field; such a read cannot
    be mapped and is left out.
    """
    for line in sam_lines:
        if line.startswith("@"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 11 or not int(fields[1]) & _UNMAPPED:
            continue
        if fields[9] in ("", "*"):
            continue
        yield f">{fields[0]}"
        yield fields[9]


def _program_line(line: str) -> str:
    """``@PG`` line of the second pass, renamed so that both passes are listed."""
    fields = line.rstrip("\n").split("\t")
    out = []
    for field in fields:
        if field.startswith("ID:"):
            out.append(f"{field}.2")
            out.append(f"PP:{field[3:]}")
        else:
            out.append(field)
    return "\t".join(out)


def merge(
    first: Iterable[str], second: Iterable[str]
) -> tuple[list[str], list[str]]:
    """Merge the SAM lines of the two passes.

    Args:
        first: Lines of the first pass (all reads, in input order).
        second: Lines of the second pass (the unmapped reads of the first).

    Returns:
        ``(lines, table)``: the merged SAM lines (no newlines) and the rows
        of the table of second-pass reads (no header).
    """
    program = ""
    found: dict[str, list[str]] = {}
    for raw in second:
        line = raw.rstrip("\n")
        if not line:
            continue
        if line.startswith("@"):
            if line.startswith("@PG") and not program:
                program = _program_line(line)
            continue
        fields = line.split("\t")
        if int(fields[1]) & _UNMAPPED:
            continue
        found.setdefault(fields[0], []).append(f"{line}\t{SECOND_PASS_TAG}")

    lines: list[str] = []
    table: list[str] = []
    in_header = True
    for raw in first:
        line = raw.rstrip("\n")
        if not line:
            continue
        if line.startswith("@"):
            lines.append(line)
            continue
        if in_header:
            in_header = False
            if program and found:
                lines.append(program)
        fields = line.split("\t", 2)
        records = found.pop(fields[0], None) if int(fields[1]) & _UNMAPPED else None
        if records is None:
            lines.append(line)
            continue
        lines.extend(records)
        for record in records:
            rec = record.split("\t")
            if int(rec[1]) & _NOT_PRIMARY:
                continue
            tags = {t[:2]: t[5:] for t in rec[11:]}
            table.append(
                "\t".join(
                    (rec[0], rec[1], rec[3], rec[4], rec[5], tags.get("NM", ""), tags.get("AS", ""))
                )
            )
    if found:
        # a read of the second pass that is not an unmapped read of the first
        names = ", ".join(sorted(found)[:5])
        raise ValueError(
            f"{len(found)} read(s) of the second pass are not unmapped reads "
            f"of the first pass: {names}"
        )
    return lines, table


def check_primaries(fasta: Iterable[str], sam: Iterable[str]) -> None:
    """Require one primary SAM record per input ID, including unmapped and empty."""
    pending: set[str] = set()
    for line in fasta:
        if line.startswith(">"):
            words = line[1:].split()
            if not words or words[0] in pending:
                raise ValueError(f"empty or duplicate FASTA ID in {line.strip()!r}")
            pending.add(words[0])
        elif not pending and line.strip():
            raise ValueError("sequence data before the first FASTA header")
    for line in sam:
        if line.startswith("@"):
            continue
        fields = line.split("\t", 10)
        if len(fields) < 11:
            raise ValueError("truncated SAM record")
        if int(fields[1]) & _NOT_PRIMARY:
            continue
        if fields[0] not in pending:
            raise ValueError(f"unexpected or duplicate primary SAM record: {fields[0]}")
        pending.remove(fields[0])
        if "=" in fields[5] or "X" in fields[5]:
            raise ValueError("extended CIGAR is incompatible with end correction")
    if pending:
        raise ValueError(f"{len(pending)} missing primary SAM records, including {min(pending)}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python3 -m l3rseq.map_second_pass",
        description="Step 07: unmapped reads as FASTA, or merge of the two mapping passes",
    )
    sub = parser.add_subparsers(dest="command", required=True)
    p_fa = sub.add_parser("unmapped", help="write the unmapped reads of a SAM file as FASTA")
    p_fa.add_argument("--sam", required=True)
    p_fa.add_argument("--fasta", required=True)
    p_merge = sub.add_parser("merge", help="put the second-pass alignments into the first-pass SAM")
    p_merge.add_argument("--first", required=True)
    p_merge.add_argument("--second", required=True)
    p_merge.add_argument("--out", required=True)
    p_merge.add_argument("--table", required=True)
    check = sub.add_parser("check", help="reconcile primary SAM records with input IDs")
    check.add_argument("--sam", required=True)
    check.add_argument("--fasta", required=True)
    args = parser.parse_args(argv)

    if args.command == "check":
        with open(args.fasta) as fa, open(args.sam) as sam:
            check_primaries(fa, sam)
        return 0

    if args.command == "unmapped":
        with open(args.sam) as fin, open(args.fasta, "w") as fout:
            for line in unmapped_fasta(fin):
                fout.write(line + "\n")
        return 0

    with open(args.first) as f1, open(args.second) as f2:
        lines, table = merge(f1, f2)
    with open(args.out, "w") as fout:
        for line in lines:
            fout.write(line + "\n")
    with open(args.table, "w") as fout:
        fout.write(TABLE_HEADER + "\n")
        for row in table:
            fout.write(row + "\n")
    print(len(table))
    return 0


if __name__ == "__main__":
    sys.exit(main())
