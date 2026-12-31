"""Step 05: do the bins fit the table of step 04, and has every bin its result?

Usage: consensus_manifest.py check <bins>            before the work
       consensus_manifest.py finish <bins> <folder>  prints the numbers of bins and of sequences
"""

from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

#: The name of a bin goes into the name of its sequence, ``<bin>;ubs=<reads>``.
BIN_NAME = re.compile(r"umi[A-Za-z0-9_.+:=#~-]*bins[.]fastq")


def inputs(root: Path) -> dict[str, int]:
    """Count reads independently from the polishing driver, failing on unreadable bins."""
    bins: dict[str, int] = {}
    for path in root.iterdir():
        if path.is_dir():
            if path.is_symlink():
                raise ValueError(f"linked subdirectory in bin tree: {path}")
            group = inputs(path)
        elif path.name.endswith("bins.fastq"):
            if not BIN_NAME.fullmatch(path.name):
                raise ValueError(f"unexpected bin filename: {path}")
            lines = 0
            newline = False
            with path.open("rb") as stream:
                for block in iter(lambda: stream.read(1024 * 1024), b""):
                    lines += block.count(b"\n")
                    newline = block.endswith(b"\n")
            if lines and not newline:
                lines += 1
            if not lines or lines % 4:
                raise ValueError(f"empty or incomplete FASTQ: {path}")
            group = {path.stem: lines // 4}
        else:
            continue
        if bins.keys() & group.keys():
            raise ValueError(f"duplicate bin names under {root}")
        bins.update(group)
    return bins


def kept_sizes(root: Path) -> dict[str, int] | None:
    """The step 04 size table is optional for UMIC-seq and external bins."""
    path = root.parent / "read_binning" / "umi_bin_size_dist.tsv"
    if not path.exists() and not path.is_symlink():
        return None
    kept = {}
    seen = set()
    with path.open(encoding="ascii") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        if rows.fieldnames != ["bin_name", "reads", "status"]:
            raise ValueError(f"invalid step 04 bin table: {path}")
        for row in rows:
            name, size = row["bin_name"], int(row["reads"])
            if not name or name in seen or size < 1 or row["status"] not in ("kept", "small"):
                raise ValueError(f"invalid bin row in {path}: {row}")
            seen.add(name)
            if row["status"] == "kept":
                kept[name] = size
    return kept


def check(root: Path) -> None:
    """Every bin of the table is there with its reads, and no other."""
    sizes, kept = inputs(root), kept_sizes(root)
    if kept is not None and kept != sizes:
        raise ValueError(f"the bins in {root} are not those in the table of step 04")


def validate(out: Path, sizes: dict[str, int]) -> int:
    """Every bin must appear exactly once across FASTA and no-consensus rows."""
    files = list(out.glob("consensus_*.fa"))
    if len(files) != 1:
        raise ValueError(f"expected one consensus FASTA in {out}")
    left = sizes.copy()

    def consume(name: str, size: str) -> None:
        if left.pop(name, None) != int(size):
            raise ValueError(f"unexpected, duplicate or wrong-sized result for {name}")

    with files[0].open(encoding="ascii") as stream:
        for line in stream:
            sequence = next(stream, "").strip()
            if not line.startswith(">") or not sequence.isalpha():
                raise ValueError(f"missing header or sequence in {files[0]}")
            name, size = line[1:].strip().split(";ubs=")
            consume(name, size)
    count = len(sizes) - len(left)
    missing = out / "bins_no_consensus.tsv"
    if missing.exists():
        with missing.open(encoding="ascii") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                if not row["reason"] or not row["rounds_last_attempt"]:
                    raise ValueError(f"incomplete row in {missing}")
                consume(row["bin"], row["reads"])
    if left:
        raise ValueError(f"{len(left)} unexplained missing bin(s), first {next(iter(left))}")
    return count


if __name__ == "__main__":
    try:
        mode, bins = sys.argv[1], Path(sys.argv[2])
        if mode == "check":
            check(bins)
        else:
            table = kept_sizes(bins)
            expected = inputs(bins) if table is None else table
            print(len(expected), validate(Path(sys.argv[3]), expected))
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as exc:
        print(f"[Step 05] ERROR: Cannot verify sample: {exc}", file=sys.stderr)
        sys.exit(1)
