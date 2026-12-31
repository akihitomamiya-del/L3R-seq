"""``L3Rseq flag-bins``: mark UMI bins that are copies or carry-over.

With ``--low-reads`` also bins with far fewer reads than is typical for
their length (see below).

Run after the pipeline (steps 04 and 09 must be there). Reads, for every
sample of a run folder,

* ``09_correct/<barcode>/<sample>/<sample>_corrected.sam``: one read per UMI
  bin with its 3' end, tail and mismatches, and
* ``04_umi/<barcode>/<sample>/umi_ref/umi_ref.fa``: the UMI sequence of every
  bin (longread-umi method),

and writes four tables to ``<outdir>/12_flags/``:

* ``bin_flags.tsv``: one row per mark (a bin can have both marks);
* ``bin_flags_summary.tsv``: one row per sample;
* ``carryover_check.tsv``: per barcode, how often bins that share a UMI
  across samples also share the 3' end, against shuffled partners. Read it
  before trusting the carry-over marks of a new kind of library.
* ``library_check.tsv``: per barcode, how the reads are spread over the
  molecules: reads per bin by 3' end (do long molecules get more reads?) and
  the share of the reads in bins with 100 reads or more.

Nothing else is written or changed: BAM, CSV and step-11 counts keep every
bin. To leave marked bins out of an analysis, join ``bin_flags.tsv`` by
barcode, sample and read name.

``--low-reads`` (off by default) adds a third mark, ``low_reads``: a bin with
fewer than 1/8 of the reads that are typical for a molecule of its length in
its sample (typical: among the bins within 25 bases of its length, at least
61 bins). The tables then have further columns, at the end:
``bin_flags.tsv`` gets ``typical_reads`` (the typical number for the length of
the bin), ``bin_flags_summary.tsv`` gets ``low_reads``,
``low_reads_also_copy_or_carryover`` (how many of them the two other rules
prove), ``bins_with_any_mark``, ``typical_reads_most_common_length`` and
``low_reads_test``. The columns that were there before keep their meaning
(``bins_marked`` counts the bins with a copy or carry-over mark). Without the
option the tables are those of the versions before it existed.

The rules are in :mod:`l3rseq.bin_flags`. Only the standard library is used.
"""

from __future__ import annotations

import argparse
import logging
import math
import re
import sys
from collections import Counter, defaultdict
from collections.abc import Iterable, Sequence
from pathlib import Path

from l3rseq import records
from l3rseq.bin_flags import (
    COPY_READ_RATIO,
    END_TOLERANCE,
    LOW_READS_RATIO,
    LOW_READS_SPAN,
    LOW_READS_WINDOW,
    MAX_EXPECTED,
    MIN_POOL_BINS,
    READ_RATIO,
    Bin,
    Flag,
    LowReadsResult,
    carryover_check,
    find_carryover,
    find_copies,
    find_low_reads,
    find_umi_pairs,
    indel_signature,
    library_check,
)

_LOG = logging.getLogger("l3rseq.flag_bins")

#: Read name written by step 05 (longread-umi): ``umi<N>bins;ubs=<reads>``.
_READ_NAME = re.compile(r"^(umi\d+)bins;ubs=(\d+)")

FLAGS_HEADER = (
    "barcode",
    "sample",
    "read",
    "reads",
    "flag",
    "reference",
    "end3",
    "parent_barcode",
    "parent_sample",
    "parent_read",
    "parent_reads",
    "parent_end3",
    "expected_by_chance",
)
SUMMARY_HEADER = (
    "barcode",
    "sample",
    "bins",
    "bins_with_umi",
    "copy",
    "carryover",
    "bins_marked",
    "copy_test",
)
#: Further columns of the two tables with ``--low-reads``.
FLAGS_HEADER_LOW_READS = ("typical_reads",)
SUMMARY_HEADER_LOW_READS = (
    "low_reads",
    "low_reads_also_copy_or_carryover",
    "bins_with_any_mark",
    "typical_reads_most_common_length",
    "low_reads_test",
)
LIBRARY_HEADER = (
    "barcode",
    "reference",
    "most_common_end3",
    "end3_from_most_common",
    "bins",
    "reads",
    "pct_of_reads",
    "median_reads_per_bin",
    "bins_100_reads_or_more",
    "pct_of_reads_in_those",
)
CHECK_HEADER = (
    "barcode",
    "read_ratio",
    "pairs_same_umi",
    "same_3end",
    "same_3end_if_shuffled",
)


class FlagBinsError(Exception):
    """A problem with the input that stops the step."""


def parse_umi_fasta(lines: Iterable[str]) -> dict[str, str]:
    """``{bin name: UMI sequence}`` from ``umi_ref.fa`` (``>umi12;size=40``)."""
    out: dict[str, str] = {}
    name: str | None = None
    for raw in lines:
        line = raw.strip()
        if line.startswith(">"):
            name = line[1:].split(";")[0]
        elif name is not None and line:
            out[name] = line.upper()
            name = None
    return out


def parse_sam(
    lines: Iterable[str], barcode: str, sample: str, umis: dict[str, str]
) -> tuple[list[Bin], int]:
    """Bins of one step-09 SAM file.

    Secondary, supplementary and unmapped records are skipped, as are reads
    whose name does not carry the bin size. Returns the bins and the number
    of reads skipped for their name.
    """
    bins: list[Bin] = []
    unnamed = 0
    for raw in lines:
        if raw.startswith("@"):
            continue
        fields = raw.rstrip("\n").split("\t")
        if len(fields) < 11 or int(fields[1]) & 0x904:
            continue
        match = _READ_NAME.match(fields[0])
        if match is None or int(match.group(2)) < 1:
            unnamed += 1
            continue
        tags = {f[:2]: f[5:] for f in fields[11:]}
        if "3E" not in tags:
            continue
        end3 = int(tags["3E"])
        tail = int(tags.get("RC", "0"))
        pos = int(fields[3])
        bins.append(
            Bin(
                barcode=barcode,
                sample=sample,
                read=fields[0],
                reads=int(match.group(2)),
                umi=umis.get(match.group(1), ""),
                ref=fields[2],
                end3=end3,
                tail=tail,
                signature=(
                    fields[2],
                    end3,
                    tail,
                    tags.get("VR", ""),
                    indel_signature(fields[5], pos),
                ),
                length=0 if fields[9] == "*" else len(fields[9]),
            )
        )
    return bins, unnamed


def flag_rows(flags: Iterable[Flag]) -> list[str]:
    rows = []
    for f in flags:
        b, p = f.bin, f.parent
        rows.append(
            "\t".join(
                (
                    b.barcode,
                    b.sample,
                    b.read,
                    str(b.reads),
                    f.kind,
                    b.ref,
                    str(b.end3),
                    p.barcode,
                    p.sample,
                    p.read,
                    str(p.reads),
                    str(p.end3),
                    "" if f.expected is None else f"{f.expected:.4g}",
                )
            )
        )
    return rows


def _typical_text(low: LowReadsResult, b: Bin) -> str:
    """Typical reads for the length of ``b``; ``""`` if its sample was not tested."""
    value = low.typical.get((b.barcode, b.sample, b.ref), {}).get(b.length)
    return "" if value is None else f"{value:g}"


def flag_rows_low_reads(flags: Iterable[Flag], low: LowReadsResult) -> list[str]:
    """Rows of ``bin_flags.tsv`` with ``--low-reads``: all three marks.

    The rows of the two other marks get the typical read number of their bin
    as a further column; a ``low_reads`` row has no parent bin.
    """
    flag_list = list(flags)
    keyed: list[tuple[tuple[str, str, str, str], str]] = []
    for f, row in zip(flag_list, flag_rows(flag_list), strict=True):
        b = f.bin
        keyed.append(((b.barcode, b.sample, b.read, f.kind), row + "\t" + _typical_text(low, b)))
    for m in low.marks:
        b = m.bin
        row = "\t".join(
            (b.barcode, b.sample, b.read, str(b.reads), "low_reads", b.ref, str(b.end3))
            + ("",) * 6
            + (f"{m.typical:g}",)
        )
        keyed.append(((b.barcode, b.sample, b.read, "low_reads"), row))
    keyed.sort(key=lambda item: item[0])
    return [row for _, row in keyed]


def _summary_low_reads(
    low: LowReadsResult, bins: Sequence[Bin], key: tuple[str, str], marked_otherwise: set[str]
) -> tuple[str, str, str, str, str]:
    """The five further summary columns of one sample (see the module text).

    ``marked_otherwise``: read names of the bins with a copy or carry-over mark.
    """
    barcode, sample = key
    marks = {m.bin.read for m in low.marks if (m.bin.barcode, m.bin.sample) == key}
    refs = Counter(b.ref for b in bins if b.length > 0)
    typical = ""
    if refs:
        ref = min(refs, key=lambda r: (-refs[r], r))  # the reference with most bins
        lengths = Counter(b.length for b in bins if b.ref == ref and b.length > 0)
        common = min(lengths, key=lambda n: (-lengths[n], n))
        value = low.typical.get((barcode, sample, ref), {}).get(common)
        typical = "" if value is None else f"{value:g}"
    tested = sum(1 for bc, smp, _ in low.typical if (bc, smp) == key)
    skipped = {ref: why for (bc, smp, ref), why in low.not_tested.items() if (bc, smp) == key}
    if not refs:
        test = "not possible: no bin with a known length"
    elif not skipped:
        test = "done"
    elif tested:
        test = (
            f"done for {tested} of {tested + len(skipped)} references "
            "(too few bins for the others)"
        )
    else:
        # the reason for the reference with most bins
        test = "not possible: " + skipped[min(skipped, key=lambda r: (-refs[r], r))]
    return (
        str(len(marks)),
        str(len(marks & marked_otherwise)),
        str(len(marks | marked_otherwise)),
        typical,
        test,
    )


def _write(path: Path, header: Sequence[str], rows: Iterable[str]) -> None:
    with records.replacing(path) as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write(row + "\n")


def flag_run(
    *,
    input_dir: Path,
    output_dir: Path,
    max_expected: float = MAX_EXPECTED,
    min_pool_bins: int = MIN_POOL_BINS,
    copy_read_ratio: float = COPY_READ_RATIO,
    read_ratio: float = READ_RATIO,
    end_tolerance: int = END_TOLERANCE,
    low_reads: bool = False,
    low_reads_ratio: float = LOW_READS_RATIO,
    low_reads_window: int = LOW_READS_WINDOW,
    low_reads_span: int = LOW_READS_SPAN,
) -> tuple[int, int]:
    """Mark the bins of the run in ``input_dir``; tables go to ``output_dir/12_flags``.

    With ``low_reads`` the third mark is made as well and the two tables of
    marks get further columns (see the module text); without it they are
    written as before the mark existed.

    Returns ``(copies, carry-over bins)``.
    """
    correct_root = input_dir / "09_correct"
    if not correct_root.is_dir():
        raise FlagBinsError(f"{correct_root} not found: run step 09 first")

    out = output_dir / "12_flags"
    by_barcode: dict[str, dict[str, list[Bin]]] = defaultdict(dict)
    samples_without_umi: list[str] = []
    for barcode_dir in records.folders(correct_root):
        for sample_dir in records.folders(barcode_dir):
            sam = sample_dir / f"{sample_dir.name}_corrected.sam"
            if not sam.is_file():
                raise FlagBinsError(f"Missing corrected sample: {sam}")
            umi_fasta = (
                input_dir / "04_umi" / barcode_dir.name / sample_dir.name
                / "umi_ref" / "umi_ref.fa"
            )
            umis: dict[str, str] = {}
            if umi_fasta.is_file():
                with umi_fasta.open() as fh:
                    umis = parse_umi_fasta(fh)
            else:
                samples_without_umi.append(sample_dir.name)
            with sam.open() as fh:
                bins, unnamed = parse_sam(fh, barcode_dir.name, sample_dir.name, umis)
            if unnamed:
                _LOG.warning(
                    "    %s: %d read(s) skipped: name is not 'umi<N>bins;ubs=<reads>' "
                    "(written by the longread-umi method)",
                    sample_dir.name,
                    unnamed,
                )
            # Without its UMI a bin is left out of the search for carry-over.
            nameless = sum(not b.umi for b in bins) if umi_fasta.is_file() else 0
            if nameless:
                _LOG.warning(
                    "    %s: %s has no UMI for %d of the %d bins (cut short, or of another "
                    "run?): these bins are not searched for carry-over",
                    sample_dir.name, umi_fasta, nameless, len(bins),
                )
            by_barcode[barcode_dir.name][sample_dir.name] = bins
    n_samples = sum(len(s) for s in by_barcode.values())
    if n_samples == 0:
        raise FlagBinsError(f"no <sample>_corrected.sam under {correct_root}")
    if samples_without_umi:
        earlier = _carryover_marks(out / "bin_flags.tsv")
        _LOG.warning(
            "    WARNING: no 04_umi/<barcode>/<sample>/umi_ref/umi_ref.fa for %d of %d sample(s) "
            "(e.g. %s; were the folders deleted?): their bins are not tested for carry-over%s",
            len(samples_without_umi),
            n_samples,
            samples_without_umi[0],
            f". The earlier table, with {earlier} such mark(s), is replaced" if earlier else "",
        )

    copies: list[Flag] = []
    not_tested: dict[tuple[str, str], str] = {}
    for barcode, samples in by_barcode.items():
        flags, skipped = find_copies(
            samples,
            max_expected=max_expected,
            min_pool_bins=min_pool_bins,
            read_ratio=copy_read_ratio,
        )
        copies.extend(flags)
        not_tested.update({(barcode, s): why for s, why in skipped.items()})

    all_bins = [b for samples in by_barcode.values() for bins in samples.values() for b in bins]
    pairs = find_umi_pairs(all_bins, end_tolerance=end_tolerance)
    carryover = find_carryover(pairs, read_ratio=read_ratio)

    low: LowReadsResult | None = None
    if low_reads:
        low = find_low_reads(
            all_bins, ratio=low_reads_ratio, window=low_reads_window, span=low_reads_span
        )

    # Options without a key in config.yaml, when they are not the default ones.
    others = {
        "max_expected": (max_expected, MAX_EXPECTED),
        "min_pool_bins": (min_pool_bins, MIN_POOL_BINS),
        "copy_read_ratio": (copy_read_ratio, COPY_READ_RATIO),
        "read_ratio": (read_ratio, READ_RATIO),
        "end_tolerance": (end_tolerance, END_TOLERANCE),
        "low_reads_ratio": (low_reads_ratio, LOW_READS_RATIO),
        "low_reads_window": (low_reads_window, LOW_READS_WINDOW),
    }
    settings = {
        "flag_low_reads": low_reads,
        "low_reads_span": low_reads_span,
        "flag_options": " ".join(f"{k}={v:g}" for k, (v, usual) in others.items() if v != usual),
    }
    sources = {"09": correct_root, "04": input_dir / "04_umi"}
    if not records.begin("12", output_dir, sources, settings):
        return len(copies), len(carryover)
    flags_all = sorted(
        copies + carryover, key=lambda f: (f.bin.barcode, f.bin.sample, f.bin.read, f.kind)
    )
    if low is None:
        _write(out / "bin_flags.tsv", FLAGS_HEADER, flag_rows(flags_all))
    else:
        _write(
            out / "bin_flags.tsv",
            FLAGS_HEADER + FLAGS_HEADER_LOW_READS,
            flag_rows_low_reads(flags_all, low),
        )

    n_copy: Counter[tuple[str, str]] = Counter((f.bin.barcode, f.bin.sample) for f in copies)
    n_carry: Counter[tuple[str, str]] = Counter(
        (f.bin.barcode, f.bin.sample) for f in carryover
    )
    # bins with a copy or carry-over mark
    marked: dict[tuple[str, str], set[str]] = defaultdict(set)
    for f in flags_all:
        marked[(f.bin.barcode, f.bin.sample)].add(f.bin.read)
    summary = []
    for barcode in sorted(by_barcode):
        for sample in sorted(by_barcode[barcode]):
            bins = by_barcode[barcode][sample]
            key = (barcode, sample)
            row: tuple[str, ...] = (
                barcode,
                sample,
                str(len(bins)),
                str(sum(1 for b in bins if b.umi)),
                str(n_copy[key]),
                str(n_carry[key]),
                str(len(marked[key])),
                "not possible: " + not_tested[key] if key in not_tested else "done",
            )
            if low is not None:
                row += _summary_low_reads(low, bins, key, marked[key])
            summary.append("\t".join(row))
    _write(
        out / "bin_flags_summary.tsv",
        SUMMARY_HEADER if low is None else SUMMARY_HEADER + SUMMARY_HEADER_LOW_READS,
        summary,
    )
    _write(
        out / "carryover_check.tsv",
        CHECK_HEADER,
        (
            f"{barcode}\t{label}\t{n}\t{same}\t{shuffled:.1f}"
            for barcode, label, n, same, shuffled in carryover_check(
                pairs, end_tolerance=end_tolerance
            )
        ),
    )

    _write(
        out / "library_check.tsv",
        LIBRARY_HEADER,
        (
            "\t".join(
                (
                    r.barcode,
                    r.ref,
                    str(r.most_common_end3),
                    r.end_class,
                    str(r.bins),
                    str(r.reads),
                    f"{100 * r.share_of_reads:.1f}",
                    f"{r.median_reads_per_bin:g}",
                    str(r.heavy_bins),
                    f"{100 * r.share_of_reads_in_heavy_bins:.1f}",
                )
            )
            for r in library_check(all_bins)
        ),
    )

    _LOG.info(
        "    %d sample(s), %d bins: %d marked as copy, %d as carry-over",
        n_samples,
        len(all_bins),
        len(copies),
        len(carryover),
    )
    if not_tested:
        _LOG.info(
            "    copy test not possible for %d sample(s) (column copy_test of "
            "bin_flags_summary.tsv gives the reason)",
            len(not_tested),
        )
    if low is not None:
        also = sum(
            1 for m in low.marks if m.bin.read in marked[(m.bin.barcode, m.bin.sample)]
        )
        _LOG.info(
            "    %d bins marked low_reads (fewer than 1/%g of the reads typical for their "
            "length); %d of them are also marked as copy or carry-over",
            len(low.marks),
            low_reads_ratio,
            also,
        )
        untested = {(bc, smp) for bc, smp, _ in low.not_tested} - {
            (bc, smp) for bc, smp, _ in low.typical
        }
        if untested:
            _LOG.info(
                "    low_reads test not possible for %d sample(s) (column low_reads_test "
                "of bin_flags_summary.tsv gives the reason)",
                len(untested),
            )
    records.finish("12", output_dir, "all")
    _LOG.info("    Tables in %s", out)
    return len(copies), len(carryover)


def _carryover_marks(table: Path) -> int:
    """The marks for carry-over in the table of an earlier run."""
    try:
        head, *rows = (line.split("\t") for line in table.read_text().splitlines())
        return sum(row[head.index("flag")] == "carryover" for row in rows)
    except (OSError, ValueError, IndexError):
        return 0


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="python -m l3rseq.flag_bins",
        description=(
            "Mark UMI bins that are copies of another bin of their sample or "
            "carried over from another sample. Marks only: no bin is removed."
        ),
    )
    parser.add_argument(
        "--input", required=True, type=Path,
        help="Run folder with 09_correct/ and 04_umi/",
    )
    parser.add_argument(
        "--outdir", type=Path, default=None,
        help="Folder in which 12_flags/ is written (default: the run folder)",
    )
    parser.add_argument(
        "--max-expected", type=float, default=MAX_EXPECTED,
        help="Copy: mark only if fewer further bins with the same content are "
        f"expected by chance (default: {MAX_EXPECTED})",
    )
    parser.add_argument(
        "--min-pool-bins", type=int, default=MIN_POOL_BINS,
        help="Copy: bins needed in the other samples of the barcode "
        f"(default: {MIN_POOL_BINS})",
    )
    parser.add_argument(
        "--copy-read-ratio", type=float, default=COPY_READ_RATIO,
        help="Copy: the parent has at least this many times the reads of all "
        f"other bins with its content together (default: {COPY_READ_RATIO:g})",
    )
    parser.add_argument(
        "--read-ratio", type=float, default=READ_RATIO,
        help="Carry-over: the bin with the same UMI in another sample has at "
        f"least this many times the reads (default: {READ_RATIO:g})",
    )
    parser.add_argument(
        "--end-tolerance", type=int, default=END_TOLERANCE,
        help=f"Carry-over: largest difference of the 3' ends (default: {END_TOLERANCE})",
    )
    parser.add_argument(
        "--low-reads", action="store_true",
        help="Also mark bins with far fewer reads than is typical for their length "
        "in their sample (mark low_reads; the tables get further columns)",
    )
    parser.add_argument(
        "--low-reads-ratio", type=float, default=LOW_READS_RATIO,
        help="Low reads: mark a bin with fewer than 1/RATIO of the typical reads "
        f"(default: {LOW_READS_RATIO:g})",
    )
    parser.add_argument(
        "--low-reads-span", type=int, default=LOW_READS_SPAN,
        help="Low reads: the typical read number for a length comes from the bins "
        f"within this many bases of it (default: {LOW_READS_SPAN}; 0 = the bins of "
        "the same length first, the neighbourhood of v1.2.10)",
    )
    parser.add_argument(
        "--low-reads-window", type=int, default=LOW_READS_WINDOW,
        help="Low reads: ... and from at least this many bins: where the span holds "
        f"fewer, the nearest further lengths are added (default: {LOW_READS_WINDOW})",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    if not (math.isfinite(args.low_reads_ratio) and args.low_reads_ratio > 1):
        parser.error("--low-reads-ratio must be a number above 1")
    if args.low_reads_window < 2:
        parser.error("--low-reads-window must be 2 or more")
    if args.low_reads_span < 0:
        parser.error("--low-reads-span must be 0 or more")
    logging.basicConfig(level=logging.INFO, format="[%(name)s] %(message)s")
    _LOG.info("[flag-bins] Copies and carry-over among the UMI bins of %s", args.input)
    try:
        flag_run(
            input_dir=args.input,
            output_dir=args.outdir if args.outdir is not None else args.input,
            max_expected=args.max_expected,
            min_pool_bins=args.min_pool_bins,
            copy_read_ratio=args.copy_read_ratio,
            read_ratio=args.read_ratio,
            end_tolerance=args.end_tolerance,
            low_reads=args.low_reads,
            low_reads_ratio=args.low_reads_ratio,
            low_reads_window=args.low_reads_window,
            low_reads_span=args.low_reads_span,
        )
    except (FlagBinsError, records.RecordError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
