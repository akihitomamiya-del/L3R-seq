"""L3Rseq step 11 gene counting — pysam-backed port of scripts/11_count.sh.

Counts UMI-consensus molecules per gene region from mapped BAMs, discovers
splice isoforms from CIGAR N operations, and delegates aggregation (isoform
discovery + housekeeping normalization) to the existing awk helpers in
``scripts/11_count.sh``.

Architecture (mirrors ``tail_correct.py``):

- :func:`compute_region_overlap` and :func:`extract_splice_pattern` are
  pure functions operating on CIGAR tuples + integer coordinates.  No
  pysam, no I/O — fully unit-testable.
- :func:`count_gene_reads` is the pysam wrapper: fetches reads in a
  region, walks each CIGAR, accumulates counts and patterns.
- :func:`count_directory` is the orchestrator iterating samples × genes.
- :func:`main` is the CLI entry (``python -m l3rseq.count``).
"""

from __future__ import annotations

import argparse
import logging
import subprocess
import sys
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

import pysam

from l3rseq import records

_LOG = logging.getLogger("l3rseq.count")

# ---------------------------------------------------------------------------
# Region data
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Region:
    """A single gene region from a regions TSV file."""

    name: str
    chrom: str
    start: int  # 1-based inclusive
    end: int    # 1-based inclusive

    @property
    def length(self) -> int:
        return self.end - self.start + 1


def load_regions(path: Path) -> list[Region]:
    """Load regions TSV (gene, chr, start, end, [strand, source]).

    Skips comment lines (``#...``), the ``gene`` header variant, and blank
    lines — mirroring ``scripts/11_count.sh:131-139``.
    """
    regions: list[Region] = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if parts[0] == "gene":
                continue  # non-# header variant
            if len(parts) < 4:
                continue
            regions.append(Region(
                name=parts[0],
                chrom=parts[1],
                start=int(parts[2]),
                end=int(parts[3]),
            ))
    return regions


# ---------------------------------------------------------------------------
# Pure CIGAR overlap + splice extraction (no pysam imports needed)
# ---------------------------------------------------------------------------

# CIGAR ops as (length, op_char) tuples — the same representation pysam
# uses when you iterate ``read.cigartuples`` (but with char, not int code).
# We accept ``list[tuple[int, str]]`` for pure-function testability and
# convert from pysam's ``(op_code, length)`` tuples at the call site.

# CIGAR op characters that consume reference positions.
_REF_CONSUMING = frozenset("MDN=X")
# Subset that also counts toward gene-region overlap (N does NOT).
_OVERLAP_OPS = frozenset("MD=X")


def compute_region_overlap(
    cigar_ops: list[tuple[int, str]],
    aln_start: int,
    region_start: int,
    region_end: int,
) -> int:
    """Compute bases of *cigar_ops* that overlap [region_start, region_end].

    Mirrors the awk CIGAR walk in ``scripts/11_count.sh:55-71``:
    - M, D, =, X advance ``rpos`` and contribute to overlap.
    - N advances ``rpos`` but contributes **zero** overlap (intron skip).
    - I, S, H, P do not move on the reference.

    All coordinates are 1-based inclusive (matching SAM POS convention).
    """
    overlap = 0
    rpos = aln_start
    for length, op in cigar_ops:
        if op in _OVERLAP_OPS:
            # Block covers rpos .. rpos + length - 1 on the reference.
            ov_s = max(rpos, region_start)
            ov_e = min(rpos + length - 1, region_end)
            if ov_e >= ov_s:
                overlap += ov_e - ov_s + 1
            rpos += length
        elif op == "N":
            rpos += length
        # I, S, H, P: no reference movement
    return overlap


def extract_splice_pattern(
    cigar_ops: list[tuple[int, str]],
    aln_start: int,
) -> str:
    """Extract splice (N-op) pattern from CIGAR.

    Returns ``"none"`` if no N operations, or a comma-separated string of
    ``"<rpos>:<N_len>"`` entries — mirroring ``scripts/11_count.sh:76-82``.
    """
    parts: list[str] = []
    rpos = aln_start
    for length, op in cigar_ops:
        if op == "N":
            parts.append(f"{rpos}:{length}")
        if op in _REF_CONSUMING:
            rpos += length
    return ",".join(parts) if parts else "none"


# ---------------------------------------------------------------------------
# pysam helpers — convert CIGAR tuple format
# ---------------------------------------------------------------------------

# pysam uses (op_code, length); we use (length, op_char).
_PYSAM_OP_TO_CHAR = "MIDNSHP=X"


def _pysam_cigar_to_ops(cigartuples: list[tuple[int, int]]) -> list[tuple[int, str]]:
    """Convert pysam's ``(op_code, length)`` tuples to ``(length, op_char)``."""
    return [(length, _PYSAM_OP_TO_CHAR[op]) for op, length in cigartuples]


# ---------------------------------------------------------------------------
# Per-gene counting (pysam wrapper)
# ---------------------------------------------------------------------------

class CountInputError(Exception):
    """A BAM file or the regions file cannot give a meaningful count."""


@dataclass
class GeneCountResult:
    """Result of counting reads for a single gene region in one sample.

    ``chrom_missing`` is True when the region's sequence name is not in the
    BAM header: the count is then 0 because nothing could be looked up, not
    because no read was there.
    """

    total: int = 0
    patterns: Counter[str] = field(default_factory=Counter)
    chrom_missing: bool = False


def count_gene_reads(
    bam_path: str | Path,
    region: Region,
    min_frac: float,
    min_mapq: int,
) -> GeneCountResult:
    """Count primary alignments overlapping *region* by >= *min_frac*.

    Mirrors ``scripts/11_count.sh:22-91`` (count_gene_reads bash function),
    except for errors: until v1.2.2 an unreadable BAM, a BAM without index
    and a sequence name that is not in the BAM all gave a count of 0, like
    a gene without reads. Now only the last one does (``chrom_missing`` is
    set, and :func:`count_directory` reports it); the others raise
    :class:`CountInputError`.
    """
    result = GeneCountResult()
    try:
        with pysam.AlignmentFile(str(bam_path), "rb") as bam:
            if region.chrom not in bam.references:
                result.chrom_missing = True
                return result
            if not bam.has_index():
                raise CountInputError(
                    f"{bam_path} has no index (.bai); run `samtools index` on "
                    "it or re-run the step that wrote it"
                )
            for read in bam.fetch(region.chrom, region.start - 1, region.end):
                # Exclude unmapped, secondary, supplementary (matches -F 0x904)
                if read.is_unmapped or read.is_secondary or read.is_supplementary:
                    continue
                if read.mapping_quality < min_mapq:
                    continue
                if read.cigartuples is None:
                    continue

                ops = _pysam_cigar_to_ops(read.cigartuples)
                aln_start = read.reference_start + 1  # pysam is 0-based

                overlap = compute_region_overlap(
                    ops, aln_start, region.start, region.end,
                )
                frac = overlap / region.length
                if frac >= min_frac:
                    pattern = extract_splice_pattern(ops, aln_start)
                    result.patterns[pattern] += 1
                    result.total += 1
    except (ValueError, OSError) as exc:
        raise CountInputError(f"cannot read {bam_path}: {exc}") from exc
    return result


# ---------------------------------------------------------------------------
# Coverage generation (pysam.depth wrapper)
# ---------------------------------------------------------------------------

def generate_coverage(
    bam_path: str | Path,
    region: Region,
    outfile: Path,
    min_mapq: int = 0,
    chrom_missing: bool = False,
) -> None:
    """Write per-base depth for *region* to *outfile*.

    Mirrors ``scripts/11_count.sh:96-105`` (generate_coverage).
    Uses ``pysam.depth()`` which produces the same 3-column TSV as
    ``samtools depth -a -r ...``.

    *min_mapq* > 0 adds ``-Q``, so that the coverage shows the reads that
    ``--min-mapq`` lets into the counts (until v1.2.2 it showed all reads).
    With *chrom_missing* (the region's sequence is not in the BAM) the file
    is written empty; any other samtools error raises
    :class:`CountInputError` (it used to give an empty file as well).
    """
    if chrom_missing:
        outfile.write_text("")
        return
    region_str = f"{region.chrom}:{region.start}-{region.end}"
    depth_args = ["-a", "-G", "0x900", "-r", region_str]
    if min_mapq > 0:
        depth_args += ["-Q", str(min_mapq)]
    try:
        raw = pysam.depth(*depth_args, str(bam_path))
    except pysam.SamtoolsError as exc:  # type: ignore[attr-defined]
        raise CountInputError(
            f"samtools depth failed for {bam_path} ({region_str}): {exc}"
        ) from exc
    depth_output: str = raw if isinstance(raw, str) else str(raw)
    outfile.write_text(depth_output)


# ---------------------------------------------------------------------------
# Orchestrator
# ---------------------------------------------------------------------------

def find_sample_bams(map_base: Path, bam_suffix: str) -> list[tuple[str, str, Path]]:
    """List ``(barcode, rpi, bam_path)`` under *map_base*, sorted.

    An incomplete sample invalidates the whole count table.
    """
    samples: list[tuple[str, str, Path]] = []
    for rpi_dir in records.sample_folders(map_base):
        bam_path = rpi_dir / f"{rpi_dir.name}_{bam_suffix}"
        if not bam_path.is_file():
            raise CountInputError(f"Missing sample BAM: {bam_path}")
        samples.append((rpi_dir.parent.name, rpi_dir.name, bam_path))
    return samples


def check_count_inputs(
    samples: list[tuple[str, str, Path]],
    regions: list[Region],
) -> None:
    """Check the BAMs against the regions before anything is written.

    Raises :class:`CountInputError` when a BAM cannot be read or has no
    index, or when no sequence name of the regions file is in any BAM (the
    usual cause: ``Chr1`` in the regions file, ``chr1`` in the reference;
    every count would be 0). Until v1.2.2 all of these gave a table of
    zeros. A sequence name that is missing from only some BAMs, or only
    some of the names, is a warning: those counts are 0 and those coverage
    files are empty.
    """
    region_chroms = sorted({r.chrom for r in regions})
    missing: Counter[str] = Counter()
    bam_chroms: set[str] = set()
    for _bname, _rpi, bam_path in samples:
        try:
            with pysam.AlignmentFile(str(bam_path), "rb") as bam:
                refs = set(bam.references)
                has_index = bam.has_index()
        except (ValueError, OSError) as exc:
            raise CountInputError(f"cannot read {bam_path}: {exc}") from exc
        if not has_index:
            raise CountInputError(
                f"{bam_path} has no index (.bai); run `samtools index` on it "
                "or re-run the step that wrote it"
            )
        bam_chroms |= refs
        missing.update(c for c in region_chroms if c not in refs)

    if samples and all(missing[c] == len(samples) for c in region_chroms):
        in_bams = ", ".join(sorted(bam_chroms)[:8]) + (
            ", ..." if len(bam_chroms) > 8 else ""
        )
        raise CountInputError(
            "none of the sequence names in the regions file "
            f"({', '.join(region_chroms[:8])}) is in the BAM files, which "
            f"have: {in_bams}. Every count would be 0; nothing was written. "
            "Use the names of the reference the reads were mapped to."
        )
    for chrom in sorted(missing):
        _LOG.warning(
            "sequence '%s' (%d region(s)) is not in %d of %d BAM file(s): "
            "those counts are 0 and the coverage files are empty",
            chrom, sum(1 for r in regions if r.chrom == chrom),
            missing[chrom], len(samples),
        )


def count_directory(
    map_dir: Path,
    output_dir: Path,
    regions: list[Region],
    min_frac: float,
    min_mapq: int,
    housekeeping: str,
    scripts_dir: Path | None = None,
    source: str = "auto",
    regions_file: Path | None = None,
) -> None:
    """Iterate all barcode/rpi samples and count gene reads.

    Mirrors ``scripts/11_count.sh:110-255`` (run_step_11). ``regions_file`` is where the regions
    come from, for the record.
    """
    count_dir = output_dir / "11_count"
    cov_dir = count_dir / "coverage"

    # BAM source: prefer 09_correct, fallback 07_map
    map_base: Path | None = None
    bam_suffix = "primary.sort.bam"
    if source in ("07_map", "09_correct"):
        map_base = map_dir / source
        if not map_base.is_dir():
            raise CountInputError(f"Requested count input does not exist: {map_base}")
        if source == "09_correct":
            bam_suffix = "corrected.sort.bam"
    elif (map_dir / "09_correct").is_dir():
        map_base = map_dir / "09_correct"
        bam_suffix = "corrected.sort.bam"
    elif (map_dir / "07_map").is_dir():
        map_base = map_dir / "07_map"
        _LOG.info("  NOTE: no 09_correct in %s: the alignments of step 7 are counted", map_dir)
    if map_base is None:
        _LOG.error("ERROR: No 09_correct or 07_map directory found in %s", map_dir)
        sys.exit(1)

    samples = find_sample_bams(map_base, bam_suffix)
    if not samples:
        raise CountInputError(f"No sample BAMs found in {map_base}")
    check_count_inputs(samples, regions)

    # The tables of an earlier run go first, also one of an option that is now off, or of a
    # region that is no longer asked for. Other files there are the user's.
    merged_file = count_dir / "gene_counts_all.tsv"
    tables = ["gene_counts_all.tsv", "isoform_discovery.tsv"]
    if housekeeping:
        tables.append("gene_counts_normalized.tsv")
    tables += [f"{b}_{s}_gene_counts.tsv" for b, s, _ in samples]
    tables += [f"coverage/{b}_{s}_{r.name}.depth.tsv" for b, s, _ in samples for r in regions]
    step = "09" if map_base.name == "09_correct" else "07"
    settings = {
        "regions": regions_file,
        "housekeeping": housekeeping,
        "min_frac": min_frac,
        "min_mapq": min_mapq,
    }
    if not records.begin("11", output_dir, {step: map_base}, settings, products=tables):
        return
    cov_dir.mkdir(exist_ok=True)

    with records.replacing(merged_file) as merged_fh:
        merged_fh.write("gene\tsample\ttotal_count\tsplice_pattern\tpattern_count\n")

        for bname, rpi_name, bam_path in samples:
            sample_id = f"{bname}/{rpi_name}"
            _LOG.info("  Counting %s ...", sample_id)

            # Per-sample output
            sample_file = count_dir / f"{bname}_{rpi_name}_gene_counts.tsv"
            with open(sample_file, "w") as sfh:
                sfh.write("#gene\tchr\tstart\tend\ttotal_count\tsplice_patterns\n")

                for region in regions:
                    result = count_gene_reads(
                        bam_path, region, min_frac, min_mapq,
                    )

                    # Merged file — per-pattern rows
                    if result.total > 0:
                        for pattern, pcount in result.patterns.items():
                            merged_fh.write(
                                f"{region.name}\t{sample_id}\t"
                                f"{result.total}\t{pattern}\t{pcount}\n"
                            )
                    else:
                        merged_fh.write(
                            f"{region.name}\t{sample_id}\t0\tnone\t0\n"
                        )

                    # Per-sample file — one row per gene
                    patterns_str = ",".join(
                        f"{p}:{c}" for p, c in result.patterns.items()
                    ) if result.patterns else "none:0"
                    sfh.write(
                        f"{region.name}\t{region.chrom}\t{region.start}\t"
                        f"{region.end}\t{result.total}\t{patterns_str}\n"
                    )

                    # Coverage
                    generate_coverage(
                        bam_path, region,
                        cov_dir / f"{bname}_{rpi_name}_{region.name}.depth.tsv",
                        min_mapq=min_mapq,
                        chrom_missing=result.chrom_missing,
                    )

    _LOG.info("  Counted %d sample(s) x %d gene(s)", len(samples), len(regions))

    # --- Aggregation helpers (delegated to bash awk functions) ---
    if scripts_dir is None:
        scripts_dir = Path(__file__).resolve().parent.parent.parent / "scripts"

    iso_file = count_dir / "isoform_discovery.tsv"
    _run_bash_helper(
        scripts_dir, "_generate_isoform_discovery",
        str(merged_file), str(iso_file),
    )

    if housekeeping:
        norm_file = count_dir / "gene_counts_normalized.tsv"
        _run_bash_helper(
            scripts_dir, "_normalize_counts",
            str(merged_file), housekeeping, str(norm_file),
        )

    records.finish("11", output_dir, "all")


def _run_bash_helper(
    scripts_dir: Path,
    func_name: str,
    *args: str,
) -> None:
    """Shell out to a bash function in scripts/11_count.sh."""
    # Stub _summary_append + source lib.sh prerequisites. The words are given as arguments:
    # bash reads a path with a quote or a $ in it as it is.
    cmd = (
        "_summary_append() { :; }; "
        'source "$1/lib.sh" 2>/dev/null || true; source "$1/11_count.sh" && "${@:2}"'
    )
    subprocess.run(["bash", "-c", cmd, "bash", str(scripts_dir), func_name, *args], check=True)


# ---------------------------------------------------------------------------
# CLI entry point
# ---------------------------------------------------------------------------

def main() -> int:
    """CLI for ``python -m l3rseq.count``."""
    parser = argparse.ArgumentParser(
        prog="python -m l3rseq.count",
        description="Step 11 gene counting — pysam-backed port of scripts/11_count.sh",
    )
    parser.add_argument("--input", required=True, dest="input_dir",
                        help="Input dir (parent of 09_correct/ or 07_map/)")
    parser.add_argument("--source", choices=("auto", "07_map", "09_correct"), default="auto",
                        help="Select the input step explicitly for workflow runs")
    parser.add_argument("--outdir", required=True,
                        help="Output dir (11_count/ created inside)")
    parser.add_argument("--regions", required=True,
                        help="Regions TSV file (from L3Rseq regions)")
    parser.add_argument("--min-frac", type=float, default=0.95,
                        help="Min fractional overlap to count a read (default: 0.95)")
    parser.add_argument("--min-mapq", type=int, default=0,
                        help="Min mapping quality (default: 0)")
    parser.add_argument("--housekeeping", default="",
                        help="Comma-separated housekeeping gene names for normalization")
    parser.add_argument("--scripts-dir", default=None,
                        help="Path to scripts/ dir (for bash aggregation helpers)")
    parser.add_argument("-v", "--verbose", action="store_true",
                        help="Enable DEBUG logging")

    args = parser.parse_args()

    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="[%(name)s] %(message)s",
    )

    regions = load_regions(Path(args.regions))
    if not regions:
        _LOG.error("ERROR: No regions found in %s", args.regions)
        return 1

    _LOG.info("[Step 11py] Gene counting (python orchestrator)")
    _LOG.info("  Loaded %d gene region(s)", len(regions))

    scripts_path = Path(args.scripts_dir) if args.scripts_dir else None

    try:
        count_directory(
            map_dir=Path(args.input_dir),
            output_dir=Path(args.outdir),
            regions=regions,
            min_frac=args.min_frac,
            min_mapq=args.min_mapq,
            housekeeping=args.housekeeping,
            scripts_dir=scripts_path,
            source=args.source,
            regions_file=Path(args.regions),
        )
    except (CountInputError, records.RecordError) as exc:
        _LOG.error("ERROR: %s", exc)
        return 1

    _LOG.info("[Step 11py] Done. Output in %s/11_count", args.outdir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
