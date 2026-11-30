#!/usr/bin/env python3
"""
Generate the mapped-SAM fixtures for the `L3Rseq discover-introns` tests.

Writes tests/data/discover_introns/07_map/bcD/<sample>/<sample>_mapped_only.sam
for three samples:

  mixed        one clear intron (300-500, as N and as D, with small scatter),
               one with few reads (900-1020), one with scattered boundaries
               (from 1300), plus reads without or with short deletions
  no_clusters  reads, none with a large deletion
  no_reads     header only

The expected outputs in tests/data/discover_introns/expected_v1.2.3/ are NOT
made here. They were written by v1.2.3 (Python text inside
scripts/discover_introns.sh) and are what
tests/python/test_discover_introns.py holds the Python module to. To make
them again after changing this generator:

    KEEP=1 bash tests/benchmarks/diff_discover_introns.sh tests/data/discover_introns
    # then copy <work folder>/1/<setting>/old/out/* to expected_v1.2.3/<setting>/

No random numbers: the content is the same on every run and Python version.
"""

import os

TESTS_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = os.path.join(TESTS_DIR, "data", "discover_introns", "07_map", "bcD")

# Two @SQ lines: the report and the BED file name the last one.
HEADER = (
    "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chrOther\tLN:500\n@SQ\tSN:chrT\tLN:2000\n"
    "@PG\tID:minimap2\n"
)


def read(name, pos, cigar):
    """One mapped read; POS is 1-based as in SAM."""
    return "\t".join([name, "0", "chrT", str(pos), "60", cigar, "*", "0", "0", "*", "*"]) + "\n"


def mixed():
    lines = [HEADER]
    # 40 reads: intron 300-500 as N (reference positions 0-based: POS 201 + 100M -> 300)
    for i in range(40):
        lines.append(read(f"n{i:02d}", 201, "100M200N150M"))
    # 10 reads: the same intron as D, boundaries off by up to 3, after a soft clip,
    # an insertion and an =/X stretch (only M, =, X, D and N move along the reference)
    for i in range(10):
        shift = i % 4 - 1                       # -1 .. 2
        lines.append(read(f"d{i:02d}", 151, f"5S50M3I{80 + shift}={20}X{200 - shift}D100M2H"))
    # 4 reads: 120-base deletion at 900-1020 (4% of the reads)
    for i in range(4):
        lines.append(read(f"f{i:02d}", 801, "100M120D80M"))
    # 12 reads: 100-base deletions whose start moves by 9 from read to read
    for i in range(12):
        lines.append(read(f"s{i:02d}", 1201, f"{100 + 9 * i}M100D{60}M"))
    # 6 reads with short deletions only, 28 reads without any
    for i in range(6):
        lines.append(read(f"t{i:02d}", 101, "100M30D50M10D40M"))
    for i in range(28):
        lines.append(read(f"m{i:02d}", 1 + 7 * i, "400M"))
    # a line that is not a read (fewer than six fields) is not counted
    lines.append("stub\t0\tchrT\n")
    return "".join(lines)


def no_clusters():
    return HEADER + "".join(read(f"m{i:02d}", 10 + i, "300M2I100M20D50M") for i in range(15))


def main():
    samples = {"mixed": mixed(), "no_clusters": no_clusters(), "no_reads": HEADER}
    for name, text in samples.items():
        sample_dir = os.path.join(OUT_DIR, name)
        os.makedirs(sample_dir, exist_ok=True)
        path = os.path.join(sample_dir, f"{name}_mapped_only.sam")
        with open(path, "w", newline="\n") as handle:
            handle.write(text)
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
