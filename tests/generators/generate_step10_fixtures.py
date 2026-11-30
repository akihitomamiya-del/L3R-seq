#!/usr/bin/env python3
"""
Generate the corrected-SAM fixtures for the step 10 tests.

Writes tests/data/step10/09_correct/bc10/<sample>/<sample>_corrected.sam for
three samples. The files are what step 09 writes (eleven SAM columns, then the
tags 3E RC RS TL DS EC [SC] NC mL VR [SJ SI IR]), with the cases step 10 has
to handle: a missing DS tag (reads that end beyond position ~214,748),
insertions and deletions, the optional SC and splice tags, many splice
patterns with equal counts, and a file without reads.

The expected outputs in tests/data/step10/expected_v1.2.3/ are NOT made here.
They were written by step 10 of v1.2.3 (awk + Python text in
scripts/10_export_csv.sh) and are what tests/python/test_export_csv.py holds
the Python module to. To make them again after changing this generator:

    KEEP=1 bash tests/benchmarks/diff_step10.sh tests/data/step10
    # then copy <work folder>/out/*/old/10_csv/* to expected_v1.2.3/

No random numbers: the content is the same on every run and Python version.
"""

import os

TESTS_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = os.path.join(TESTS_DIR, "data", "step10", "09_correct", "bc10")

HEADER = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chrT\tLN:400000\n@PG\tID:l3rseq\n"
BASES = "ACGT"
SUBSTITUTIONS = ["CT", "AG", "GA", "TC", "CA", "GT", "TA"]


def read(name, pos, cigar, seq_len, terminus, clip, *, ds=True, ec=0, sc=None, nc=0,
         matched=0, vr="", sj=None):
    """One corrected-SAM line with the step-09 tags in their fixed order."""
    seq = "".join(BASES[(pos + i) % 4] for i in range(seq_len))
    clip_seq = "A" * clip
    fields = [
        name, "0", "chrT", str(pos), "60", cigar, "*", "0", "0", seq, "I" * seq_len,
        f"3E:i:{terminus}", f"RC:i:{clip}", f"RS:Z:{clip_seq}", "TL:i:0",
    ]
    if ds:
        fields.append(f"DS:i:{terminus * 10000 + clip}")
    fields.append(f"EC:i:{ec}")
    if sc is not None:
        fields.append(f"SC:i:{sc}")
    fields += [f"NC:i:{nc}", f"mL:i:{matched}", f"VR:Z:{vr}"]
    if sj is not None:
        fields += [f"SJ:Z:{sj}", f"SI:i:{sj.count('S')}", f"IR:i:{sj.count('R')}"]
    return "\t".join(fields) + "\n"


def variants(i, n_edit, n_noise):
    """VR string: n_edit C>T sites, then n_noise other substitutions."""
    items = [f"{60 + 37 * k + i}CT" for k in range(n_edit)]
    items += [f"{500 + 11 * k + i}{SUBSTITUTIONS[1 + (i + k) % 6]}" for k in range(n_noise)]
    return "".join(item + ";" for item in items)


def plain():
    """No SC, no splice tags; indels; two reads without DS."""
    lines = [HEADER]
    cigars = ["60M", "30M2I28M", "20M3D40M", "10M1I20M1D30M", "58M2S", "25M1I10M1I24M"]
    for i in range(12):
        cigar = cigars[i % len(cigars)]
        far = i in (4, 9)                       # ends beyond ~214,748: DS left out
        terminus = (250000 if far else 700) + 3 * i
        n_edit, n_noise = i % 4, (i % 3 == 0) + (i == 7)
        lines.append(read(
            f"plain_{i:02d};ubs={3 + i}", 100 + i, cigar, 60, terminus, i % 3,
            ds=not far, ec=n_edit, nc=n_noise, matched=60, vr=variants(i, n_edit, n_noise),
        ))
    return "".join(lines)


def sc_sj():
    """SC and splice tags (3 introns); 13 patterns, several with equal counts."""
    patterns = ["SSS", "RRR", "SRS", "SSR", "RSS", "S--", "-S-", "--S", "R--", "-R-",
                "SR-", "RS-", "---"]
    lines = [HEADER]
    for i in range(48):
        pattern = patterns[0] if i % 5 == 0 else patterns[i % len(patterns)]
        far = i % 16 == 15
        terminus = (230000 if far else 900) + i
        n_edit, n_noise = (i * 7) % 5, i % 2
        lines.append(read(
            f"sj_{i:02d};ubs={2 + i % 9}", 40 + i, "100M150N80M90N60M", 240, terminus, i % 2,
            ds=not far, ec=n_edit, sc=i % 4, nc=n_noise, matched=480,
            vr=variants(i, n_edit, n_noise), sj=pattern,
        ))
    return "".join(lines)


def main():
    samples = {"plain": plain(), "sc_sj": sc_sj(), "no_reads": HEADER}
    for name, text in samples.items():
        sample_dir = os.path.join(OUT_DIR, name)
        os.makedirs(sample_dir, exist_ok=True)
        path = os.path.join(sample_dir, f"{name}_corrected.sam")
        with open(path, "w", newline="\n") as handle:
            handle.write(text)
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
