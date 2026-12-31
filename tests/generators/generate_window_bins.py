#!/usr/bin/env python3
"""Synthetic UMI bins for the step-05 window test (deterministic).

umi1  1,200-nt molecule, 20 exact copies + 1 read with one more A in the AA at bases 500-501
umi2    800-nt molecule, same construction (reads <= 1000 nt: racon never trims)
umi3    900-nt molecule, 3 exact copies + 1 read with the extra A
umi6  the molecule of umi1, 2 exact copies + 1 read with the extra A
umi7  the molecule of umi1, 60 exact copies + 1 read with the extra A (deep bin of a long molecule)
umi4  20 exact copies of a 1,005-nt molecule that racon -w 500 cuts: it loses the last 7 bases
umi5  20 exact copies of a 1,329-nt molecule that loses its last 5 bases in one window without
      extended overlaps (both were picked for that from random ones)
umi8, umi9  60 copies of the molecules of umi4 and umi5
umi10 1,200-nt molecule with the motif C-A-A-G every 20 bases; 30 exact copies + one read per motif
      (55 reads) with one more A in it: wherever a window border falls on a multiple of 20, one read
      has a base too many there (deep bin of a long molecule)
umi11   800-nt molecule, same construction (30 copies + 35 reads): reads <= 1000 nt
umi12 the molecule of umi2, 20 exact copies + 3 reads that begin with one more copy of its first base
      (a read that begins one base early must not put that base in front of the consensus)
Expected consensus of every bin = the molecule itself (expected.fa).
usage: generate_window_bins.py <outdir>
"""
import os
import random
import sys


def randseq(rng, n):
    s = []
    while len(s) < n:
        c = rng.choice("ACGT")
        if len(s) >= 3 and s[-1] == s[-2] == s[-3] == c:
            continue
        s.append(c)
    return s


def molecule(rng, n, at=500):
    s = randseq(rng, n)
    s[at - 2], s[at - 1], s[at], s[at + 1] = "C", "A", "A", "G"
    return "".join(s)


def hotspots(rng, n):
    """Molecule with C-A-A-G at every multiple of 20 (the two A are bases p-1 and p), and the reads
    that each carry one more A at one of these places."""
    s = randseq(rng, n)
    places = list(range(100, n - 80, 20))
    for p in places:
        s[p - 2], s[p - 1], s[p], s[p + 1] = "C", "A", "A", "G"
    m = "".join(s)
    return m, [m[:p] + "A" + m[p:] for p in places]


def main():
    out = sys.argv[1]
    rng = random.Random(5)
    m1 = molecule(rng, 1200)
    m2 = molecule(rng, 800)
    m3 = molecule(rng, 900)
    m4 = "".join(randseq(random.Random(54), 1005))
    m5 = "".join(randseq(random.Random(8), 1329))
    extra = lambda m: m[:500] + "A" + m[500:]
    bins = {
        "umi1": (m1, [m1] * 20 + [extra(m1)]), "umi2": (m2, [m2] * 20 + [extra(m2)]),
        "umi3": (m3, [m3] * 3 + [extra(m3)]), "umi4": (m4, [m4] * 20),
        "umi5": (m5, [m5] * 20), "umi6": (m1, [m1] * 2 + [extra(m1)]),
        "umi7": (m1, [m1] * 60 + [extra(m1)]), "umi8": (m4, [m4] * 60),
        "umi9": (m5, [m5] * 60),
    }
    m10, r10 = hotspots(rng, 1200)
    m11, r11 = hotspots(rng, 800)
    bins["umi10"] = (m10, [m10] * 30 + r10)
    bins["umi11"] = (m11, [m11] * 30 + r11)
    bins["umi12"] = (m2, [m2] * 20 + [m2[0] + m2] * 3)
    os.makedirs(out + "/bins/0", exist_ok=True)
    with open(out + "/expected.fa", "w") as f:
        for k, (m, reads) in bins.items():
            with open(f"{out}/bins/0/{k}bins.fastq", "w") as o:
                for i, x in enumerate(reads):
                    o.write(f"@read{i}\n{x}\n+\n{'I' * len(x)}\n")
            f.write(f">{k}bins;ubs={len(reads)}\n{m}\n")


if __name__ == "__main__":
    main()
