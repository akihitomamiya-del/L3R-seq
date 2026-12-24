#!/usr/bin/env python3
"""Write one UMI bin of made-up reads of a molecule with a long poly(A) tail.

    python3 generate_polya_bin.py <out.fastq> [reads] [tail length] [body length]

Used by tests/run_tests.sh for step 05: with a single-base run of about 69
bases or more in the seed read, minimap2 pairs every position of the run with
every other unless "-f 50" is given (see `consensus_preset` in config.yaml).

Every read is the molecule (random body, then the tail) with a few random
errors: 0.3% substitutions, 0.2% single-base insertions or deletions in the
body, and a tail that is up to two bases shorter or longer. The numbers come
from a small generator written out here, so the file is the same with every
Python version.
"""

from __future__ import annotations

import sys

BASES = "ACGT"


class Lcg:
    """Numerical Recipes linear congruential generator (32 bit)."""

    def __init__(self, seed: int) -> None:
        self.state = seed & 0xFFFFFFFF

    def below(self, n: int) -> int:
        self.state = (1664525 * self.state + 1013904223) & 0xFFFFFFFF
        return (self.state >> 8) % n


def make_reads(n_reads: int, tail: int, body_len: int, seed: int = 20261224) -> list[str]:
    rng = Lcg(seed)
    body = "".join(BASES[rng.below(4)] for _ in range(body_len))
    reads = []
    for _ in range(n_reads):
        out = []
        for base in body:
            r = rng.below(1000)
            if r < 3:  # substitution
                out.append(BASES[(BASES.index(base) + 1 + rng.below(3)) % 4])
            elif r < 4:  # deletion
                continue
            elif r < 5:  # insertion
                out.append(base)
                out.append(BASES[rng.below(4)])
            else:
                out.append(base)
        reads.append("".join(out) + "A" * (tail - 2 + rng.below(5)))
    return reads


def main(argv: list[str]) -> int:
    if len(argv) < 2:
        print(__doc__, file=sys.stderr)
        return 2
    n_reads = int(argv[2]) if len(argv) > 2 else 30
    tail = int(argv[3]) if len(argv) > 3 else 150
    body_len = int(argv[4]) if len(argv) > 4 else 300
    with open(argv[1], "w") as out:
        for i, seq in enumerate(make_reads(n_reads, tail, body_len), 1):
            out.write(f"@polyA_{i}\n{seq}\n+\n{'I' * len(seq)}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
