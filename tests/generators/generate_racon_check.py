"""Data of tests/check_racon.sh: made-up reads and what racon has to make of them.

    generate_racon_check.py <original racon 1.5.0> <racon 1.5.0-bounded>

The cases of SEEDS consist of runs and short repeats, so that many alignments have the same
score, and a racon that chooses between them in another way writes other sequences. They were
picked for that: racons with a fault put in on purpose fail on them. The cases of LIMITS have
two equal reads and one with 64 or 65 extra or 128 or 129 missing bases: with the scores of
step 05 that is the most the bounded search takes, and one more. The original racon writes
expected.fa, the log of the other alignments.txt.
"""
import random
import subprocess
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data" / "racon"
FILES = "reads.fa", "overlaps.paf", "targets.fa"
R = random.Random()
SEEDS = 130, 184, 205, 690, 775, 828, 1265, 12854
LIMITS = 64, 65, -128, -129


def sequence(length, bases):
    s = ""
    while len(s) < length:
        s += R.choice([R.choice(bases), R.choice(bases) * R.randint(2, 9),
                       "".join(R.choices(bases, k=R.randint(2, 4))) * R.randint(2, 5)])
    return s[:length]


def copy(s, errors, bases):
    out = ""
    for base in s:
        kind = R.choice("swap extra lost".split()) if R.random() < errors else ""
        swap, more = R.choice(bases), R.choice(bases)
        out += {"": base, "swap": swap, "extra": base + more, "lost": ""}[kind]
    return out


def lines(name, target, reads):
    """The lines of one target in FILES; a read is (sequence, its start and end in the target)."""
    fasta = paf = ""
    for k, (s, start, end) in enumerate(reads):
        fasta += f">{name}r{k}\n{s}\n"
        paf += "\t".join(map(str, (f"{name}r{k}", len(s), 0, len(s), "+", name, len(target),
                                   start, end, end - start, end - start, 60))) + "\n"
    return fasta, paf, f">{name}\n{target}\n"


def case(seed):
    R.seed(seed)
    bases = R.choice(["AC", "ACG", "ACGT"])
    molecule = sequence(R.randint(12, 150), bases)
    target, reads = copy(molecule, 0.05, bases), []
    for _ in range(R.randint(4, 9)):
        start, end = 0, len(molecule)
        if R.random() < 0.2:  # covers a part of the target
            start, end = R.randint(0, end // 3), R.randint(2 * end // 3, end)
        read = copy(molecule[start:end], R.choice([0, 0.02, 0.08, 0.15]), bases)
        reads.append((read, start, min(end, len(target))))
    return lines(f"t{seed}", target, reads)


def limit(n):
    R.seed(1)
    s = "".join(R.choices("ACGT", k=330))
    changed = s[:100] + ("C" * n + s[100:] if n > 0 else s[100 - n:])
    return lines(f"limit{n}", s, [(r, 0, 330) for r in (s, s, changed)])


def polish(racon, match):  # the command of check_racon.sh
    options = ["-m", str(match), "-x", "-6", "-g", "-8", "-e", "1", "--no-trimming"]
    return subprocess.run([racon, *options, *FILES], cwd=DATA, capture_output=True, text=True,
                          check=True)


def main(original, bounded):
    cases = [*map(case, SEEDS), *map(limit, LIMITS)]
    for k, name in enumerate(FILES):
        (DATA / name).write_text("".join(c[k] for c in cases))
    expected = counts = ""
    for match in (8, 16, 17):
        expected += polish(original, match).stdout
        counts += f"match {match}: {polish(bounded, match).stderr.split('alignments: ')[1]}"
        counts = counts[:counts.index("\n", counts.rindex("match")) + 1]
    (DATA / "expected.fa").write_text(expected)
    (DATA / "alignments.txt").write_text(counts)


if __name__ == "__main__":
    main(*sys.argv[1:])
