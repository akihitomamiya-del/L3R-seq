"""Step 05: the reads of a bin must correct the seed read up to both of its ends.

minimap2 reports an overlap from the first to the last shared minimizer. A
seed read with an error near an end shares none there, so the wrapper has to
extend the overlap, or no read can outvote the seed. Needs minimap2, racon and
gawk (the ``longread_umi`` environment); skipped where they are missing.
"""

import os
import random
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
ENV_BIN = "/opt/miniforge/envs/longread_umi/bin"
SEARCH = f"{ENV_BIN}:{os.environ.get('PATH', '')}"
COMP = str.maketrans("ACGT", "TGCA")

pytestmark = pytest.mark.skipif(
    any(shutil.which(tool, path=SEARCH) is None for tool in ("minimap2", "racon", "gawk")),
    reason="minimap2, racon or gawk not installed",
)


def _rc(seq):
    return seq.translate(COMP)[::-1]


def _sequence(rng, n):
    """Random bases without a run longer than three."""
    out = ""
    while len(out) < n:
        base = rng.choice("ACGT")
        if out[-3:] != base * 3:
            out += base
    return out


def _consensus(tmp_path, bins):
    folder = tmp_path / "bins"
    folder.mkdir()
    for n, reads in bins.items():
        text = "".join(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n" for i, s in enumerate(reads))
        (folder / f"umi{n}bins.fastq").write_text(text)
    env = dict(os.environ, PATH=SEARCH, LONGREAD_UMI_PATH=str(ROOT / "longread_umi_L3Rseq"))
    script = ROOT / "longread_umi_L3Rseq/scripts/consensus_racon.sh"
    command = ["bash", script, "-d", folder, "-o", tmp_path / "out", "-t", "1", "-r", "4"]
    subprocess.run([*command, "-p", "lr:hq -f 50", "-w", "auto"], env=env, check=True)
    lines = (tmp_path / "out/consensus_out.fa").read_text().split("\n")
    return {int(h[4:].split("bins")[0]): s for h, s in zip(lines[::2], lines[1::2], strict=False)}


@pytest.mark.parametrize("side", ["start", "end"])
@pytest.mark.parametrize("errors", [1, 6])
def test_seed_errors_near_an_end_are_corrected(tmp_path, side, errors):
    """The seed (middle length) has errors in its outer 60 bases, ten reads are clean."""
    rng = random.Random(7)
    bins, truth = {}, {}
    for n in range(1, 25):
        a, b = _sequence(rng, 300), _sequence(rng, 300)
        whole = a + "G" + "A" * 20 + "C" + b
        seed = list(whole)
        places = [36] if errors == 1 else range(5, 59, 9)
        for p in places:
            p = p if side == "start" else len(seed) - 1 - p
            seed[p] = {"A": "C", "C": "A", "G": "T", "T": "G"}[seed[p]]
        others = [a + "G" + "A" * (17 if i % 2 else 23) + "C" + b for i in range(10)]
        bins[n] = ["".join(seed)] + [_rc(s) if i % 3 == 0 else s for i, s in enumerate(others)]
        truth[n] = whole
    got = _consensus(tmp_path, bins)
    for n, whole in truth.items():
        assert (got[n][:60], got[n][-60:]) == (whole[:60], whole[-60:])


def test_one_longer_or_shorter_read_changes_no_end(tmp_path):
    rng = random.Random(8)
    bins, truth = {}, {}
    for n, extra in enumerate((1, 2, 7, 45, -1, -20) * 2, 1):
        whole = _sequence(rng, 500)
        lone = whole[-extra:] if extra < 0 else _sequence(rng, extra) + whole
        if n > 6:  # the same at the other end
            lone = whole[:extra] if extra < 0 else whole + _sequence(rng, extra)
        bins[n], truth[n] = [lone, whole, whole], whole
    assert _consensus(tmp_path, bins) == truth


def test_a_read_named_seed_is_a_read(tmp_path):
    """The seed is written under a name no read of the bin has, so all reads vote."""
    rng = random.Random(9)
    whole = _sequence(rng, 500)
    wrong = whole[:250] + {"A": "C", "C": "A", "G": "T", "T": "G"}[whole[250]] + whole[251:]
    folder = tmp_path / "bins"
    folder.mkdir()
    names = ("first", "seed", "seed_")
    text = "".join(
        f"@{n}\n{s}\n+\n{'I' * len(s)}\n"
        for n, s in zip(names, (wrong, whole, whole), strict=True)
    )
    (folder / "umi1bins.fastq").write_text(text)
    env = dict(os.environ, PATH=SEARCH, LONGREAD_UMI_PATH=str(ROOT / "longread_umi_L3Rseq"))
    script = ROOT / "longread_umi_L3Rseq/scripts/consensus_racon.sh"
    command = ["bash", script, "-d", folder, "-o", tmp_path / "out", "-t", "1", "-r", "4"]
    subprocess.run([*command, "-p", "lr:hq -f 50", "-w", "auto"], env=env, check=True)
    assert (tmp_path / "out/consensus_out.fa").read_text().split("\n")[1] == whole


def test_one_read_of_many_puts_no_base_in_front(tmp_path):
    """One more base in front and one less behind it: 1 read of 31 is not a majority."""
    rng = random.Random(10)
    bins, truth = {}, {}
    for n in range(1, 13):
        whole = "CAAGCAGAAGACGGCATACG" + _sequence(rng, 480)
        odd = "C" + whole[: 2 * n] + whole[2 * n + 1 :]
        bins[n], truth[n] = [whole] * 15 + [odd] + [whole] * 15, whole
    assert _consensus(tmp_path, bins) == truth


def test_first_bases_that_most_reads_have_stay(tmp_path):
    """The rule above looks at the reads: racon also brings back what the seed lost.

    Molecules that begin with a repeat, 3% errors: without the look at the
    reads 9 of these 100 consensus sequences begin too late.
    """
    rng = random.Random(44)
    front = "CACACACACACA"
    bins, truth = {}, {}
    for n in range(1, 101):
        truth[n] = front + _sequence(rng, 300)
        bins[n] = [_with_errors(rng, truth[n], 0.03) for _ in range(30)]
    got = _consensus(tmp_path, bins)
    first = [got[n].find(truth[n][40:60]) for n in truth]
    assert sum(0 <= p < 40 for p in first) <= 2


def _with_errors(rng, seq, rate):
    out = ""
    for base in seq:
        x = rng.random()
        if x < rate / 3:
            continue
        out += rng.choice("ACGT") if x < 2 * rate / 3 else base
        out += rng.choice("ACGT") if x > 1 - rate / 3 else ""
    return out
