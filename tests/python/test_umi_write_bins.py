# ruff: noqa: UP031, E501  (made-up file names and lines are built with %-formats; long lines of expected listings)
"""Unit tests for umi_write_bins.py (step 04: the reads of every UMI bin to its FASTQ file).

The script is run as a program (as umi_binning_single.sh runs it) and, for the block and listing-order rules,
loaded as a module from its file. Expected values that describe v1.2.10 were taken from the shell code of
v1.2.10 itself: the listing orders below are what bash printed for bins/job*/<group>/ under en_US.UTF-8
(s2/glob_order.en_US.txt), and s2/block_tests.sh compares whole samples.
"""
import importlib.util
import os
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.environ.get(
    "UMI_WRITE_BINS",
    os.path.join(HERE, "..", "..", "longread_umi_L3Rseq", "scripts", "umi_write_bins.py"),
)


def load():
    spec = importlib.util.spec_from_file_location("umi_write_bins", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def record(name, seq="ACGT", comment=" rc"):
    return "@{}{}\n{}\n+\n{}\n".format(name, comment, seq, "I" * len(seq))


def run(tmp_path, fastq, mapping, min_size=2, order=None, block=None):
    fq = tmp_path / "reads.fq"
    fq.write_text(fastq) if isinstance(fastq, str) else fq.write_bytes(fastq)
    mp = tmp_path / "umi_bin_map.txt"
    mp.write_text("".join(f"{b};size=9 {r} 0\n" for b, r in mapping))
    out = tmp_path / "read_binning"
    cmd = [sys.executable, "-B", SCRIPT]
    if order:
        cmd += ["--order", order]
    if block:
        cmd += ["--block-bytes", str(block)]
    cmd += [str(fq), str(mp), str(out), str(min_size)]
    res = subprocess.run(cmd, capture_output=True, text=True)
    return res, out


def read_names(path):
    return [line[1:].split()[0] for i, line in enumerate(open(path)) if i % 4 == 0]


def tree(out):
    found = {}
    for top in ("bins", "bins_small"):
        for folder, _, files in os.walk(out / top):
            for f in files:
                found[os.path.relpath(os.path.join(folder, f), out)] = open(os.path.join(folder, f), "rb").read()
    return found


@pytest.mark.parametrize("order", ["v1.2.10", "input"])
def test_bins_small_bins_and_table(tmp_path, order):
    fastq = "".join(record("r%d" % i, "ACGT" * (i + 1)) for i in range(7))
    mapping = [("umi2", "r0"), ("umi10", "r1"), ("umi2", "r2"), ("umi1", "r3"), ("umi2", "r5"), ("umi10", "r6")]
    res, out = run(tmp_path, fastq, mapping, min_size=2, order=order)
    assert res.returncode == 0, res.stderr
    assert read_names(out / "bins/0/umi2bins.fastq") == ["r0", "r2", "r5"]
    assert read_names(out / "bins/0/umi10bins.fastq") == ["r1", "r6"]
    assert read_names(out / "bins_small/0/umi1bins.fastq") == ["r3"]          # one read: under the minimum
    assert not (out / "bins/0/umi1bins.fastq").exists()
    # the records are copied unchanged (header comment, quality line)
    assert (out / "bins/0/umi10bins.fastq").read_text() == record("r1", "ACGT" * 2) + record("r6", "ACGT" * 7)
    # table: bins in the byte order of their file names (umi10bins < umi1bins < umi2bins)
    assert (out / "umi_bin_size_dist.tsv").read_text() == (
        "bin_name\treads\tstatus\numi10bins\t2\tkept\numi1bins\t1\tsmall\numi2bins\t3\tkept\n")


@pytest.mark.parametrize("order", ["v1.2.10", "input"])
def test_a_deep_bin_keeps_all_its_reads(tmp_path, order):
    names = ["r%04d" % i for i in range(1201)]
    res, out = run(tmp_path, "".join(map(record, names)), [("umi1", n) for n in names], order=order)
    assert res.returncode == 0, res.stderr
    assert read_names(out / "bins/0/umi1bins.fastq") == names


def test_listing_order_of_the_blocks_as_bash_printed_it():
    w = load()

    def order(n_jobs, group):
        rank = w.job_rank(n_jobs, group)
        return sorted(range(1, n_jobs + 1), key=lambda k: rank[k])

    assert order(9, 1) == list(range(1, 10))                                   # up to 9 blocks: input order
    assert order(12, 1) == [10, 11, 1, 12, 2, 3, 4, 5, 6, 7, 8, 9]
    assert order(18, 1) == [10, 11, 1, 12, 13, 14, 15, 16, 17, 18, 2, 3, 4, 5, 6, 7, 8, 9]
    assert order(18, 2) == [10, 11, 12, 1, 13, 14, 15, 16, 17, 18, 2, 3, 4, 5, 6, 7, 8, 9]
    assert order(18, 3) == [10, 11, 12, 13, 1, 14, 15, 16, 17, 18, 2, 3, 4, 5, 6, 7, 8, 9]
    # first entries of what bash listed for 120 blocks
    assert order(120, 1)[:16] == [100, 101, 10, 102, 103, 104, 105, 106, 107, 108, 109, 110, 111, 11, 112, 113]
    assert order(120, 10)[:14] == [100, 10, 101, 102, 103, 104, 105, 106, 107, 108, 109, 110, 1, 11]
    assert order(120, 12)[:16] == [100, 101, 10, 102, 103, 104, 105, 106, 107, 108, 109, 110, 111, 11, 112, 1]


def test_blocks_are_cut_like_gnu_parallel_and_joined_in_listing_order(tmp_path):
    # every record is 21 bytes; a block of 90 bytes holds 4 whole records (84 bytes), so 48 reads are 12 blocks
    names = ["r%02d" % i for i in range(48)]
    fastq = "".join(record(n, "ACGTAC", comment="") for n in names)
    assert len(record("r00", "ACGTAC", comment="")) == 21
    mapping = [("umi1", n) for n in names]
    res, out = run(tmp_path, fastq, mapping, order="v1.2.10", block=90)
    assert res.returncode == 0, res.stderr
    blocks = [names[i:i + 4] for i in range(0, 48, 4)]                         # block 1 .. block 12
    expected = sum((blocks[k - 1] for k in [10, 11, 1, 12, 2, 3, 4, 5, 6, 7, 8, 9]), [])
    assert read_names(out / "bins/0/umi1bins.fastq") == expected
    # the same reads in input order
    res, out2 = run(_sub(tmp_path, "in"), fastq, mapping, order="input")
    assert res.returncode == 0, res.stderr
    assert read_names(out2 / "bins/0/umi1bins.fastq") == names


def _sub(tmp_path, name):
    d = tmp_path / name
    d.mkdir()
    return d


def test_up_to_nine_blocks_both_orders_give_the_same_files(tmp_path):
    names = ["r%02d" % i for i in range(36)]                                   # 9 blocks of 4 reads
    fastq = "".join(record(n, "ACGTAC", comment="") for n in names)
    mapping = [("umi%d" % (i % 5 + 1), n) for i, n in enumerate(names)]
    res_a, a = run(_sub(tmp_path, "a"), fastq, mapping, order="v1.2.10", block=90)
    res_b, b = run(_sub(tmp_path, "b"), fastq, mapping, order="input")
    assert res_a.returncode == 0 and res_b.returncode == 0
    assert tree(a) == tree(b) and len(tree(a)) == 5
    assert (a / "umi_bin_size_dist.tsv").read_bytes() == (b / "umi_bin_size_dist.tsv").read_bytes()


@pytest.mark.parametrize("order", ["v1.2.10", "input"])
def test_more_than_4000_bins_go_into_numbered_folders(tmp_path, order):
    n = 4100
    fastq = "".join(record("r%d" % i, "AC", comment="") for i in range(n))
    mapping = [("umi%d" % (i + 1), "r%d" % i) for i in range(n)]
    res, out = run(tmp_path, fastq, mapping, min_size=1, order=order)
    assert res.returncode == 0, res.stderr
    by_name = sorted("umi%dbins.fastq" % (i + 1) for i in range(n))            # byte order of the file names
    assert sorted(os.listdir(out / "bins/0")) == by_name[:4000]
    assert sorted(os.listdir(out / "bins/1")) == by_name[4000:]
    table = (out / "umi_bin_size_dist.tsv").read_text().splitlines()
    assert table[1:] == ["{}\t1\tkept".format(f[:-len(".fastq")]) for f in by_name]


@pytest.mark.parametrize("order", ["v1.2.10", "input"])
def test_last_line_without_line_end_and_empty_lines_at_the_end(tmp_path, order):
    fastq = record("r1") + record("r2")
    res, out = run(_sub(tmp_path, "a"), fastq[:-1], [("umi1", "r1"), ("umi1", "r2")], order=order)
    assert res.returncode == 0, res.stderr
    assert (out / "bins/0/umi1bins.fastq").read_text() == fastq                # the line end is added
    res, out = run(_sub(tmp_path, "b"), fastq + "\n\n", [("umi1", "r1"), ("umi1", "r2")], order=order)
    assert res.returncode == 0, res.stderr
    assert (out / "bins/0/umi1bins.fastq").read_text() == fastq


@pytest.mark.parametrize("order", ["v1.2.10", "input"])
def test_duplicate_identifiers_are_errors(tmp_path, order):
    fastq = record("r1") + record("r2") + record("r3")
    res, out = run(tmp_path, fastq, [("umi1", "r1"), ("umi1", "r2"), ("umi2", "r3"), ("umi2", "r1")], min_size=1, order=order)
    assert res.returncode == 1 and "duplicate read identifier" in res.stderr
    res, _ = run(_sub(tmp_path, "dup"), fastq + record("r1", comment=" other"),
                 [("umi1", "r1"), ("umi1", "r2"), ("umi2", "r3")], order=order)
    assert res.returncode == 1 and "duplicate FASTQ identifier" in res.stderr


@pytest.mark.parametrize("order", ["v1.2.10", "input"])
def test_broken_fastq_stops_with_a_message(tmp_path, order):
    good = record("r1") + record("r2")
    mapping = [("umi1", "r1"), ("umi1", "r2")]
    # cut inside the last read
    res, _ = run(_sub(tmp_path, "cut"), good[:-8], mapping, order=order)
    assert res.returncode == 1 and "ends inside read 2" in res.stderr
    # a sequence over two lines
    res, _ = run(_sub(tmp_path, "wrapped"), "@r1\nAC\nGT\n+\nIIII\n" + record("r2"), mapping, order=order)
    assert res.returncode == 1 and "not a 4-line FASTQ record" in res.stderr
    # a read of the map that is not in the FASTQ
    res, _ = run(_sub(tmp_path, "missing"), record("r1"), mapping, order=order)
    assert res.returncode == 1 and "1 of the 2 reads" in res.stderr


def test_input_order_writes_in_pieces_and_replaces_old_files(tmp_path):
    w = load()
    names = ["r%03d" % i for i in range(200)]
    fq = tmp_path / "reads.fq"
    fq.write_text("".join(record(n, "ACGT" * 5) for n in names))
    mp = tmp_path / "map.txt"
    mp.write_text("".join("umi%d;size=3 %s 0\n" % (i % 3 + 1, n) for i, n in enumerate(names)))
    out = tmp_path / "rb"
    os.makedirs(out / "bins/0")
    (out / "bins/0/umi1bins.fastq").write_text("left over from an earlier run\n")
    w.FLUSH_BYTES = 500                                                        # many flushes
    bin_of, bins = w.read_map(str(mp))
    written, table = w.write_input_order(str(fq), bin_of, bins, str(out), 2)
    assert written == 200
    assert read_names(out / "bins/0/umi1bins.fastq") == names[0::3]
    assert read_names(out / "bins/0/umi2bins.fastq") == names[1::3]
