#!/usr/bin/env python3
"""Write the reads of every UMI bin to its FASTQ file (step 04).

Replaces phases A to C at the end of umi_binning_single.sh (GNU parallel with
one gawk per 300 MB block of reads, a gawk that joined the parts of each bin,
and a shell loop). One process, standard library only.

    umi_write_bins.py [--order v1.2.10|input] <reads.fastq> <umi_bin_map.txt> <read_binning dir> <min bin size>

Written: <dir>/bins/<N>/<umi>bins.fastq (4000 bins per folder; the bins are
numbered in the byte order of their file names), <dir>/bins_small/<N>/ for bins
under the minimum size, and <dir>/umi_bin_size_dist.tsv. Same files, folders
and table as the shell code wrote.

Order of the reads inside a bin file (--order):

  v1.2.10  The order the shell code gave in the pipeline image (LANG and LC_ALL
           en_US.UTF-8). GNU parallel cut the reads into blocks: each the largest
           number of whole reads that fits in 300 MiB (job1, job2, ...). Every
           block wrote its own part of a bin, and the parts were joined in the
           order in which bash lists bins/job*/<group>/<bin>, which is the
           collating order of the locale. en_US.UTF-8 ignores "/", so job <k> of
           group <g> is compared as the digits "<k><g>", digit by digit, a digit
           before the end: job10/1 < job11/1 < job1/1 < job12/1 < ... < job2/1.
           (<g>: 1 for the first 4000 bins in the order of the map, then 4001
           bins per group.) Up to 9 blocks, about 2.8 GB of reads, this is the
           order of the reads in the FASTQ file.
           The place of every read of a bin is noted on a first pass (24 bytes
           per read) and the bins are written from the FASTQ on a second pass,
           which reads it out of order (fast while the file is in the page
           cache).

  input    The order of the reads in the FASTQ file. One pass; the reads are
           held in memory until FLUSH_BYTES are reached, then added to the bin
           files.

Exit status 1 with a message when the FASTQ file is not made of whole 4-line
records (cut short, or sequences over several lines) or when a read of the map
is not in it.
"""
import mmap
import os
import sys
from array import array
from itertools import zip_longest

BINS_PER_FOLDER = 4000
BLOCK = 300 * 1024 * 1024          # GNU parallel --block 300M
FLUSH_BYTES = 256 * 1024 * 1024    # --order input: reads held in memory before they are written
AT, PLUS = b"@"[0], b"+"[0]


def fail(msg):
    sys.stderr.write("[umi_write_bins] ERROR: " + msg + "\n")
    sys.exit(1)


def read_map(path):
    """umi_bin_map.txt holds "<umi>;size=<n> <read> <substitutions>" for every assigned read.

    Returns (bin_of, names): read name -> bin number, and the bin names in the
    order of their first line. Only unique identifiers support this lookup."""
    bin_of = {}
    names = []
    number = {}
    with open(path, "rb") as fh:
        for line in fh:
            f = line.split()
            if len(f) < 2:
                continue
            umi = f[0].partition(b";")[0]
            i = number.get(umi)
            if i is None:
                i = number[umi] = len(names)
                names.append(umi)
            if f[1] in bin_of:
                fail("duplicate read identifier %r in %s" % (f[1], path))
            bin_of[f[1]] = i
    return bin_of, names


def bad_record(path, n, rec, rest):
    """Called for a record that is not header, sequence, "+" line, quality. Returns when only empty lines are
    left in the file (gawk skipped those too); stops the program otherwise."""
    lines = [x for x in rec if x is not None]
    if not b"".join(lines).strip() and all(not x.strip() for x in rest):
        return
    if len(lines) < 4:
        fail("%s: the file ends inside read %d (%d of its 4 lines). Is the file cut short?" % (path, n, len(lines)))
    fail("%s: read %d is not a 4-line FASTQ record (line %d should start with '@' and line %d with '+')."
         % (path, n, 4 * n - 3, 4 * n - 1))


def layout(names, n_reads, min_size):
    """Where every bin that has reads goes, and the lines of umi_bin_size_dist.tsv.

    The bins are numbered in the byte order of their file names (the order `sort`
    gave for names of this form), 4000 per folder. The table lists the folders as
    the shell lists them: "0", "1", "10", ..., "2"."""
    with_reads = sorted((i for i in range(len(names)) if n_reads[i]), key=lambda i: names[i] + b"bins.fastq")
    place = {}
    by_folder = {}
    for rank, i in enumerate(with_reads):
        folder = rank // BINS_PER_FOLDER
        place[i] = ("bins_small" if n_reads[i] < min_size else "bins", folder)
        by_folder.setdefault(folder, []).append(i)
    table = [b"bin_name\treads\tstatus\n"]
    for folder in sorted(by_folder, key=str):
        for i in by_folder[folder]:
            table.append(b"%sbins\t%d\t%s\n" % (names[i], n_reads[i], b"small" if place[i][0] == "bins_small" else b"kept"))
    return place, table, sorted(by_folder)


def bin_path(out, top, folder, name):
    return os.path.join(out, top, str(folder), name.decode() + "bins.fastq")


def write_input_order(reads, bin_of, names, out, min_size):
    """One pass: every read is added to the file of its bin, in the order of the FASTQ file."""
    nb = len(names)
    # While the reads are read a bin is written where it belongs if every bin of the map gets reads (always,
    # unless the FASTQ file is not the one the map was made from); small bins are moved at the end.
    tmp_folder = [0] * nb
    for rank, i in enumerate(sorted(range(nb), key=lambda i: names[i] + b"bins.fastq")):
        tmp_folder[i] = rank // BINS_PER_FOLDER
    for folder in range((nb + BINS_PER_FOLDER - 1) // BINS_PER_FOLDER):
        os.makedirs(os.path.join(out, "bins", str(folder)), exist_ok=True)
    held = [None] * nb          # per bin: the lines of its reads that are not written yet
    n_reads = [0] * nb
    begun = bytearray(nb)       # per bin: 1 when its file has been started in this run
    waiting = []                # the bins with lines in `held`
    held_bytes = 0

    def flush():
        for i in waiting:
            # the first time a new file (a file left by an earlier run is replaced), then added to
            with open(bin_path(out, "bins", tmp_folder[i], names[i]), "ab" if begun[i] else "wb") as dst:
                dst.writelines(held[i])
            begun[i] = 1
            held[i] = None
        del waiting[:]

    get = bin_of.get
    n = 0
    with open(reads, "rb", buffering=4 * 1024 * 1024) as fh:
        it = iter(fh)
        for h, s, p, q in zip_longest(it, it, it, it):
            n += 1
            if q is None or h[0] != AT or p[0] != PLUS:
                bad_record(reads, n, (h, s, p, q), it)
                break
            read_id = h.split(None, 1)[0][1:]
            i = get(read_id)
            if i == -1:
                fail("duplicate FASTQ identifier %r in %s" % (read_id, reads))
            if i is not None:
                bin_of[read_id] = -1
            if i is None:
                continue
            lines = held[i]
            if lines is None:
                lines = held[i] = []
                waiting.append(i)
            lines += (h, s, p, q)
            n_reads[i] += 1
            held_bytes += len(h) + len(s) + len(p) + len(q)
            if held_bytes >= FLUSH_BYTES:
                flush()
                held_bytes = 0
        else:
            if n and q[-1:] != b"\n" and i is not None:
                # the last line of the file had no line end
                if held[i] is None:
                    held[i] = []
                    waiting.append(i)
                held[i].append(b"\n")
    flush()
    place, table, folders = layout(names, n_reads, min_size)
    for i, (top, folder) in place.items():
        if (top, folder) != ("bins", tmp_folder[i]):
            os.makedirs(os.path.join(out, top, str(folder)), exist_ok=True)
            os.rename(bin_path(out, "bins", tmp_folder[i], names[i]), bin_path(out, top, folder, names[i]))
    return sum(n_reads), table


def job_rank(n_jobs, group):
    """Place of each block in the order in which bash listed bins/job*/<group>/<bin> under en_US.UTF-8:
    the blocks sorted by the digits "<block><group>", a digit before the end (":" sorts after "9")."""
    rank = [0] * (n_jobs + 1)
    for pos, k in enumerate(sorted(range(1, n_jobs + 1), key=lambda k: "%d%d:" % (k, group))):
        rank[k] = pos
    return rank


def write_v1210_order(reads, bin_of, names, out, min_size):
    """The order of v1.2.10: blocks of 300 MiB, the parts of a bin joined in the listing order of the blocks."""
    nb = len(names)
    spans = [None] * nb          # per bin: block, offset, length, block, offset, length, ...
    n_reads = [0] * nb
    get = bin_of.get
    block, block_start, off, n, length, i = 1, 0, 0, 0, 0, None
    with open(reads, "rb", buffering=4 * 1024 * 1024) as fh:
        it = iter(fh)
        for h, s, p, q in zip_longest(it, it, it, it):
            n += 1
            if q is None or h[0] != AT or p[0] != PLUS:
                bad_record(reads, n, (h, s, p, q), it)
                break
            length = len(h) + len(s) + len(p) + len(q)
            if off + length - block_start > BLOCK:       # the read does not fit into the block
                if off == block_start:
                    fail("%s: read %d is longer than %d bytes." % (reads, n, BLOCK))
                block += 1
                block_start = off
            read_id = h.split(None, 1)[0][1:]
            i = get(read_id)
            if i == -1:
                fail("duplicate FASTQ identifier %r in %s" % (read_id, reads))
            if i is not None:
                bin_of[read_id] = -1
            if i is not None:
                a = spans[i]
                if a is None:
                    a = spans[i] = array("Q")
                a.extend((block, off, length))
                n_reads[i] += 1
            off += length
        else:
            if n and q[-1:] != b"\n" and off - length != block_start:
                # The file does not end with a line end. GNU parallel then passed the last read on as a block of
                # its own, after the whole records before it.
                block += 1
                if i is not None:
                    spans[i][-3] = block
    size = os.path.getsize(reads)
    place, table, folders = layout(names, n_reads, min_size)
    for folder in folders:
        os.makedirs(os.path.join(out, "bins", str(folder)), exist_ok=True)
    ranks = {}
    with open(reads, "rb") as fh:
        mm = mmap.mmap(fh.fileno(), 0, access=mmap.ACCESS_READ) if size else b""
        for i, (top, folder) in place.items():
            a = spans[i]
            group = 1 + (i + 1) // (BINS_PER_FOLDER + 1)   # 4000 bins in group 1, then 4001 per group
            if group not in ranks:
                ranks[group] = job_rank(block, group)
            rank = ranks[group]
            parts = []           # (place of the block in the listing, first entry, end)
            start = 0
            for j in range(0, len(a) + 3, 3):
                if j == len(a) or a[j] != a[start]:
                    parts.append((rank[a[start]], start, j))
                    start = j
            parts.sort()
            if top == "bins_small":
                os.makedirs(os.path.join(out, top, str(folder)), exist_ok=True)
            with open(bin_path(out, top, folder, names[i]), "wb") as dst:
                for _, lo, hi in parts:
                    j = lo
                    while j < hi:
                        o = a[j + 1]
                        e = o + a[j + 2]
                        j += 3
                        while j < hi and a[j + 1] == e:   # reads that follow one another: one piece
                            e += a[j + 2]
                            j += 3
                        dst.write(mm[o:e])
                        if e == size and mm[size - 1:size] != b"\n":
                            dst.write(b"\n")             # the line end the file lacks
            spans[i] = None
        if size:
            mm.close()
    return sum(n_reads), table


def main(argv):
    global BLOCK
    order = "v1.2.10"
    args = argv[1:]
    while len(args) >= 2 and args[0] in ("--order", "--block-bytes"):
        if args[0] == "--order":
            order = args[1]
        else:
            BLOCK = int(args[1])     # for tests only: the block size of GNU parallel
        args = args[2:]
    if len(args) != 4 or order not in ("v1.2.10", "input"):
        sys.stderr.write(__doc__)
        return 2
    reads, map_path, out, min_size = args[0], args[1], args[2], int(args[3])
    bin_of, names = read_map(map_path)
    os.makedirs(os.path.join(out, "bins"), exist_ok=True)
    os.makedirs(os.path.join(out, "bins_small"), exist_ok=True)
    write = write_input_order if order == "input" else write_v1210_order
    written, table = write(reads, bin_of, names, out, min_size)
    if written < len(bin_of):
        fail("%d of the %d reads in %s are not in %s." % (len(bin_of) - written, len(bin_of), map_path, reads))
    with open(os.path.join(out, "umi_bin_size_dist.tsv"), "wb") as fh:
        fh.writelines(table)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
