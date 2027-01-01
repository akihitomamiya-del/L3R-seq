"""A made-up library in which every molecule is known. run.py sends it through the pipeline.

The genes, the edited sites and the build of the reads are real, the molecules are made up. ccmC,
ccmB and a piece of nad5 (exon a, intron 1, part of exon b) are from the mitochondrial genome of
Arabidopsis thaliana, GenBank BK010421, which also lists the edited sites. They are in
resources/references, the only folder in which the viewer looks for references. It opens the file
that has the name of the first sequence.

A read, from its 5' to its 3' end (some reads show the other strand):

    primer | part of the gene | tail | CTGAC | UMI of 15 bases | adapter with the index

Positions count from 0 here, as in a Python string. The "end" of a molecule is the base behind its
last one. The tables of the pipeline count from 1, so there it is the number of the last base.
"""
import gzip
import json
import math
import random
import re
import shutil
from collections import Counter
from dataclasses import asdict, dataclass
from typing import NamedTuple

import yaml

CCMC, CCMB, NAD5 = "test_gene_ccmC", "test_gene_ccmB", "test_gene_nad5"

# The edited sites of each gene, counted from 1; "m" = "minor frequency" in the record
SITES = {
    CCMC: "103 133 176m 179 184 252m 270m 331 381m 395 400 421 436 446 458 463 467 473"
                 " 477m 497 521 548 568 575 576m 608 614 618 619 624 650 655m 656 673",
    CCMB: "58 74m 75m 78m 101 105m 108m 110 117m 120m 158 167 168m 178 179 184 189 190 194 202"
            " 209 211 223 224 226m 316 334 354m 368 397 409 410 436m 454 458 471m 497 505 506 510m"
            " 515 530m 531m 542 544 581 584 596 599 606m 626",
    NAD5: "185 1103 1133 1219 1235 1259 1355 1409 1414 1459 1469 1470 1490 1537 1574 1586 1625"
            " 1662m 1696 1724 1736",
}
RARE_SITE = 654                 # of ccmC: edited in only five molecules of a sample
INTRON = (260, 1091)            # of nad5
REGIONS = {                     # for step 11: name, gene, first and last base, counted from 1
    CCMC: [("front", CCMC, 90, 400), ("ccmC", CCMC, 100, 660), ("ccmB", CCMB, 40, 520)],
    NAD5: [("exon_a", NAD5, 40, 250), ("intron_1", NAD5, 300, 1050), ("exon_b", NAD5, 1100, 1250)],
}
EDITED = {                      # share of edited molecules at a usual and at a minor site
    "all": (1, 0.2), "full": (0.97, 0.2), "part": (0.5, 0.05), "none": (0, 0),
}
LABEL = 0.03                    # share of the Ts of a labelled molecule that are read as C


class Sample(NamedTuple):
    barcode: str
    rpi: str
    platform: str
    labelled: float             # share of labelled molecules


SAMPLES = (
    Sample("barcode01", "RPI_1", "HiFi", 0),
    Sample("barcode01", "RPI_12", "HiFi", 0.45),        # "RPI_1*" in a script would mix the two
    Sample("barcode02", "RPI_1", "Nanopore", 0.45),
)


class Errors(NamedTuple):
    """How often a read has another, an extra or a missing base, and how much long runs vary."""
    other: float
    extra: float
    missing: float
    run: float


ERRORS = {
    "HiFi": Errors(0.0006, 0.0004, 0.0007, 0.010),
    "Nanopore": Errors(0.004, 0.002, 0.003, 0.018),
}


@dataclass
class Molecule:
    kind: str
    gene: str
    start: int
    end: int
    tail: str
    changes: dict               # position: "CT" for an edited C, "TC" for a labelled T, ...
    umi: str
    reads: int
    spliced: bool = False
    kept: bool = True           # it comes back with the shipped settings
    never: bool = False         # ... and with no others
    no_errors: bool = False     # the reads have none in the gene and in the tail
    primer: bool = True
    adapter: bool = True
    index: str = ""             # another one than that of the sample
    front: str = ""             # bases before the primer
    behind: str = ""            # a piece of ccmB between the gene and the tail
    foreign: str = ""           # in place of the gene
    second_umi: str = ""        # four more reads have this UMI with a mistake
    mixed: int = 0              # reads whose front comes from another molecule
    name: str = ""


def rc(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def read_fasta(path):
    entries = (entry.split() for entry in path.read_text().split(">")[1:])
    return {name: "".join(lines) for name, *lines in entries}


def edits_between(a, b):
    """How many bases must be changed, added or removed to make one from the other."""
    row = list(range(len(b) + 1))
    for i, x in enumerate(a, 1):
        corner, row[0] = row[0], i
        for j, y in enumerate(b, 1):
            corner, row[j] = row[j], min(row[j] + 1, row[j - 1] + 1, corner + (x != y))
    return row[-1]


def sequenced(seq, platform, rng, most, seen):
    """A read of this sequence with the errors of the platform, and its qualities.

    `seen` counts the mistakes of a molecule: not more than `most` of its reads have the same one,
    so that the majority is always right.
    """
    errors = ERRORS[platform]
    good = "I" if platform == "HiFi" else "D"
    bases, qualities = [], []

    def may(*mistake):
        seen[mistake] += 1
        return seen[mistake] <= most

    for run in re.finditer(r"A+|C+|G+|T+", seq):
        base, at, true_length = run[0][0], run.start(), len(run[0])
        length = true_length
        if true_length > 3:
            varies = errors.run * true_length + (0.1 if true_length > 5 else 0)
            length = max(1, round(rng.gauss(true_length, varies)))
            if length != true_length and true_length < 15:
                if not may(at, "missing" if length < true_length else "longer"):
                    length = true_length
        for i in range(at, at + length):
            chance = rng.random() * (1 if true_length < 8 else 20)      # rare inside a tail
            if chance < errors.other:
                other = rng.choice("ACGT".replace(base, ""))
                if may(i, other):
                    bases.append(other)
                    qualities.append("+")
                    continue
            elif chance < errors.other + errors.extra:
                extra = rng.choice("ACGT")
                if may(i, "+" + extra):
                    bases.append(base + extra)
                    qualities.append("++")
                    continue
            elif chance < errors.other + errors.extra + errors.missing:
                if may(at, "missing"):                  # the same mistake wherever in the run
                    continue
            bases.append(base)
            qualities.append(good)
    return "".join(bases), "".join(qualities)


class Library:
    """The molecules of all samples and their reads. The same seed gives the same library."""

    def __init__(self, tree, cfg, intron, seed):
        self.rng = random.Random(seed)
        pool = read_fasta(tree / f"resources/references/{CCMC}.fasta")
        self.genes = read_fasta(tree / f"resources/references/{NAD5}.fasta") if intron else pool
        self.main = next(iter(self.genes))
        self.primer = cfg["target_fwd"]                 # a piece of ccmC, in front of all genes
        behind_primer = pool[CCMC].index(self.primer) + len(self.primer)
        self.start = {CCMC: behind_primer, CCMB: 30, NAD5: 30}
        self.sites = {                                  # position: is it a minor site?
            gene: {int(site.strip("m")) - 1: site.endswith("m") for site in SITES[gene].split()}
            for gene in self.genes}
        assert all(self.genes[g][p] == "C" for g in self.genes for p in self.sites[g])
        self.adapter = cfg["adapter_fwd"].split(";")[0]
        self.flank = cfg["umi_flank5"]
        rpi_lines = (tree / cfg["rpi_fasta"]).read_text().split("\n")
        self.indices = [seq[7:13] for seq in rpi_lines[1::2]]
        self.umis = set()

        seq = self.genes[self.main]

        def free(p):
            """Far from every edited site, and with other bases on both sides."""
            return all(abs(p - site) > 8 for site in self.sites[self.main])

        # An A that is also edited in some molecules, if the pattern has a second kind of editing
        self.second_site = None
        if "AG" in cfg["pattern"]:
            self.second_site = next(p for p in range(210, 320) if seq[p] == "A" and free(p)
                                    and seq[p - 1] in "CT" and seq[p + 1] in "CT")
        # A T that is a C in every molecule: a variant of the plant, no label (exclude_conversions)
        self.variant = next(p for p in range(self.start[self.main] + 60, len(seq))
                            if seq[p] == "T" and free(p)
                            and seq[p - 1] in "AG" and seq[p + 1] in "AG")

    # ------------------------------------------------------------------ one molecule
    def new_umi(self):
        """15 bases without a run of four, at least three bases away from all others."""
        while True:
            umi = "".join(self.rng.choices("ACGT", weights=(30, 20, 20, 30), k=15))
            others = (sum(a != b for a, b in zip(umi, other, strict=True)) for other in self.umis)
            if not re.search(r"(.)\1\1\1", umi) and all(apart > 2 for apart in others):
                self.umis.add(umi)
                return umi

    def group_size(self):
        """Half of the molecules have up to 9 reads, few have many. Many errors need more reads."""
        fewest = 6 if self.sample.platform == "HiFi" else 10
        return min(60, max(fewest, round(math.exp(self.rng.gauss(2.2, 0.7)))))

    def add(self, kind, end, tail="", state="full", gene=None, start=None, *, label=0.0, labels=(),
            edited=(), mistake=False, umi=None, reads=None, spliced=False, **more):
        """A new molecule. `edited` and `labels`: these positions in any case."""
        rng = self.rng
        gene = gene or self.main
        seq = self.genes[gene]
        start = self.start[gene] if start is None else start
        usual, minor = EDITED[state]
        places = [p for p in range(start, end) if not (spliced and INTRON[0] <= p < INTRON[1])]
        changes = {}
        for p in places:
            if p in self.sites[gene] and (gene, p) != (CCMC, RARE_SITE):
                if rng.random() < (minor if self.sites[gene][p] else usual):
                    changes[p] = "CT"
        changes |= dict.fromkeys(edited, "CT")
        for p in places:
            if seq[p] == "T" and p != self.variant and (p in labels or rng.random() < label):
                changes[p] = "TC"
        if gene == self.main and self.variant in places:
            changes[self.variant] = "TC"
        if (gene == self.main and self.second_site in places and state != "none"
                and rng.random() < 0.5):
            changes[self.second_site] = "AG"
        if mistake:                     # of the first copies, so that every read has it
            p = rng.choice([p for p in places if start + 25 <= p < end - 25 and p not in changes])
            changes[p] = seq[p] + rng.choice("ACGT".replace(seq[p], ""))
        molecule = Molecule(kind, gene, start, end, tail, changes, umi or self.new_umi(),
                            reads or self.group_size(), spliced, **more)
        self.molecules.append(molecule)
        return molecule

    def maybe_label(self):
        """The share of labelled Ts: some molecules of a sample are labelled."""
        return LABEL if self.rng.random() < self.sample.labelled else 0.0

    # ------------------------------------------------------- all molecules of a sample
    def as_in_the_plant(self):
        """ccmC mostly ends just before its stop codon and is edited. Some are longer or shorter."""
        rng = self.rng
        kind = rng.random()
        tail = "A" * rng.randint(1, 40) if rng.random() < 0.3 else ""
        if kind < 0.6:
            end, state = rng.randint(723, 728), "full" if rng.random() < 0.92 else "part"
        elif kind < 0.8:
            end, state = rng.randint(760, 1490), rng.choice(("full", "part", "none"))
        else:
            end, state = rng.randint(320, 715), rng.choice(("full", "full", "part"))
        return self.add("as in the plant", end, tail, state, label=self.maybe_label(),
                        mistake=rng.random() < 0.1)

    def maybe_tail(self, *lengths):
        return "A" * self.rng.choice(lengths)

    def add_kinds_that_stay(self):
        rng, add, maybe_tail = self.rng, self.add, self.maybe_tail
        seq, sites = self.genes[CCMC], self.sites[CCMC]

        def usual_end():
            return rng.randint(723, 728)

        for _ in range(60):
            self.as_in_the_plant()
        for molecule in [m for m in self.molecules if m.end > 690][:5]:
            molecule.changes[RARE_SITE] = "CT"
        for _ in range(24):
            add("second gene (ccmB)", rng.randint(300, 1090), maybe_tail(0, 0, rng.randint(1, 30)),
                rng.choice(("full", "full", "part", "none")) if self.sample.labelled else "all",
                CCMB, label=self.maybe_label())
        for _ in range(8):
            add("completely unedited", rng.randint(560, 1490), maybe_tail(0, 20), "none")

        # tails
        for _ in range(6):
            add("tail of 70-200", usual_end(), "A" * rng.randint(70, 200))
        for _ in range(4):
            add("tail of 300-450", usual_end(), "A" * rng.randint(300, 450))
        for before, base in (8, "C"), (12, "G"), (16, "T"), (20, "G"):
            add("other base in the tail", usual_end(), "A" * before + base + "A" * (29 - before))
        for _ in range(4):
            add("tail begins with G", usual_end(), "G" + "A" * 29)

        # 3' ends that the aligner likes to shorten: step 09 has a correction for each
        for p in rng.sample([p for p, minor in sites.items() if p > 380 and not minor], 6):
            add("end right behind an edited site", p + 1, maybe_tail(0, 20), edited=(p,))
        for distance in 1, 2, 3:
            ends = [end for end in range(540, 1480) if seq[end - 1 - distance] == "T"
                    # not where the gene goes on like a tail, and no edited site close by
                    and "A" not in seq[end - 1:end + 1] and seq[end + 1:end + 6].count("A") < 2
                    and not any(end - 9 < p <= end for p in sites)]
            for _ in range(4):
                end = rng.choice(ends)
                add(f"label {distance} before the end", end, maybe_tail(0, 20),
                    labels=(end - 1 - distance,))
        # TCT read as CTC: the aligner writes an extra and a missing base in place of three changes
        between_ts = [p for p in sites if p > 120 and seq[p - 1] == seq[p + 1] == "T"]
        for _ in range(6):
            p = rng.choice(between_ts)
            add("labels on both sides of an edited base", usual_end(), edited=(p,),
                labels=(p - 1, p + 1))

        for _ in range(6):
            add("short, 38-78 bases", self.start[CCMC] + rng.randint(38, 78),
                maybe_tail(0, 20, 30))

        # groups of reads
        for reads in 2, 3, 4:
            for _ in range(5):
                add(f"{reads} reads", usual_end(), maybe_tail(0, 15), reads=reads)
        if self.sample.platform == "HiFi":
            add("300 reads", usual_end(), "A" * 20, reads=300)
        for length in 0, 1, 12, 33:
            add("reads without errors", usual_end(), "A" * length, no_errors=True)
        self.add_umi_mistakes(usual_end)
        for _ in range(4):
            add("2 of 12 reads mixed by PCR", usual_end(), "A" * 10, reads=12, mixed=2)

        # other starts and ends. The bases before such a start must not be those of the primer
        starts = [p for p in range(110, 330) if p not in sites
                  and seq[p - 1] != self.primer[-1] and seq[p - 2] != self.primer[-2]]
        for _ in range(3):
            start = rng.choice(starts)
            add("primer bound further inside", usual_end(), start=start)
        for _ in range(3):
            add("two genes joined", rng.randint(520, 715), behind=self.genes[CCMB][35:330],
                reads=8)

    def add_umi_mistakes(self, usual_end):
        """UMIs that step 04 must join, and UMIs that it must keep apart."""
        rng = self.rng
        for what, p in (("insert", None), ("change", None), ("insert", None), ("change", None),
                        ("insert", 0), ("insert", 15)):
            end, umi = usual_end(), None
            if what == "insert" and p is None:
                # With C in front, step 04 first takes the four reads as a UMI of their own
                umi = "C" + self.new_umi()[1:]
            molecule = self.add("UMI with an error in 4 of 40 reads", end, "A" * 15, umi=umi,
                                reads=36)
            umi = molecule.umi
            p = rng.randint(3, 11) if p is None else p
            base = rng.choice("ACGT".replace(umi[min(p, 14)], ""))
            molecule.second_umi = umi[:p] + base + umi[p + (what == "change"):]
        for _ in range(2):
            umi = self.new_umi()
            p = rng.randint(3, 11)
            self.add("UMIs one base apart", usual_end(), reads=8, umi=umi)
            self.add("UMIs one base apart", rng.randint(800, 1400), "A" * 25, "part", reads=9,
                     umi=umi[:p] + rng.choice("ACGT".replace(umi[p], "")) + umi[p + 1:])

    def add_kinds_that_go(self):
        rng, add = self.rng, self.add
        seq, start = self.genes[CCMC], self.start[CCMC]
        gone = {"kept": False, "never": True, "reads": 8}
        adapter = self.adapter.replace("NNNNNN", self.index)
        words = ["".join(rng.choices("ACGT", k=6)) for _ in range(300)]
        unknown = [word for word in words
                   if all(edits_between(word, index) > 2 for index in self.indices)]

        def end():
            return rng.randint(723, 728)

        for _ in range(12):
            add("gone: a single read", end(), **gone | {"reads": 1})
        for front in adapter, rc(adapter), adapter, rc(adapter):
            add("gone: adapter at both ends", end(), front=front, **gone)
        for _ in range(4):
            add("gone: no adapter", end(), adapter=False, **gone)
        for index in unknown[:4]:
            add("gone: unknown index", end(), index=index, **gone)
        # These two kinds come back in the run without a 5' primer
        for _ in range(4):
            add("gone: no primer", end(), start=start + rng.randint(30, 200), primer=False,
                kept=False, reads=8)
        not_as_in_the_gene = rc(seq[start - len(self.primer) - 1])
        for _ in range(3):
            add("gone: extra sequence before the primer", end(), kept=False, reads=8,
                front="".join(rng.choices("ACGT", k=44)) + not_as_in_the_gene)
        for _ in range(3):
            add("gone: foreign sequence", end(), foreign=self.foreign(), **gone)

    def foreign(self):
        """640 bases that the aligner cannot take for a gene: no 11 in a row are in one."""
        genes = [text for seq in self.genes.values() for text in (seq, rc(seq))]
        seq = self.primer + "".join(self.rng.choices("ACGT", k=640))
        at = 0
        while at < len(seq) - 10:
            if at + 10 >= len(self.primer) and any(seq[at:at + 11] in gene for gene in genes):
                change = max(at + 5, len(self.primer))
                seq = seq[:change] + rc(seq[change]) + seq[change + 1:]
                at = max(0, change - 11)
            at += 1
        return seq[len(self.primer):]

    def add_intron_kinds(self):
        """nad5 with its first intron, for run 4."""
        rng, add = self.rng, self.add
        for spliced in True, False:
            for _ in range(14):
                add("intron spliced" if spliced else "intron still there", rng.randint(1180, 1700),
                    self.maybe_tail(0, 0, rng.randint(1, 30)), rng.choice(("full", "part", "none")),
                    spliced=spliced, label=self.maybe_label())
        for _ in range(6):
            add("ends inside the intron", rng.randint(420, 1000), state="none")
        for _ in range(3):
            add("ends just behind the intron", INTRON[1] + rng.randint(3, 15), state="none")
        for _ in range(4):
            add("ends before the intron", rng.randint(110, 240), "A" * 15)

    def fill(self, sample):
        """The molecules of this sample, each with its name."""
        self.sample, self.molecules = sample, []
        self.index = self.indices[int(sample.rpi.removeprefix("RPI_")) - 1]
        if self.main == NAD5:
            self.add_intron_kinds()
        else:
            self.add_kinds_that_stay()
            self.add_kinds_that_go()
        number = Counter()
        for m in self.molecules:
            number[m.kind] += 1
            m.name = f"{re.sub('[^a-zA-Z0-9]+', '_', m.kind).strip('_')}.{number[m.kind]}"
        return self.molecules

    # -------------------------------------------------------------- reads of a molecule
    def gene_part(self, m):
        seq = list(self.genes[m.gene])
        for p, change in m.changes.items():
            seq[p] = change[1]
        if m.spliced:
            return "".join(seq[m.start:INTRON[0]] + seq[INTRON[1]:m.end])
        return "".join(seq[m.start:m.end])

    def reads(self, m):
        """All reads of a molecule with their qualities."""
        rng, platform = self.rng, self.sample.platform
        adapter = rc(self.adapter.replace("NNNNNN", m.index or self.index))
        body = m.foreign or self.gene_part(m)
        plain = [other for other in self.molecules
                 if other.kind == "as in the plant" and other.end > 600]
        most, seen = max(1, m.reads // 5), Counter()
        umis_with_mistakes = set()
        for k in range(m.reads + (4 if m.second_umi else 0)):
            part = body
            if k < m.mixed:                     # the front comes from another molecule
                other, cut = rng.choice(plain), rng.randint(150, 400)
                part = self.gene_part(other)[:cut] + body[cut:]
            front = m.front + (self.primer if m.primer else "") + part + m.behind + m.tail
            if m.no_errors:
                seq, qualities = front, "I" * len(front)
            else:
                seq, qualities = sequenced(front, platform, rng, most, seen)
            if m.adapter:
                behind = self.flank + (m.umi if k < m.reads else m.second_umi) + adapter
                end = behind, "I" * len(behind)
                if m.reads >= 5 and k < m.reads:
                    end = sequenced(behind, platform, rng, 99, seen)
                    # Two reads with the same mistake in the UMI would be a second molecule, and
                    # with many different ones too few reads would be left for a consensus
                    umi = end[0][1:26]
                    if umi != behind[1:26]:
                        if len(umis_with_mistakes) >= m.reads // 3 or any(
                                edits_between(umi, other) < 2 for other in umis_with_mistakes):
                            end = behind, "I" * len(behind)
                        umis_with_mistakes.add(umi)
                seq, qualities = seq + end[0], qualities + end[1]
            if rng.random() < (0.96 if platform == "HiFi" else 0.13):
                yield seq, qualities
            else:
                yield rc(seq), qualities[::-1]


def make(folder, tree, settings, *, intron=False, seed=1):
    """Write raw reads, reference, regions, config and truth.json into a new folder."""
    cfg = yaml.safe_load((tree / "config.yaml").read_text())
    library = Library(tree, cfg | {"pattern": settings["pattern"]}, intron, seed)
    truth, n_reads = {}, 0
    for sample in SAMPLES:
        molecules = library.fill(sample)
        records = [f"@{sample.barcode}.{sample.rpi}.{m.name}.read{k}\n{seq}\n+\n{qualities}\n"
                   for m in molecules for k, (seq, qualities) in enumerate(library.reads(m), 1)]
        library.rng.shuffle(records)
        n_reads += len(records)
        raw = folder / "in" / sample.barcode / f"{sample.rpi}.fastq.gz"
        raw.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(raw, "wt", compresslevel=3) as out:
            out.writelines(records)
        for m in molecules:
            m.changes = [f"{p + 1}{change}" for p, change in sorted(m.changes.items())]
        truth[f"{sample.barcode}/{sample.barcode}_{sample.rpi}"] = [asdict(m) for m in molecules]

    # Beside the reads: a hidden file of macOS, and a folder that only looks like a barcode
    for barcode in "barcode01", "barcode03":
        (folder / "in" / barcode).mkdir(exist_ok=True)
        (folder / "in" / barcode / "._RPI_1.fastq.gz").write_bytes(b"\0\5\26\7made by macOS")
    (folder / "in/01_concat").mkdir()
    shutil.copy(folder / "in/barcode01/RPI_1.fastq.gz", folder / "in/01_concat/barcode01.fastq.gz")

    (folder / "ref.fa").write_text("".join(
        f">{name}\n{seq}\n" for name, seq in library.genes.items()))
    regions = REGIONS[library.main]
    (folder / "regions.tsv").write_text("".join(
        f"{name}\t{gene}\t{first}\t{last}\t+\ttest\n" for name, gene, first, last in regions))
    variant = f"{library.variant + 1}TC"
    (folder / "variant.tsv").write_text(f"{library.main}\t{variant}\n")
    cfg |= {
        "input_dir": str(folder / "in"), "output_dir": str(folder / "run"),
        "ref": str(folder / "ref.fa"), "rpi_fasta": str(tree / cfg["rpi_fasta"]),
        "regions": str(folder / "regions.tsv"),
        "exclude_conversions": str(folder / "variant.tsv"),
        "housekeeping": ",".join(name for name, *_ in regions[:2]),
    } | settings
    (folder / "cfg.yaml").write_text(yaml.safe_dump(cfg))
    (folder / "truth.json").write_text(json.dumps({
        "molecules": truth, "regions": regions, "variant": variant, "start": library.start,
        "primer": library.primer, "intron": INTRON}, indent=1))
    return sum(map(len, truth.values())), n_reads
