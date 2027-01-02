"""Compare the results of a run with the molecules that were put in (library.py). run.py calls it.

Every molecule must be in the table of step 10 once, in its own sample, with its gene, start, 3'
end, tail, changes and sequence, or must be gone. The counts of step 07, the sites of step 08, every
line of the tables of step 11 and the summary must fit these molecules.

Accepted beside the true values:
- another start or end, if the sequence is right and the aligner must prefer it: its score is not
  lower there, for example because the gene goes on with A like the tail. Not for the molecules that
  were made for a correction of step 09.
- a tail that is one base or 5 % longer or shorter, if this is the middle length of its reads.
- up to 2 wrong bases in molecules of 2 to 4 reads, which cannot outvote all mistakes. 4 of 5 such
  molecules must have none.
"""
import csv
import gzip
import json
import re
import statistics
from collections import Counter, defaultdict
from typing import NamedTuple

import yaml
from library import edits_between

csv.field_size_limit(10**9)
LABEL = "TC"
# minimap2's score for a base that fits, another base, a gap, and every base of the gap
SCORES = {"lr:hq": (2, -4, -4, -2), "splice:hq": (1, -4, -6, -1)}
# Molecules made for a correction of step 09, with its setting (None: always on)
MADE_FOR = {
    "end right behind an edited site": None,
    "label 1 before the end": "restore_clipped_ends",
    "label 2 before the end": "restore_clipped_ends",
    "label 3 before the end": "restore_clipped_ends",
    "labels on both sides of an edited base": "repair_indel_pairs",
}


def rc(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def read_table(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


class Alignment(NamedTuple):
    end: int                    # last base in the gene, counted from 1
    changes: list               # "176CT", ...
    behind: str                 # the bases behind the end
    score: int


def follow(start, cigar, seq, gene, scores, borders=()):
    """Go along an alignment. Near the borders of an intron the score is not counted."""
    fits, other, gap, gap_base = scores
    p, i, score, changes, behind = start - 1, 0, 0, [], ""

    def counts(p):
        return all(abs(p - border) >= 10 for border in borders)

    for length, what in re.findall(r"(\d+)([MIDNSH])", cigar):
        length = int(length)
        if what == "M":
            for k in range(length):
                same = gene[p + k] == seq[i + k]
                if not same:
                    changes.append(f"{p + k + 1}{gene[p + k]}{seq[i + k]}")
                if counts(p + k):
                    score += fits if same else other
        elif what in "ID" and counts(p):
            score += gap + gap_base * length
        behind = seq[i:i + length] if what == "S" else ""
        p += length if what in "MDN" else 0
        i += length if what in "MIS" else 0
    return Alignment(p, changes, behind, score)


def alike(got, want, slack):
    """The same runs of letters. Runs of A, and other long ones, may be `slack` letters off."""
    got, want = ([(run[0][0], len(run[0])) for run in re.finditer(r"A+|C+|G+|T+", seq)]
                 for seq in (got, want))
    return [letter for letter, _ in got] == [letter for letter, _ in want] and all(
        abs(a - b) <= (slack if letter == "A" or b > 4 else 0)
        for (letter, a), (_, b) in zip(got, want, strict=True))


class Row:
    """A line of the table of step 10."""

    def __init__(self, line):
        def text(column):
            return (line.get(column) or "").split(":", 2)[-1]       # 3E:i:726 -> 726

        self.name, reads = re.fullmatch(r"(\w+)bins;ubs=(\d+)", line["QNAME"]).groups()
        self.reads, self.gene, self.start = int(reads), line["RNAME"], int(line["POS"])
        self.cigar, self.seq, self.length = line["CIGAR"], line["SEQ"], int(text("matched_length"))
        self.end, self.sorter = int(text("ThreePrime_end")), int(text("double_sorter"))
        self.tail = text("ThreePrime_tail_seq")
        self.tail_length = int(text("ThreePrime_tail_length"))
        self.changes = [change for change in text("All_mismatches").split(";") if change]
        self.edits, self.labels = int(text("editing_count")), int(text("secondary_editing_count"))
        self.others, self.translocation = int(text("noise_count")), int(text("translocation"))
        self.splicing = [text(c) for c in ("splice_pattern", "introns_spliced", "introns_retained")]
        self.introns, p = [], self.start        # start and length of each
        for length, what in re.findall(r"(\d+)([MDN])", self.cigar):
            if what == "N":
                self.introns.append((p, int(length)))
            p += int(length)

    def covers(self, first, last):
        """How many bases of this part of the gene it has."""
        def common(a, b):
            return max(0, min(b, last) - max(a, first) + 1)
        return common(self.start, self.end) - sum(
            common(p, p + length - 1) for p, length in self.introns)

    def bases(self):
        """The positions of the gene where it has a base: not the deleted ones, not the introns."""
        p = self.start
        for length, what in re.findall(r"(\d+)([MDN])", self.cigar):
            if what == "M":
                yield from range(p, p + int(length))
            p += int(length)


class Molecule:
    """A molecule that was put in, and what should come out."""

    def __init__(self, truth, gene, intron, cfg):
        vars(self).update(truth)
        self.gene_seq, self.cfg, self.intron = gene, cfg, intron
        part = list(gene[self.start:self.end])
        for change in self.changes:
            part[int(change[:-2]) - 1 - self.start] = change[-1]
        if self.spliced:
            begin, end = intron
            part[begin - self.start:end - self.start] = []
            cigar = f"{begin - self.start}M{end - begin}N{self.end - end}M"
        else:
            cigar = f"{len(part)}M"
        self.part, self.rest = "".join(part), self.behind + self.tail
        self.borders = intron if self.spliced else ()
        self.scores = SCORES[cfg["map_preset"].split()[0]]
        self.score = follow(self.start + 1, cigar, self.part, gene, self.scores, self.borders).score
        # Its place must be the true one, also where the aligner prefers another
        self.only_true_place = self.kind in MADE_FOR and (
            MADE_FOR[self.kind] is None or cfg[MADE_FOR[self.kind]])

    def compare(self, row, *, reads, in_front, variant):
        """What is wrong with its row. `reads`: the raw reads that step 04 put into its group."""
        if row.gene != self.gene:
            return [f"gene {row.gene}, not {self.gene}"]
        found = follow(row.start, row.cigar, row.seq, self.gene_seq, self.scores, self.borders)
        wrong = self.row_itself(row, found, variant)
        if len(reads) != row.reads:
            wrong.append(f"{len(reads)} reads in its group, but {row.reads} in its name")
        if self.reads < 5:
            truth = self.part + self.rest
            tail_too_long = found.end + len(found.behind) - self.end - len(self.rest)
            if abs(row.start - self.start - 1) > 3 or abs(tail_too_long) > 2:
                wrong.append(f"from {row.start} to {found.end} and {len(found.behind)} behind it, "
                             f"not {self.start + 1} to {self.end} and {len(self.rest)}")
            if row.seq != truth and edits_between(row.seq, truth) > 2:
                wrong.append(f"sequence {row.seq}, not {truth}")
            return wrong

        # The sequence: the part of the gene with all changes, then the tail
        before, its_part, rest = row.seq.partition(self.part)
        if not its_part or before != in_front:
            return [*wrong, f"sequence {row.seq}, not {in_front}{self.part}{self.rest}"]
        slack = 0 if self.no_errors else max(1, 0.05 * len(self.tail))
        if not alike(rest, self.rest, slack):
            wrong.append(f"behind the gene {rest}, not {self.rest}")
        wrong += self.middle_length(row, reads)
        return wrong + self.place(row, found, rest) + self.splicing(row)

    def row_itself(self, row, found, variant):
        """End, tail, changes and their numbers must follow from the alignment in the same row."""
        called = self.cfg["pattern"].split(",")
        kinds = Counter(
            "edit" if change[-2:] in called else "label" if change[-2:] == LABEL else "other"
            for change in found.changes if change != variant)
        return [f"{what} {got} in the row, but {want} in its alignment" for what, got, want in (
            ("3' end", row.end, found.end),
            ("length", row.length, found.end - row.start + 1),
            ("tail", row.tail, found.behind),
            ("length of the tail", row.tail_length, len(found.behind)),
            ("sorter", row.sorter, found.end * 10000 + len(found.behind)),
            ("changes", sorted(row.changes), sorted(found.changes)),
            ("numbers of changes", (row.edits, row.labels, row.others),
             (kinds["edit"], kinds["label"], kinds["other"])),
            ("translocation", row.translocation, 0),
        ) if got != want]

    def middle_length(self, row, reads):
        """Step 05 gives a long tail the middle length of its reads. Else most are too long."""
        if len(self.tail) < 10 or set(self.tail) != {"A"}:
            return []
        before, behind = (self.part + self.rest).rstrip("A")[-12:], ("CTGAC" + self.umi)[:12]
        shown = re.compile(f"{before}(.+){behind}")
        lengths = [len(tail[1]) for read in reads
                   if (tail := shown.search(read) or shown.search(rc(read)))]
        got = len(row.seq) - len(row.seq.rstrip("A"))
        if len(lengths) > len(reads) / 2 and got != int(statistics.median(lengths) + 0.5):
            return [f"tail of {got}, but {statistics.median(lengths)} is the middle of its reads"]
        return []

    def place(self, row, found, rest):
        """Start, end and changes as they were made, or a place that the aligner must prefer."""
        end = self.end
        for letter, in_gene in zip(rest, self.gene_seq[self.end:], strict=False):
            if not letter == in_gene == "A":    # nobody can tell an A of the gene from a tail
                break
            end += 1

        def away_from_borders(changes):
            return {change for change in changes
                    if all(abs(int(change[:-2]) - border) >= 10 for border in self.borders)}

        got, want = away_from_borders(found.changes), away_from_borders(self.changes)
        right = (row.start, found.end, got) == (self.start + 1, end, want)
        if found.score >= self.score and (right or not self.only_true_place):
            return []
        return [f"{row.cigar} from {row.start} to {found.end}, not {self.start + 1} to {end}; "
                f"changes too many: {sorted(got - want)}, missing: {sorted(want - got)}"]

    def splicing(self, row):
        begin, end = self.intron
        wrong = []
        # This intron has no GT and AG at its ends, so the aligner can be a few bases beside it
        found = [abs(p - 1 - begin) <= 8 and abs(length - (end - begin)) <= 4
                 for p, length in row.introns]
        if found != [True] * self.spliced:
            wrong.append(f"alignment {row.cigar}, {'' if self.spliced else 'not '}spliced")
        if self.cfg["introns"]:                 # step 09 wants 20 bases on both sides of an intron
            want = (["S", "1", "0"] if self.spliced
                    else ["R", "0", "1"] if self.end >= end + 20 else ["-", "0", "0"])
            if row.splicing != want:
                wrong.append(f"splicing {row.splicing}, not {want}")
        return wrong


class Check:
    """All checks of a run. `wrong` has a line for everything that is not as it should be."""

    def __init__(self, folder):
        self.folder, self.run = folder, folder / "run"
        truth = json.loads((folder / "truth.json").read_text())
        self.cfg = yaml.safe_load((folder / "cfg.yaml").read_text())
        self.regions, self.variant = truth["regions"], truth["variant"]
        lines = (folder / "ref.fa").read_text().split("\n")
        self.genes = {name[1:]: seq for name, seq in zip(lines[::2], lines[1::2], strict=False)}
        self.main = next(iter(self.genes))
        self.fewest_reads = self.cfg["umi_size_thresh"]
        self.primer, self.primer_stays = truth["primer"], not self.cfg["target_fwd"]
        self.wrong, self.n_right, self.n_gone, self.few = [], 0, 0, []
        self.molecules, self.rows = {}, {}
        for sample, molecules in truth["molecules"].items():
            for m in molecules:
                m["usual_start"] = (m["gene"], m["start"]) == (self.main, truth["start"][self.main])
                if self.primer_stays:           # it is a piece of ccmC, in front of all genes
                    m["kept"] = not m["never"]
                    if m["usual_start"] and m["primer"]:
                        m["start"] -= len(truth["primer"])
                m["kept"] = m["kept"] and m["reads"] >= self.fewest_reads
            self.molecules[sample] = [
                Molecule(m, self.genes[m["gene"]], truth["intron"], self.cfg) for m in molecules]
        got = {path.stem for path in (self.run / "10_csv").glob("*.csv")}
        if got != {sample.replace("/", "_") for sample in self.molecules}:
            self.wrong.append(f"samples {sorted(got)}")
        for sample in self.molecules:
            self.step_10(sample)
            self.step_07(sample)
            self.step_08(sample)
        if sum(self.few) < 0.8 * len(self.few):
            self.wrong.append(f"2 to 4 reads: {sum(self.few)} of {len(self.few)} without a mistake")
        self.step_11()
        self.summary()

    def all_kept(self):
        return [m for molecules in self.molecules.values() for m in molecules if m.kept]

    def step_10(self, sample):
        """Every molecule once. Its UMI tells which one a row is."""
        lines = (self.run / "04_umi" / sample / "umi_ref/umi_ref.fa").read_text().split("\n")
        umi = {name[1:].split(";")[0]: rc(seq)
               for name, seq in zip(lines[::2], lines[1::2], strict=False)}
        rows = defaultdict(list)
        with open(self.run / "10_csv" / f"{sample.replace('/', '_')}.csv") as fh:
            for line in csv.DictReader(fh):
                if None in line or None in line.values():
                    self.wrong.append(f"{sample}: {line['QNAME']} has too many or too few columns")
                row = Row(line)
                rows[umi[row.name]].append(row)
        self.rows[sample] = [row for group in rows.values() for row in group]
        reads = self.reads_of_groups(sample)
        for m in self.molecules[sample]:
            group = rows.pop(m.umi, [])
            if len(group) != m.kept:
                wrong = [f"{len(group)} rows, not {int(m.kept)}"]
            elif not m.kept:
                wrong = []
            else:
                row = group[0]
                primer_in_front = self.primer if m.primer and not m.usual_start else ""
                wrong = m.compare(
                    row, reads=reads[row.name], variant=self.variant,
                    in_front=m.front + primer_in_front if self.primer_stays else "")
                if m.reads < 5:
                    self.few.append(row.seq == m.part + m.rest)
                # Reads with several mistakes in the UMI are lost, or go to another one close by
                most = m.reads + (4 if m.second_umi else 0) + (m.kind == "UMIs one base apart")
                if not m.reads / 2 <= row.reads <= most:
                    wrong.append(f"{row.reads} reads")
            if not wrong:
                self.n_right += m.kept
                self.n_gone += not m.kept
            self.wrong += [f"{sample}: {m.name} ({m.reads} reads): {text}" for text in wrong]
        self.wrong += [f"{sample}: a molecule that was not put in, UMI {umi}" for umi in rows]

    def reads_of_groups(self, sample):
        """The raw reads that step 04 put into each group."""
        barcode, name = sample.split("/")
        raw = self.folder / "in" / barcode / f"{name.removeprefix(barcode + '_')}.fastq.gz"
        group_of = {}
        for line in open(self.run / "04_umi" / sample / "read_binning/umi_bin_map.txt"):
            group, read, _ = line.split()
            group_of[read] = group.split(";")[0]
        with gzip.open(raw, "rt") as fh:
            lines = fh.read().split("\n")
        groups = defaultdict(list)
        for name, seq in zip(lines[::4], lines[1::4], strict=False):
            groups[group_of.get(name[1:])].append(seq)
        return groups

    def step_07(self, sample):
        """Foreign sequences are not mapped, all others are."""
        row = read_table(next((self.run / "07_map" / sample).glob("*mapping_counts.tsv")))[0]
        got = int(row["sequences"]), int(row["mapped_first_pass"]) + int(row["mapped_second_pass"])
        kept = sum(m.kept for m in self.molecules[sample])
        foreign = sum(bool(m.foreign) for m in self.molecules[sample])
        if got != (kept + foreign, kept):
            self.wrong.append(f"{sample}: step 07 had {got[0]} sequences and mapped {got[1]}, "
                              f"not {kept + foreign} and {kept}")

    def step_08(self, sample):
        """A site that three molecules have is in the list, if it is not too close to their ends.
        A site that no molecule has is not."""
        text = (self.run / "08_variants" / sample / "observed_variants.txt").read_text()
        listed = {tuple(line.split("\t")) if "\t" in line else (self.main, line)
                  for line in text.splitlines()}
        called, rows = self.cfg["pattern"].split(","), self.rows[sample]

        def inside(row, p):
            return row.start + 12 < p < row.end - 12

        have, have_inside = Counter(), Counter()
        for row in rows:
            for change in row.changes:
                if change[-2:] in called:
                    have[row.gene, change] += 1
                    have_inside[row.gene, change] += inside(row, int(change[:-2]))
        for (gene, change), n in have_inside.items():
            depth = sum(row.gene == gene and inside(row, int(change[:-2])) for row in rows)
            if n >= 3 and depth >= 10 and (gene, change) not in listed:
                self.wrong.append(f"{sample}: site {gene} {change} is missing, "
                                  f"{n} of {depth} molecules have it")
        self.wrong += [f"{sample}: site {gene} {change}, no molecule has it"
                       for gene, change in listed - set(have)]

    def step_11(self):
        """Every line of every table, worked out from the rows of step 10."""
        folder, housekeeping = self.run / "11_count", self.cfg["housekeeping"].split(",")
        columns = {
            "gene_counts_all.tsv": "gene sample total_count splice_pattern pattern_count",
            "gene_counts_normalized.tsv":
                "gene sample level splice_pattern count hk_gene hk_count ratio",
            "isoform_discovery.tsv": "barcode gene splice_pattern pooled_count n_samples"
                                     " samples_with_pattern pct_of_gene"}
        want = {name: [] for name in columns}
        isoforms = {}                       # sample, region: how many molecules with which introns
        for sample, rows in self.rows.items():
            flat = sample.replace("/", "_")
            for region, gene, first, last in self.regions:
                least = self.cfg["min_frac"] * (last - first + 1)
                isoforms[sample, region] = Counter(
                    ",".join(f"{p}:{length}" for p, length in row.introns) or "none"
                    for row in rows if row.gene == gene and row.covers(first, last) >= least)
                here = Counter(p for row in rows if row.gene == gene for p in row.bases())
                depth = (folder / "coverage" / f"{flat}_{region}.depth.tsv").read_text()
                if depth != "".join(f"{gene}\t{p}\t{here[p]}\n" for p in range(first, last + 1)):
                    self.wrong.append(f"{sample}: another depth of {region} than in its molecules")
            total = {region: sum(isoforms[sample, region].values()) for region, *_ in self.regions}
            for region, *_ in self.regions:
                counts = isoforms[sample, region]
                want["gene_counts_all.tsv"] += [
                    (region, sample, total[region], introns, n) for introns, n in counts.items()]
                levels = [("gene_total", "*", total[region]),
                          *(("isoform", introns, n) for introns, n in counts.items())]
                want["gene_counts_normalized.tsv"] += [
                    (region, sample, *level, other, total[other], f"{level[-1] / total[other]:.3f}")
                    for other in housekeeping for level in levels]
            names = "#gene chr start end total_count splice_patterns"
            self.compare_table(folder / f"{flat}_gene_counts.tsv", names, [
                (region, gene, first, last, total[region], ",".join(sorted(
                    f"{introns}:{n}" for introns, n in isoforms[sample, region].items())))
                for region, gene, first, last in self.regions])
        for barcode in sorted({sample.split("/")[0] for sample in self.rows}):
            for region, *_ in self.regions:
                of_barcode = {sample: isoforms[sample, region] for sample in self.rows
                              if sample.startswith(barcode + "/")}
                together = sum(of_barcode.values(), Counter())
                for introns, n in together.items():
                    samples = sorted(name for name, counts in of_barcode.items() if counts[introns])
                    want["isoform_discovery.tsv"].append((
                        barcode, region, introns, n, len(samples), ",".join(samples),
                        f"{100 * n / together.total():.1f}%"))
        for name, lines in want.items():
            self.compare_table(folder / name, columns[name], lines)

    def compare_table(self, path, columns, want):
        """The same lines in these columns. Their order, and that of names in a list, is free."""
        got = Counter(tuple(",".join(sorted((row.get(name) or "").split(",")))
                            for name in columns.split()) for row in read_table(path))
        want = Counter(tuple(map(str, line)) for line in want)
        self.wrong += [f"{path.name}: this line is too much: {line}" for line in got - want]
        self.wrong += [f"{path.name}: this line is missing: {line}" for line in want - got]

    def summary(self):
        """pipeline_summary.tsv, which only `L3Rseq run` writes."""
        path = self.run / "pipeline_summary.tsv"
        if not path.exists():
            return
        told = {(f"{row['barcode']}/{row['rpi']}", row["step"], row["metric"]): int(row["value"])
                for row in read_table(path)}
        for sample, molecules in self.molecules.items():
            kept = sum(m.kept for m in molecules)
            # Step 06 leaves out those without the primer in front, step 07 the foreign ones
            groups = sum(m.reads >= self.fewest_reads and (not m.never or bool(m.foreign))
                         for m in molecules)
            for step, metric, want in (
                    ("04", "bins_kept", groups), ("05", "consensus_seqs", groups),
                    ("07", "mapped_reads", kept), ("09", "corrected_reads", kept),
                    ("10", "csv_rows", kept)):
                if (got := told.get((sample, step, metric))) != want:
                    self.wrong.append(
                        f"{sample}: {metric} of step {step} is {got} in the summary, not {want}")

    def in_short(self):
        kept = len(self.all_kept())
        return (f"{self.n_right} of {kept} molecules right, "
                f"{self.n_gone} of {sum(map(len, self.molecules.values())) - kept} gone")
