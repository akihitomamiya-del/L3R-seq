[README](../README.md) | [Adaptation](adaptation.md) | [Requirements](requirements.md) | **Code Overview** | [Development](development.md)

---

# Code Overview

This page maps the L3Rseq code: how a run is started, what each step reads
and writes, and where the code for it is. Parameter defaults are quoted from
`config.yaml`; that file is the reference if this page and the code disagree.

## Two ways to run the same steps

```
        L3Rseq  (bash dispatcher)                 Snakefile  (Snakemake)
        `L3Rseq run`, or one subcommand           `snakemake --configfile ...`
        per step; steps run in order,             one job per sample and step,
        one sample after the other                jobs in parallel, resumable
                    │                                         │
                    └───────────────┬─────────────────────────┘
                                    ▼
              scripts/NN_*.sh  (steps 01-08, 10)   bash, one file per step
              src/l3rseq/      (steps 09, 10, 11)  Python
                                    │
                                    ▼
   <output dir>/01_concat  02_trim  03_demux  04_umi  05_consensus  06_extract
                07_map  08_variants  09_correct  10_csv  11_count
```

Both use the same step code, so results are the same (CI compares steps 09
and 11 byte for byte, `tests/run_tests_snake.sh`). Differences:

| | `L3Rseq run` | Snakemake |
|---|---|---|
| Parameters | command-line flags; optional `--config-file` | a complete copy of `config.yaml` (`--configfile`) |
| Start in the middle | `--start-at N --stop-at M` | re-runs what is missing or out of date |
| Optional pre-filter (`--prefilter`) | yes | no |
| `--var` (your own list of editing sites) | yes | no (each sample's step-08 list is used) |
| BLAST in step 09 | uses the databases in `resources/blast/` if they were built | only if `blast_db` / `blast_db2` are set |
| Step 11 | separate command (`L3Rseq count`) | runs when `regions:` is set |
| `pipeline_summary.tsv`, timestamped log | yes | no (Snakemake's own logs) |

## Data flow

Samples are identified by ONT barcode and RPI: a sample folder is
`<barcode>/<barcode>_<RPI>` (for example `barcode01/barcode01_RPI_1`), and
from step 05 on every output file starts with the sample name. Below,
`{bc}` is the barcode and `{s}` the sample name.

```
  Raw FASTQ (one folder per ONT barcode)
       │
  01 concat     one fastq.gz per barcode
  02 trim       keep reads with exactly one 3' adapter (cutadapt, 3 passes)
  03 demux      split by RPI barcode (cutadapt)
  (filter)      optional: keep reads that map to the reference
  04 umi        group reads by UMI → one bin per RNA molecule
  05 consensus  polish each bin (racon) → one sequence per molecule
  06 extract    cut out the target between primer and adapter (cutadapt)
  07 map        map to the reference (minimap2) → BAM
  08 variants   find editing sites (LoFreq)
  09 correct    resolve the 3' end and tail; count editing; optional BLAST
                and intron annotation → BAM with tags
  10 export     one CSV row per molecule + quality report
       ·
  regions → 11 count    molecules per gene region (from 09, or 07 BAMs)
```

## Entry points and configuration

### `L3Rseq`
Bash dispatcher. Subcommands: `run` (steps 01-10), one per step (`concat`,
`trim`, `demux`, `filter`, `umi`, `consensus`, `extract`, `map`, `variants`,
`correct`, `export`), and `regions`, `count`, `flag-bins`, `discover-introns`, `viewer`.
It activates the conda environment each step needs, checks required files
before step 1, writes a timestamped log and `pipeline_summary.tsv` into the
output folder, and hides tool messages unless `--verbose` is given.

### `Snakefile`
Wraps the same step functions as rules. `rule demux` is a checkpoint (the
RPIs found decide which samples exist). Steps 01-03 run as one job per
barcode, steps 04-08 and 10 as one job per sample; steps 09 and 11 run once
for the whole run.
`skip_correct: true` goes from step 07 straight to step 11.

### `config.yaml`
All parameters and their defaults, with comments. The shipped file points
at the test data; copy it for a real run.

### `scripts/load_config.sh`, `src/l3rseq/config.py`, `config.sh`
How the dispatcher gets its defaults: `config.py` reads `config.yaml` (or
the file given with `--config-file`) and prints bash assignments;
`load_config.sh` holds the same values as a fallback
(`scripts/check_config_sync.py` fails CI if they differ). `config.sh` holds
only the conda environment names and thread defaults. Precedence:
command-line flag, then YAML, then fallback.

### `scripts/lib.sh`
Shared shell functions: `iterate_samples` (runs a step's per-sample function
for every sample, in a subshell so that a failing tool is noticed; failed
samples are listed and the step ends with an error), `report_failed_samples`,
`require_input`, and `cutadapt_long_reads` (runs cutadapt again with a
larger buffer when a read is longer than cutadapt's 4 MB input buffer).

## Pipeline steps

Each step is a `run_step_NN` function in its script; steps 06-08 and 10 also
have `_process_sample_NN`, which Snakemake calls directly.

### Step 01: concat (`scripts/01_concat.sh`)

| | |
|---|---|
| **Does** | Joins the `*fastq.gz` files of each barcode folder into one file. |
| **Input** | A folder with one sub-folder per barcode |
| **Output** | `01_concat/{bc}.fastq.gz` |
| **Command** | `L3Rseq concat --input <dir> --outdir <dir> [--prefix <str>]` |
| **Tools** | cat, gzip |

### Step 02: trim (`scripts/02_trim.sh`)

Three cutadapt passes that only select reads; no bases are removed
(`--action=none` in the last pass). Pass 1 and 2 discard reads with two
adapters (same or opposite direction), pass 3 keeps reads with the 3'
adapter at the end, turned to one orientation (`--rc`).

| | |
|---|---|
| **Input** | `01_concat/{bc}.fastq.gz` |
| **Output** | `02_trim/{bc}/{bc}_trim3.fastq.gz` (plus `_trim1`, `_trim2` and the cutadapt reports) |
| **Command** | `L3Rseq trim --input <dir> --outdir <dir>` |
| **Options** | `--adapter-fwd`, `--adapter-rev`, `--adapter-trim3`, `--error-rate` (default 0.2) |
| **Tools** | cutadapt |

### Step 03: demux (`scripts/03_demultiplex.sh`)

Assigns each read to the RPI (reverse primer index) found in it.

| | |
|---|---|
| **Input** | `02_trim/{bc}/{bc}_trim3.fastq.gz`, RPI barcode FASTA |
| **Output** | `03_demux/{bc}/{bc}_{RPI}.fastq`, `{bc}_unclassified.fastq`, `{bc}_demux_report.log` |
| **Command** | `L3Rseq demux --input <dir> --outdir <dir> --rpi-fasta <file>` |
| **Options** | `--error-rate` (default 1 mismatch), `--min-overlap` (20), `--drop-ambiguous` (moves reads that fit two RPIs equally well to `{bc}_unclassified_ambiguous.fastq`) |
| **Tools** | cutadapt |

For libraries where barcodes carry different RPI sets: if the given file is
named `<name>_B<NN>.fasta`, each barcode uses the file with its own number
(`_B01`, `_B50`, ...) from the same folder.

### Optional: filter (`scripts/filter.sh`)

`L3Rseq run --prefilter` (or `L3Rseq filter`) maps the demultiplexed reads
roughly with minimap2 and keeps the mapped ones, before step 04.

### Step 04: umi (`scripts/04_umi.sh`)

Groups reads that carry the same UMI, i.e. that come from the same RNA
molecule. Two methods:

- **`longread-umi`** (default): `longread_umi_L3Rseq/scripts/umi_binning_single.sh`
  finds the UMI between its flanking sequences with cutadapt, clusters the
  UMIs with vsearch, and gives each read to the cluster whose UMI its own
  UMI equals or differs from by one substitution (whole UMI, same strand; a
  read one substitution from two clusters is left out and listed in
  `read_binning/umi_ties.txt`). The vsearch step names the UMIs that were
  read twice or more; it joins almost none of them. A UMI that is one
  substitution from a UMI with at least `umi_join_ratio` (5) times its reads
  gets no bin of its own: its reads go to the bin of the larger UMI
  (`read_binning/umi_joined.tsv` lists these UMIs; 0 = no join, the bins of
  v1.2.9). See [troubleshooting](troubleshooting.md) for why the read
  numbers decide.
- **`umic-seq`**: the UMIC-seq scripts locate the UMI next to a probe
  sequence (`--probe`) and cluster by alignment score.

RPI files with fewer than 10 reads are skipped. A sample whose reads give no
UMI group is skipped with a warning; a tool that fails is an error.

| | |
|---|---|
| **Input** | `03_demux/{bc}/{bc}_{RPI}.fastq` |
| **Output** | `04_umi/{bc}/{s}/UMIclusterfull/` (one FASTQ per UMI bin); with longread-umi also `read_binning/umi_cluster_stats.tsv`, `umi_cluster_size_dist.tsv`, `umi_bin_size_dist.tsv`, `umi_bin_map.txt` (bin, read, substitutions), `umi_ties.txt`, `umi_joined.tsv` (UMIs joined to the bin of a larger UMI) |
| **Command** | `L3Rseq umi --input <dir> --outdir <dir> [--method longread-umi\|umic-seq] [--probe <file>]` |
| **Options** | minimum reads per UMI group `umi_size_thresh` (3), `umi_len` (15), `umi_join_ratio` (5; `--umi-join-ratio`), `--umi-parallel-jobs N` (samples in parallel) |
| **Tools** | cutadapt, vsearch, gawk, GNU parallel (longread-umi); UMIC-seq (Python) |

### Step 05: consensus (`scripts/05_consensus.sh`)

For each UMI bin, `longread_umi_L3Rseq/scripts/consensus_racon.sh` takes the
read of median length as seed and polishes it with the bin's reads in up to
`consensus_rounds` (4) rounds of minimap2 + racon. A round depends only on
the reads and on the sequence going in, so when a round returns the sequence
it was given, the remaining rounds would return it again and are left out;
a bin whose sequence keeps changing gets all rounds. The consensus is the
same as with all rounds (`L3RSEQ_RACON_ALL_ROUNDS=1` runs them all, and
`L3RSEQ_RACON_ROUNDS_LOG=<file>` records how many rounds each bin ran). A
bin of one read gives no consensus, because racon needs two reads over a
stretch to correct it. In a bin of two reads no error can be outvoted: where
the reads differ, the result is the seed read or a mix of the two decided by
base quality. A few larger bins give no consensus either (well under 1%);
the step reports how many. minimap2 runs with `-x lr:hq -f 50`
(`consensus_preset`): seeds that occur more than 50 times in the seed
sequence are left out, so that a bin with hundreds of reads and a poly(A)
tail of several hundred bases takes seconds and not minutes to hours (see
[troubleshooting](troubleshooting.md)). A bin that gives no consensus with the options
behind the preset is polished again with the preset alone, and the step says
how many bins that were. The sequences are written in the order of the
bin numbers (`umi1bins`, `umi2bins`, ...), so two runs on the same reads
give the same file. (Until v1.2.3 the order was that of the directory
listing, which for a sample of more than 10,000 bins differed from run to
run; compared with such a run the same sequences are in another order.)

| | |
|---|---|
| **Input** | `04_umi/{bc}/{s}/UMIclusterfull/` |
| **Output** | `05_consensus/{bc}/{s}/consensus_{s}.fa` (headers `>umi<N>bins;ubs=<reads in bin>`), `.done` marker |
| **Command** | `L3Rseq consensus --input <dir> --outdir <dir>` |
| **Options** | `--rounds`, `--preset` (`lr:hq -f 50`: minimap2 preset, then further minimap2 options), `--racon-args` (e.g. `--no-trimming`), `--threads` |
| **Tools** | minimap2, racon, gawk, xargs |

After step 05, `L3Rseq run` deletes the bin FASTQs of step 04 unless
`--keep-intermediates` is given. The same option covers the two other
clean-ups of `L3Rseq run`: the `*_trim1` and `*_trim2` FASTQs of step 02 and
the unclassified reads of step 03. Nothing is deleted from step 06 onwards;
in particular the unsorted `*_aligned.sam` and `*_aligned.bam` of step 07
stay next to the sorted BAM. Snakemake and the single-step commands do none
of these clean-ups. (Step 05 itself always removes its own per-bin working
folders once the merged consensus file is written, on every path; only
`L3Rseq run --keep-intermediates` keeps them.)

### Step 06: extract (`scripts/06_extract.sh`)

Keeps consensus sequences that have the forward primer (`target_fwd`) at
the start and the adapter (`target_rev`) at the end, and cuts both off.
With an empty `target_fwd` (`--no-target-fwd`) only the adapter is cut and
all sequences are kept.

| | |
|---|---|
| **Input** | `05_consensus/{bc}/{s}/consensus_{s}.fa` |
| **Output** | `06_extract/{bc}/{s}/{s}_extracted_trimmed.fa` (used by step 07), `{s}_extracted_uncut.fa` (the same sequences with primer and adapter left on) |
| **Command** | `L3Rseq extract --input <dir> --outdir <dir>` |
| **Options** | `--target-fwd`, `--target-rev`, `--error-rate`, `--min-overlap` (52) |
| **Tools** | cutadapt |

### Step 07: map (`scripts/07_map.sh`)

Maps the sequences to the reference. From here on each alignment stands for
one RNA molecule; bases beyond the mapped part (the 3' tail, among others)
are soft-clipped. A reference with Windows line endings or without index is
fixed, in a copy under `<outdir>/reference/` if the original cannot be
written to.

| | |
|---|---|
| **Input** | `06_extract/{bc}/{s}/{s}_extracted_trimmed.fa`, reference FASTA |
| **Output** | `07_map/{bc}/{s}/{s}_aligned.sort.bam` (all alignments), `{s}_primary.sort.bam` (primary only), `{s}_mapped_only.sam`, flagstat files |
| **Command** | `L3Rseq map --input <dir> --outdir <dir> --ref <file> [--preset <str>]` |
| **Tools** | minimap2 (`lr:hq`), samtools |

### Step 08: variants (`scripts/08_variants.sh`)

Finds positions that differ from the reference in a share of the molecules
and keeps those matching the editing pattern.

| | |
|---|---|
| **Input** | `07_map/{bc}/{s}/{s}_aligned.sort.bam`, reference FASTA |
| **Output** | `08_variants/{bc}/{s}/variants.vcf`, `observed_variants.txt` (one `<position><ref><alt>` per line) |
| **Command** | `L3Rseq variants --input <dir> --outdir <dir> --ref <file> --pattern CT` |
| **Options** | `--pattern` (`CT`, `AG`, or several: `CT,AG`), `--min-af` (0.01), `--lofreq-args` (e.g. `--no-baq` for spliced reads) |
| **Tools** | lofreq, bcftools |

### Step 09: correct (`src/l3rseq/tail_correct.py`)

minimap2 ends an alignment where the read stops matching, and an edited
base close to the 3' end can make it stop too early. Step 09 walks from the
alignment end into the soft-clipped part, base by base, accepting
mismatches at the editing sites of step 08 (or of `--var`), and so finds
the 3' end on the reference and the tail that remains. It also counts
editing events and other mismatches per molecule, optionally searches long
clipped parts (more than `clip_thresh` = 50 nt) with BLAST, and optionally
marks annotated introns as spliced or retained.

| Tag | Meaning |
|---|---|
| `3E` | 3' end position on the reference |
| `RC`, `RS` | length and sequence of the remaining 3' tail |
| `TL` | 1 if the clipped part has a BLAST hit in the organelle genome; 2 if it has a hit in the cDNA database and the read was kept (`--keep-chimeric`); 0 otherwise |
| `DS` | sort key: 3' end x 10000 + tail length |
| `EC` | editing events (mismatches of the `--pattern`) |
| `SC` | mismatches of `--count-pattern` (only if given, e.g. `TC` for 4sU labelling) |
| `NC` | other mismatches |
| `mL` | length of the reference span |
| `VR` | list of all mismatches |
| `SJ`, `SI`, `IR` | splice pattern, introns spliced, introns retained (only with `--introns`) |

| | |
|---|---|
| **Input** | `07_map/{bc}/{s}/{s}_mapped_only.sam`, `08_variants/{bc}/{s}/observed_variants.txt`, reference FASTA |
| **Output** | `09_correct/{bc}/{s}/{s}_corrected.sam`, `{s}_corrected.sort.bam`; with BLAST also `{s}_chimeric_rightclip.sam` / `.sort.bam` (reads set aside; none with `--keep-chimeric`) and the BLAST queries and results; with `--repair-indel-pairs` also `{s}_indel_repair.tsv` (the repaired reads) |
| **Command** | `L3Rseq correct --input <dir> --outdir <dir> --ref <file> --pattern CT` |
| **Options** | `--var`, `--count-pattern`, `--repair-indel-pairs` (4sU runs: re-read insertion + deletion pairs made by a conversion next to an editing site, see [troubleshooting](troubleshooting.md)), `--keep-chimeric` (reads with a cDNA hit stay in the output, marked `TL:i:2`), `--introns` (BED file or `start-end,...`), `--clip-thresh`, `--blast-db`, `--blast-db2` |
| **Tools** | pysam; blastn if databases are given |

The algorithm is in modules without file access, each with its own tests:
`cigar.py` (parse and rebuild CIGAR strings), `walk.py` (the walk into the
clip), `variants.py` (mismatch list and counts), `splice.py` (introns: D to
N, spliced/retained), `tags.py` (the tags above), `indel_pairs.py` (the
optional indel-pair repair for 4sU runs). `blast.py` runs blastn;
`tail_correct.py` reads and writes the files.

With `--repair-indel-pairs` the editing sites that at least half of the
samples of the run list (`09_correct/indel_repair_run_sites.txt`) are added
to every sample's own list for the repair, so that a sample with few
molecules, whose own list is short, is repaired like the others.

The 3' end is taken from the right-hand clip, so the reference must be in
the orientation of the transcript.

### Step 10: export (`scripts/10_export_csv.sh`, `src/l3rseq/export_csv.py`)

| | |
|---|---|
| **Does** | Writes one CSV row per molecule (SAM fields, then the tags of step 09 as columns) and a short quality report. |
| **Input** | `09_correct/{bc}/{s}/{s}_corrected.sam` |
| **Output** | `10_csv/{bc}_{s}.csv`, `10_csv/{bc}_{s}_quality_report.txt` |
| **Command** | `L3Rseq export --input <dir> --outdir <dir>` |
| **Tools** | python3 (standard library only) |

The shell script walks the samples and writes the summary numbers; the
module does the work for one sample
(`python -m l3rseq.export_csv --sam ... --csv ... --report ... --label ...`).
The CSV header has `secondary_editing_count` only when step 09 ran with
`--count-pattern`, and the three splice columns only with `--introns`. A
row whose `DS` tag step 09 had to leave out (3' end beyond position
~214,748) gets the value back from `3E` and `RC`, so every row has the
columns of the header. A SAM that cannot be exported (for example a tag that
should be a number and is not) ends the sample with a message naming file
and line; no CSV or report is left for it.

## After the pipeline

### `scripts/regions.sh`: `L3Rseq regions`
Writes a regions file (name, sequence, start, end) from a GFF3, a BED file
or coordinates; `--discover-from <run dir>` keeps the genes that have reads.

### Step 11: count (`src/l3rseq/count.py`): `L3Rseq count`
Counts molecules per region and sample from the BAMs of step 09 (or step 07
if there is no `09_correct/`). A read counts when it covers at least
`--min-frac` of the region (default 0.95; use a small value such as 0.01
for regions much longer than the reads); introns (`N` in the CIGAR) do not
count as covered. Also lists the splice patterns seen, and with
`--housekeeping` divides by that gene's count in the same sample. The two
summary tables are made by awk functions in `scripts/11_count.sh`.
**Output:** `11_count/gene_counts_all.tsv`, `{bc}_{s}_gene_counts.tsv`,
`isoform_discovery.tsv`, `gene_counts_normalized.tsv`,
`coverage/{bc}_{s}_{gene}.depth.tsv`.

### `src/l3rseq/flag_bins.py`, `src/l3rseq/bin_flags.py`: `L3Rseq flag-bins`

Marks UMI bins that are probably not molecules of their sample. Nothing is
removed: the BAM files, the CSV and the step-11 counts keep every bin.

| Mark | Rule |
|---|---|
| `copy` | Same 3' end, tail, mismatches and insertions/deletions as another bin of the same sample, where (1) that content is rare (fewer than 0.05 further bins with it expected by chance, judged from the other samples of the barcode) and (2) one bin, the parent, has at least 3 times the reads of all the others together. |
| `carryover` | Same UMI as a bin with at least 3 times the reads in another sample of the run, and the same 3' end (within 2 nt). |
| `low_reads` | Only with `--low-reads` (`flag_low_reads: true`): fewer than 1/8 of the reads that are typical for a molecule of its length in its sample. Needs no proof by content. |

| | |
|---|---|
| **Input** | `09_correct/{bc}/{s}/{s}_corrected.sam`, `04_umi/{bc}/{s}/umi_ref/umi_ref.fa` (longread-umi method) |
| **Output** | `12_flags/bin_flags.tsv` (one row per mark, with the parent bin), `bin_flags_summary.tsv` (per sample), `carryover_check.tsv`, `library_check.tsv` |
| **Command** | `L3Rseq flag-bins --input <run_dir> [--outdir <dir>] [--low-reads]`; Snakemake: `flag_bins: true` (and `flag_low_reads: true`) |
| **Options** | `--max-expected`, `--min-pool-bins`, `--copy-read-ratio`, `--read-ratio`, `--end-tolerance`, `--low-reads`, `--low-reads-ratio`, `--low-reads-window` |

Limits: copies of the common kinds of molecule (seen in every sample) cannot
be found; a sample is not tested for copies when the other samples of its
barcode hold too few bins (column `copy_test` of the summary); the marks are
a lower bound. `carryover_check.tsv` shows, per barcode, how often bins that
share a UMI across samples also share the 3' end, against shuffled partners:
where the rule holds, partners with many more reads agree far more often than
shuffling gives. See [troubleshooting](troubleshooting.md).

`library_check.tsv` describes each library (barcode) rather than single bins:
bins, reads and median reads per bin, for all bins and by 3' end in classes
of 100 nt counted from the most common 3' end, with the number of bins of 100
reads or more and their share of the reads. Median reads per bin that rise
with the 3' end mean the library preparation favoured long products; a large
share of the reads in few bins means sequencing spent on few molecules.

The third mark, `low_reads`, is off by default. The reads per bin depend on
the length of the molecule, so a bin is compared with the bins nearest to it
in length in its sample (length of the consensus sequence; at least 61
bins, all bins at the same distance together). Their typical read number is
the median of the bins that are not themselves far below it; it is found
from the read number up to which the bins hold a quarter of the reads, so
that many bins with few reads do not lower it and one bin with very many
reads does not raise it. A bin with fewer than 1/8 of the typical number is
marked. With the option, `bin_flags.tsv` has a further column
`typical_reads` and `bin_flags_summary.tsv` has `low_reads`,
`low_reads_also_copy_or_carryover`, `bins_with_any_mark`,
`typical_reads_most_common_length` and `low_reads_test` behind the columns
it always had (`bins_marked` stays the number of bins with a copy or
carry-over mark); without it the tables are as before. The mark assumes that
molecules of similar length get similar numbers of reads: read the share of
marked bins that the two other rules prove
(`low_reads_also_copy_or_carryover`) before using it on a new kind of
library. Where the typical number is about 16 or below, no bin can be marked.

`bin_flags.py` holds the rules (no file access); `flag_bins.py` reads the
run folder and writes the tables.

### `scripts/discover_introns.sh`, `src/l3rseq/discover_introns.py`: `L3Rseq discover-introns`
Looks for large deletions shared by many reads in the step-07 alignments
and writes them as candidate introns (BED and a report) for `--introns`.
Deletions of at least `--min-del-length` bases (default 50) are grouped
when start and end lie within `--boundary-tolerance` (10) of a group; a
group is written to the BED file when at least `--min-support-pct` (5) of
the reads carry it. Positions are grouped without regard to the reference
sequence name, so use it with single-sequence references.

### `scripts/setup_blast_db.sh`
Builds the two BLAST databases for step 09 in `resources/blast/`: by
default it downloads Arabidopsis TAIR10 (mitochondrial genome and cDNA);
other FASTA files can be given. No database is shipped.

### `scripts/plot_umi_bins.py`
Plots of UMI bin sizes from step 04 (run in the `analysis` environment).

### `scripts/bump-version.sh`
Sets the version in `L3Rseq`, `CITATION.cff` and `CHANGELOG.md` for a
release.

## UMI code (`longread_umi_L3Rseq/`)

Adapted from the [longread_umi](https://github.com/SorenKarst/longread_umi)
pipeline (see `ATTRIBUTION.md`).

- `scripts/umi_binning_single.sh`: step 04, longread-umi method (described
  above). Exit status 1 means the reads gave no usable UMI, 2 that a tool
  failed.
- `scripts/consensus_racon.sh`: step 05.
- `scripts/dependencies.sh`: tool names, and the options that make vsearch
  stand in for usearch.
- `longread_umi.sh`: the original command wrapper; L3Rseq calls the two
  scripts directly.

## Viewer (`igv_viewer/`)

A small Node.js web server (port 8080, this machine only unless `IGV_HOST`
is set) with three pages that share the dataset chosen with `?name=`:

| Page | Shows | Code |
|---|---|---|
| `/` | alignments of steps 07 and 09 in IGV.js | `index.html`, `js/alignment.js` |
| `/umi` | UMI bin sizes of step 04 | `umi.html`, `js/umi.js` |
| `/genes` | gene counts, isoforms and coverage of step 11 | `genes.html`, `js/genes.js` |

**Server.** `server.js` handles routing and file serving (byte ranges for
BAM files; only `.bam`, `.bai` and `.csi` are served from data folders) and
the API: `/api/datasets`, `/api/tracks`, `/api/umi-stats`,
`/api/gene-counts`, `/api/gene-coverage`, `/api/pileup`,
`/api/viewer-state`, `/healthz` (details in [api.md](api.md)). The work is
done in `lib/`:

- `lib/discovery.js`: finds datasets (folders with `07_map/` or
  `09_correct/`) and reference FASTA files.
- `lib/bam.js`: finds the BAM tracks of a dataset, reads the reference name
  from the BAM header, maps file paths to URLs.
- `lib/pipeline-stats.js`: reads the step-04 and step-11 tables.
- `lib/fasta.js`: cleans and indexes reference FASTA files at start.
- `lib/helpers.js`: file-system helpers.
- `config.js`: which folders and file endings are tracks, their labels and
  colours. `pileup.js`: a text pileup made with samtools for `/api/pileup`.

**Browser.** `js/shared.js` holds what the pages share (sample selector,
view-mode buttons, links between pages, `initDatasetPage()`); the alignment
page has its own controls and does not use the shared sample selector.
`css/shared.css` is the common style sheet. `js/dev-overlay.js` is a
development aid (the grey "DEV" button).

`scripts/patch-igv.js` applies three small patches to igv.js after
`npm install`. `inspect.js` and `screenshot.js` are command-line helpers
for looking at tracks and taking headless screenshots.

## Tests

| File | What it tests |
|---|---|
| `tests/run_tests.sh` | The pipeline on synthetic data through `L3Rseq`: steps 01-10, error cases, both UMI methods, SLAM-type counting, splicing, BLAST, gene counting, the viewer API. 247 checks; `--quick` (166 checks) is what CI runs on every push. |
| `tests/run_tests_snake.sh` | Snakemake against the dispatcher: step 09 and 11 output must be identical. |
| `tests/python/` | pytest for `src/l3rseq/` (309 tests). |
| `tests/test_shell_functions.sh` | Shell functions on their own: reference handling of step 07, `setup_blast_db.sh`, the CSV of step 10, `iterate_samples`. |
| `tests/benchmarks/` | Comparisons on whole run folders: `diff_step10.sh`, `diff_discover_introns.sh` (v1.2.3 against the Python modules), `diff_umi_consensus.sh` (every UMI bin and consensus file of two runs), `diff_step11.sh`. Not part of CI. |
| `tests/test_dispatcher.sh` | `L3Rseq` argument handling. |
| `tests/test_umic_seq.py`, `tests/test_plot_umi_bins.py` | Unit tests that need the `UMIC-seq` and `analysis` environments. |
| `igv_viewer/test_buttons.js`, `test_stress.js` | The viewer in a headless browser (Puppeteer); the stress test needs a real dataset. |
| `tests/test_docker_image.sh`, `test_bind_mount.sh` | The Docker image; run on the host, not in the container. |
| `tests/test_real_data.sh` | Checks on a run with your own data. |
| `tests/generators/` | Scripts that made the synthetic test data. |

See [testing.md](testing.md) for how to run them and for known gaps.

---

[README](../README.md) | [Adaptation](adaptation.md) | [Requirements](requirements.md) | **Code Overview** | [Development](development.md)
