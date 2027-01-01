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

Both launchers call the same step code. `tests/run_tests_snake.sh` compares
outputs on the synthetic fixtures.

| | `L3Rseq run` | Snakemake |
|---|---|---|
| Parameters | command-line flags; optional `--config-file` | a complete copy of `config.yaml` (`--configfile`) |
| Start in the middle | `--start-at N --stop-at M` | re-runs what is missing or out of date |
| Optional pre-filter (`--prefilter`) | yes | no |
| `--var` (your own list of editing sites) | yes | no (each sample's step-08 list is used) |
| BLAST in step 09 | explicit database options or YAML | explicit database options in YAML |
| Steps 11 and 12 | configured by `regions` and `flag_bins` unless `--stop-at` is given | configured by `regions` and `flag_bins` |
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
and `cutadapt_long_reads` (runs cutadapt again with a
larger buffer when a read is longer than cutadapt's 4 MB input buffer).
`begin_step` also writes the version, path and SHA-256 of racon to the log of step 05.

### `src/l3rseq/records.py`
What every result was made from, for both launchers and the single commands
([run folders](run-folders.md) describes it for the user). Everything about it is in
this one file.

- **`STEPS`** is a table with one entry for each step: its folder, the files that it
  reads from the steps before, the files that it writes, its settings (keys of
  `config.yaml`) and the files of its code.
- **A record** is a JSON file `.l3rseq/<step folder>/<barcode or sample>.<key>.json` in
  the run folder. It holds the entries of all steps up to this one (settings, identity
  of the code, checksums of the reference and the lists), and the files read and
  written with their checksums. The key is a checksum of the settings and code of all
  steps up to this one: with another setting the record of that name is not there, and
  Snakemake runs the step.
- **`begin`** is called by every step before its first change (`begin_step` in `lib.sh`).
  It compares the finished steps of the run with each other and with the files that
  the step is about to read, refuses what does not fit, takes away what is not
  finished or was made in another way, and returns the barcodes or samples to do.
- **`finish`** writes the record when a result is complete (`finish_unit` in `lib.sh`).
  What was read must still be as `begin` saw it. In between, a file
  `<barcode or sample>.unfinished` says that the step is at work.
- **`check_plan`** does the same comparison for Snakemake before it makes its plan,
  **`check_said`** compares the settings given to `--start-at` with those of the
  results, and **`check_source`** is for tools that only look at results.
- **`lock`** keeps a second command out of the run folder (`flock` on the folder itself;
  `_make_output` in `L3Rseq`). It ends with the last program of the command.

A new file or setting that decides the output of a step belongs into its entry in
`STEPS`. Nothing else has to be changed.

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
  finds the UMI between its flanking sequences with cutadapt (`umi_flank3`
  as it stands in the reads, up to `umi_flank_errors` (3) errors) and gives
  each read to the UMI read twice or more that its own UMI equals or differs
  from by one substitution (whole UMI, same strand; a read one substitution
  from two such UMIs is left out and listed in `read_binning/umi_ties.txt`).
  There is no clustering call (until v1.2.10 vsearch named the UMIs; it
  removed a few). A UMI that is one substitution from a UMI with at least
  `umi_join_ratio` (5) times its reads gets no bin of its own: its reads go
  to the bin of the larger UMI. The same holds for a UMI that is the larger
  UMI with one inserted base, when its reads show it (16 bases between the
  flanks in most of its reads, 15 in most reads of the larger UMI). A UMI is
  not joined when its reads have a clearly different length
  (`umi_join_length_tol`, 20 bases). `read_binning/umi_joined.tsv` lists
  these UMIs; `umi_join_ratio: 0` = no join, the bins of v1.2.9. See
  [troubleshooting](troubleshooting.md) for why the read numbers decide.
  The bins are written by `umi_write_bins.py`, the reads of a bin in the
  order of the reads file.
- **`umic-seq`**: the UMIC-seq scripts locate the UMI next to a probe
  sequence (`--probe`) and cluster by alignment score.

RPI files with fewer than 10 reads are skipped. A sample whose reads give no
UMI group stays in the run as an empty sample (`no_umi_bins.txt` in its
folder; a CSV with the header only); the run stops only when every sample
is empty. A tool that fails is an error.

| | |
|---|---|
| **Input** | `03_demux/{bc}/{bc}_{RPI}.fastq` |
| **Output** | `04_umi/{bc}/{s}/UMIclusterfull/` (one FASTQ per UMI bin); with longread-umi also `read_binning/umi_cluster_stats.tsv`, `umi_cluster_size_dist.tsv`, `umi_bin_size_dist.tsv`, `umi_bin_map.txt` (bin, read, positions that differ), `umi_ties.txt`, `umi_joined.tsv` (UMIs joined to the bin of a larger UMI, or kept apart by length), `umi_bin_lengths.tsv` (read lengths per bin), `umi_ref/umi_reads.tsv` (read, UMI, insert length, place of the short flank) |
| **Command** | `L3Rseq umi --input <dir> --outdir <dir> [--method longread-umi\|umic-seq] [--probe <file>]` |
| **Options** | minimum reads per UMI group `umi_size_thresh` (3), `umi_len` (15), `umi_join_ratio` (5; `--umi-join-ratio`), `umi_join_length_tol` (20), `umi_flank_errors` (3), `--umi-parallel-jobs N` (samples in parallel) |
| **Tools** | cutadapt, vsearch (counts the UMIs), gawk, python3 (longread-umi); UMIC-seq (Python) |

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
the step reports how many and lists them in `bins_no_consensus.tsv`. A bin
for which minimap2, racon or gawk fails is an error: the sample gets no
consensus file, and `bins_failed.tsv` names the bin and the reason.
In `auto` mode the driver sorts overlaps by read name and uses untrimmed
windows up to 8,000 bases. Numeric windows preserve the original order.
Runs of ten or more identical bases anywhere in the consensus get the median
length of the reads, where more than half of all reads of the bin have nothing
but the base of the run between the 12 bases on its two sides
(`src/l3rseq/homopolymer_vote.py`). `scripts/consensus_manifest.py`
checks kept bin IDs and read counts when available and reconciles the final
FASTA and no-consensus list before the result is recorded.
minimap2 runs with `-x lr:hq -f 50`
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
The image has racon 1.5.0 with a patch that leaves out alignment work which
cannot change the result (`.devcontainer/build/racon-1.5.0-bounded.patch`). racon
aligns every read to a graph of the reads before it, by filling a table with a cell for
every base and every node of the graph. The patched racon first fills only the cells
that an alignment with few differences can reach. When it finds no alignment it
allows more, in four steps. The last one takes a read with 73 wrong, 64 extra or 128
missing bases. After that it fills the whole table like the original racon. What it finds
is what the original finds:

- It saves time when the reads of a bin are alike, most of all in deep bins. In a PacBio
  HiFi run step 05 took a fifth of the time for the gene with the deepest bins, and
  0.4 to 0.9 of the time for one sample of each of the five other genes.
- It can cost time when the reads differ much, because the steps come on top of the
  whole table: up to 1.2 times the time for reads with 20% errors, 1.6 times when
  every read has more than 64 extra bases. Long reads (5,000 bases) gain nothing
  from 3% errors on.
- When a match scores more than two gaps cost (`--racon-args "-m 17"`; step 05 has 8
  and -8) the whole table is always used. On amd64 the original racon can leave the
  range of its numbers there, and its results, right or not, are kept.

racon's log of a bin (`racon.err`, with `--keep-intermediates`) says how many alignments
were found each way.

| | |
|---|---|
| **Input** | `04_umi/{bc}/{s}/UMIclusterfull/` |
| **Output** | `05_consensus/{bc}/{s}/consensus_{s}.fa` (headers `>umi<N>bins;ubs=<reads in bin>`), `runs_set_to_read_median.tsv` (runs of one base that were changed), `runs_left_open.tsv` (runs left as racon wrote them, with the reason), `ends_set_to_reads.tsv` (first and last bases that were changed); `bins_no_consensus.tsv` and `bins_failed.tsv` when they have rows |
| **Command** | `L3Rseq consensus --input <dir> --outdir <dir>` |
| **Options** | `--rounds`, `--preset` (`lr:hq -f 50`: minimap2 preset, then further minimap2 options), `--racon-args`, `--window` (`auto`, or a number of bases: 500 = v1.2.10), `--no-run-vote`, `--threads` |
| **Tools** | minimap2, racon, gawk, xargs, python3 |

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

Maps the sequences to the reference. Only mapped primary alignments count
as molecules. The full alignment files retain split and secondary hits. A reference with Windows line endings or without index is
fixed, in a copy under `<outdir>/reference/` if the original cannot be
written to. The sequences that the first pass leaves unmapped (short ones
with many mismatches: `lr:hq` needs three exact 19-base seeds) are mapped a
second time with shorter seeds (`map_second_pass`); their records are put
into the same SAM file, marked `XP:i:2`. The records of the first pass stay
as they are.

| | |
|---|---|
| **Input** | `06_extract/{bc}/{s}/{s}_extracted_trimmed.fa`, reference FASTA |
| **Output** | `07_map/{bc}/{s}/{s}_aligned.sort.bam` (all alignments), `{s}_primary.sort.bam` (primary only), `{s}_mapped_only.sam`, flagstat files, `{s}_mapping_counts.tsv` (sequences, mapped in the first and second pass, unmapped, empty), `{s}_second_pass.tsv` |
| **Command** | `L3Rseq map --input <dir> --outdir <dir> --ref <file> [--preset <str>] [--second-pass <minimap2 options, "" = off>]` |
| **Tools** | minimap2 (`lr:hq`), samtools |

### Step 08: variants (`scripts/08_variants.sh`)

Finds positions that differ from the reference in a share of the molecules
and keeps those matching the editing pattern.

| | |
|---|---|
| **Input** | `07_map/{bc}/{s}/{s}_primary.sort.bam`, reference FASTA |
| **Output** | `08_variants/{bc}/{s}/variants.vcf`, `observed_variants.txt` (one `<position><ref><alt>` per line, prefixed by contig and tab for multiple contigs) |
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
| `SC` | mismatches of `--count-pattern` after any explicit exclusions (only if given, e.g. `TC` for 4sU labelling) |
| `NC` | other mismatches |
| `mL` | length of the reference span |
| `VR` | list of all mismatches |
| `SJ`, `SI`, `IR` | splice pattern, introns spliced, introns retained (only with `--introns`) |

| | |
|---|---|
| **Input** | `07_map/{bc}/{s}/{s}_mapped_only.sam`, `08_variants/{bc}/{s}/observed_variants.txt`, reference FASTA |
| **Output** | `09_correct/{bc}/{s}/{s}_corrected.sam`, `{s}_corrected.sort.bam`; with BLAST also `{s}_chimeric_rightclip.sam` / `.sort.bam` (reads set aside; none with `--keep-chimeric`) and the BLAST queries and results; with `--repair-indel-pairs` also `{s}_indel_repair.tsv` (the repaired reads) |
| **Command** | `L3Rseq correct --input <dir> --outdir <dir> --ref <file> --pattern CT` |
| **Options** | `--var`, `--count-pattern`, `--exclude-conversions`, `--repair-indel-pairs` (4sU runs: re-read insertion + deletion pairs made by a conversion next to an editing site, see [troubleshooting](troubleshooting.md)), `--restore-clipped-ends` (4sU runs: put back molecule ends that the aligner clipped at a conversion; tags `r5` / `r3`, table `{s}_restored_ends.tsv`), `--keep-chimeric` (reads with a cDNA hit stay in the output, marked `TL:i:2`), `--introns` (BED file or `start-end,...`), `--clip-thresh`, `--blast-db`, `--blast-db2` |
| **Tools** | pysam; blastn if databases are given |

The algorithm is in modules without file access, each with its own tests:
`cigar.py` (parse and rebuild CIGAR strings), `walk.py` (the walk into the
clip), `variants.py` (mismatch list and counts), `splice.py` (introns: D to
N, spliced/retained), `tags.py` (the tags above), `indel_pairs.py` (the
optional indel-pair repair for 4sU runs). `blast.py` runs blastn;
`tail_correct.py` reads and writes the files.

Step 09 reports separate denominators for shared editing sites. Indel
repair uses nonempty lists. Optional restoration includes empty lists in
the denominator. Review the baseline alignment, changes and notes in
`{s}_restored_ends.tsv`. Forward `r3` includes the ordinary clip walk and
`r5` excludes indel repair. Reverse `r5` and `r3` are −1. The reported right
end corresponds to a molecular 3′ end only in the forward orientation.
Keep the `.schema.json` file with each corrected SAM for step 10.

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
| **Command** | `L3Rseq flag-bins --input <run_dir> [--outdir <dir>] [--low-reads \| --no-low-reads]`; both launchers: `flag_bins: true` (and `flag_low_reads: true`, `low_reads_span`, which the command by itself reads too) |
| **Options** | `--max-expected`, `--min-pool-bins`, `--copy-read-ratio`, `--read-ratio`, `--end-tolerance`, `--low-reads`, `--no-low-reads`, `--low-reads-ratio`, `--low-reads-span`, `--low-reads-window` |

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
the length of the molecule, so a bin is compared with the bins of its sample
on the same reference within `low_reads_span` bases of its length (default 25). Where these
are fewer than 61, the nearest further lengths are added, all bins at the
same distance together. The level of the molecules is the read number up to
which these bins hold a quarter of their reads, so that many bins with few
reads do not lower it and one bin with very many reads does not raise it;
the typical read number is the median of the bins with at least 1/8 of that
level. A bin with fewer than 1/8 of the typical number is marked. (Until
v1.2.10 the bins of the same length came first and the typical number was
recomputed until it no longer changed; both could flip the marks of many
bins when one bin changed.) With the option, `bin_flags.tsv` has a further column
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
release. It also shows the image tag of the Bayes dev container, which is to
be reviewed when the new image is published
(`.devcontainer/claude-code-bayes/README.md`).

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

[Testing](testing.md) says how to start them and what runs on GitHub.

| File | What it tests |
|---|---|
| `tests/run_tests.sh` | The pipeline on synthetic data through `L3Rseq`: steps 01-10, error cases, both UMI methods, SLAM-type counting, splicing, BLAST, gene counting, the viewer API, and the three files below. 399 checks, 310 of them with `--quick`. |
| `tests/known_molecules/` | A library in which every molecule is known, through steps 01-12 with both launchers (TEST 10). |
| `tests/test_settings.py` | Every setting of `config.yaml` reaches its step, with both launchers (TEST 11). |
| `tests/test_regions.sh` | The table of `L3Rseq regions` from each kind of input (in TEST 8). |
| `tests/run_tests_snake.sh` | Snakemake against the dispatcher: the output of steps 09, 10 and 11 must be identical. |
| `tests/python/` | pytest for `src/l3rseq/` and the Python scripts of steps 04 and 05. |
| `tests/test_run_folders.py` | A small library through both launchers in every supported use of a [run folder](run-folders.md), and what is refused. The tables must be those of a run made in one go. |
| `tests/test_input_audit.py`, `test_launcher_audit.py`, `test_mapping_audit.py` | Damaged, empty and misnamed input of steps 01 to 03; options of both launchers; alignments of step 07. |
| `tests/test_step05_failures.sh` | Step 05 with tools that fail. |
| `tests/test_shell_functions.sh` | Shell functions on their own: reference handling of step 07, `setup_blast_db.sh`, the CSV of step 10, `iterate_samples`. |
| `tests/benchmarks/` | Comparisons on whole run folders: `diff_step10.sh`, `diff_discover_introns.sh` (v1.2.3 against the Python modules), `diff_umi_consensus.sh` (every UMI bin and consensus file of two runs), `diff_step11.sh`. Not run on GitHub. |
| `tests/light_conda/` | A conda that changes the environment without starting Python, for tests that start the launchers very often. |
| `tests/test_dispatcher.sh` | `L3Rseq` argument handling. |
| `tests/test_umic_seq.py`, `tests/test_plot_umi_bins.py` | Unit tests that need the `UMIC-seq` and `analysis` environments. |
| `igv_viewer/test_buttons.js`, `test_stress.js` | The viewer in a headless browser (Puppeteer). The stress test uses a run of TEST 10, or the largest dataset that the viewer shows. |
| `tests/test_docker_image.sh`, `test_bind_mount.sh` | The Docker image; run on the host, not in the container. |
| `tests/test_real_data.sh` | Checks on a run with your own data. |
| `tests/generators/` | Scripts that made the synthetic test data. |

See [testing.md](testing.md) for how to run them and for known gaps.

---

[README](../README.md) | [Adaptation](adaptation.md) | [Requirements](requirements.md) | **Code Overview** | [Development](development.md)
