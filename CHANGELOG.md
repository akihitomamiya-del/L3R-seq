# Changelog

All notable changes are documented here.

## [Unreleased]

### Dev containers

- The Bayes container is built on the image of v1.3.0. Its `bayes` environment
  is unchanged. `check-bayes-env.sh` now also checks the pipeline tools: the
  versions that the Dockerfile fixes, and the patched racon. Its README has a
  checklist for a rebuild, and `scripts/bump-version.sh` reminds of the image
  tag at every release.

### Tests on GitHub

- Pull requests and releases run the same tests (`.github/workflows/test.yml`).
  A release tested its new image with the small suite only: no Snakemake, no
  Python tests and no run folders. `:latest` now moves when everything has
  passed on amd64 and on arm64.
- Every failure counts, also one of shellcheck, which now reads the scripts of
  steps 04 and 05 too. A pull request that changes what the Dockerfile compiles
  or installs builds the image and tests it as its users start it
  (`tests/test_docker_image.sh`), without publishing it.
- The Snakefile reads conda's shell functions from `L3RSEQ_CONDA_SH` when it is
  set. Only tests set it (`tests/light_conda`). Results do not change.

### Tests

- Libraries in which every molecule is known (`run_tests.sh --test known`): up
  to 641 made-up molecules with real genes, edited sites and read errors go
  through steps 01 to 12 with both launchers and four sets of settings. Each
  must come back as it was put in, or be gone. The results can be looked at in
  the viewer, which is now also tested with them.
- 43 settings of `config.yaml` get another value than the shipped one, which
  must reach their steps with both launchers (`--test settings`). A new setting
  that is in none of the lists of this test stops it.
- `L3Rseq regions` is compared with tables written by hand, and the tables of
  steps 10 and 11 of both launchers must be identical. Several older checks
  compare exact values instead of ranges.
- `run_tests.sh` counts every check of the scripts that it starts, and a script
  that ends too early is a failure. It stops when the test named with `--test`
  does not exist. It passed with 0 checks.

## [1.3.0] - 2026-12-31

This release changes which reads form a molecule, how the consensus is
polished, and which alignments contribute to counts. Reprocess all comparison
groups with the same settings. Start from the raw reads (step 01) in a
**fresh output directory**. A config file of v1.2.10 still works, but the
settings that it does not have get the new defaults. Preserve your prior run,
its configuration, references, software versions and any conversion mask.
With `L3Rseq run`, use `--keep-intermediates` for an auditable rerun;
Snakemake keeps these files. See the
[troubleshooting guide](docs/troubleshooting.md) for controls and limits.

### Molecule identity and consensus

- Step 04 uses the observed 3′ flank ending in `AAGGA` with three errors
  (`umi_flank3`, `umi_flank_errors`). Old YAML with the historical default
  ending in `AAGGC` migrates to this value. For an intentional C ending, set
  `umi_flank3_literal: true` or supply a literal CLI flank. Check retained
  reads on each library.
- Longread-UMI groups exact sequences without the previous vsearch pass,
  which could drop a molecule whose UMI is a shifted copy of another one
  (short repeats). New: a UMI with one inserted base joins its original when
  the flanks of its reads show the extra base and the abundance ratio
  (default five) is met. UMIs whose reads clearly differ in length are no
  longer joined (`umi_join_length_tol`, 20 bases); `umi_joined.tsv` lists them
  with the status `kept_apart`. The bin writer preserves input order and
  checks identifiers and staged files.
- A sample without UMI bins stays in the run, with a CSV that has only the
  header. Until now `L3Rseq run` left it out and Snakemake stopped. Step 04
  fails when a tool fails or when no sample has bins. With `umic-seq`, samples
  with few different UMIs (fewer than 25 groups in the threshold test) could
  end in an error until now.
- Step 05 selects seeds in batches. Automatic polishing
  (`consensus_window: auto`, the default) orders overlaps by read identifier,
  extends overlaps to both ends of the seed read where the leftovers are
  alike, and uses an untrimmed window up to 8,000 bases.
  **Expect more molecules, above all long ones:** with the defaults of v1.2.10
  racon cut the ends of molecules whose reads are longer than about 1,000
  bases. Where the primer was cut, step 06 discarded the molecule: 113 of 742
  in this project's test data. (Runs with `--racon-args "--no-trimming"` had
  kept them.) Extra bases that racon added near multiples of 500 are gone too.
  Until now wrong bases of the seed near an end could stay whatever the other
  reads had: nearly always in the last 20 bases, and up to about 100 bases from
  the end when the seed had several errors there. They looked like editing
  sites or conversions: 44CT in the test data was one. The undivided window
  costs processor time: 48 hours of one core for the six genes of a PacBio
  HiFi run, against 44 with the defaults of v1.2.10 and 33 with v1.2.10 and
  `--racon-args "--no-trimming"` (by gene 0.7 to 2.9 times the time with the
  defaults).
- The image compiles racon 1.5.0 from source with a small patch
  (`.devcontainer/build/racon-1.5.0-bounded.patch`; `racon --version` says
  `1.5.0-bounded`). It leaves out alignment work that cannot change the
  result: step 05 gave the same consensus for all six genes of that run. It was
  about five times faster for the gene with the deepest bins and 1.1 to 2.4
  times for samples of the others. Reads with many errors gain nothing
  ([code overview](docs/code-overview.md)). The hours above are with the
  original racon 1.5.0, which still works. The log of step 05 names the racon
  that was used, and the image has the licences of racon and its libraries.
  On arm64 (Apple silicon) racon had other versions of these libraries until now.
  Whether that changes a consensus there has not been tested.
- Runs of at least ten identical bases get the middle length of the reads
  (`consensus_run_vote`, on by default), before primer extraction. racon
  writes them longer than the reads have them, by 1.4 bases on average for runs
  of 20 to 39 and by 16.8 from 150 on. More than half of all reads of the bin
  must have nothing but the base of the run between the 12 bases on its two
  sides. The vote changes lengths only: no other base is written into a run or
  taken out of one. racon loses such bases in long tails (A21 C A13 C A38): in a
  PacBio run at 59% of the places of 80 bases or more where most reads have
  them. A run that racon wrote with other bases inside keeps the lengths of all
  its parts. All runs that stay as racon wrote them are listed in `runs_left_open.tsv`
  with the reason, the changed ones in `runs_set_to_read_median.tsv`. Each read
  has one strand for all its runs and both its ends.
- After the vote, step 05 begins and ends a sequence with the bases that more
  than half of its reads, and at least three, have there
  (`ends_set_to_reads.tsv`). racon dropped the first base of the primer in some
  molecules and kept an extra one of the seed read in others.
- Failed enumeration, seed generation, polishing or publication stops the
  step. The bins must be those in the table of step 04, and each one needs a
  sequence or an entry in `bins_no_consensus.tsv`. Keep the bins to change
  settings of step 05. For a historical polishing comparison, use a numeric window
  of 500, the original Racon arguments and `consensus_run_vote: false`
  on identical ordered input.

### Alignments, variants and molecule counts

- Step 07 remaps nonempty unmapped sequences using shorter seeds by
  default. Set `map_second_pass: ""` to disable it. Check specificity on
  your reference. The full alignments preserve split records and mark
  rescues with `XP:i:2`. For provenance after correction, join the
  per-sample `*_second_pass.tsv` by read name. Mapping checks every input
  ID and rejects `--eqx` and `--sam-hit-only`. Step 07 also writes a
  mapping count table. Only mapped primaries contribute to the molecular
  analysis, including variant depth, tail correction, coverage and export.
  Until now each further part of a split read (a supplementary alignment) was a
  row of its own in the CSV, so that one molecule was listed more than once.
  Gene counts left these parts out already.
- Step 08 disables LoFreq's strand-bias filter by default for directional
  libraries. Use `lofreq_strand_filter: true` to request the old filter.
  Multi-contig sites now include the contig and a tab before the site.
  Rebuild old position-only lists for multi-contig analyses. Use a
  single-contig reference for intron annotations.
- The new option `restore_clipped_ends` (`--restore-clipped-ends`) puts back
  molecule ends that the aligner clipped at a conversion. It is off by
  default. Its conversion walks require non-A support and respect annotated
  introns. Inspect the baseline and changes in `*_restored_ends.tsv`.
  Molecular end restoration on reverse alignments is unsupported. The
  optional `exclude_conversions` file masks established natural
  substitutions in SC and conversion support. The raw mismatch list remains
  available for review.
- Both launchers use BLAST only with explicit database settings (`blast_db`,
  `blast_db2`). Until now `L3Rseq run` and `L3Rseq correct` also used the
  databases in `resources/blast/`, when these had been built. Without BLAST,
  chimeric reads stay in the tables. Invalid databases and failed searches
  stop the step. Successful retries retire obsolete chimeric alignments. An
  incomplete correction blocks export, counts from corrected BAMs and flags
  until step 09 succeeds. Keep `*_corrected.schema.json` with its SAM for
  consistent CSV columns on empty samples. Quality reports use the
  configured editing pattern.
- `L3Rseq run` now follows `regions`, `skip_correct` and `flag_bins` of the
  config file, like Snakemake. Until now it ignored them: with
  `skip_correct: true` it made the CSVs all the same. An explicit `--stop-at`
  leaves out the counts and the flags. `skip_correct: true` requires `regions`
  and counts the mapped reads.
- The optional `low_reads` mark takes the typical read number from the bins
  within 25 bases of the length (`low_reads_span`), so its marks differ from
  those of v1.2.10. Marks leave counts intact.

### Run folders

- An output folder holds one run: one set of raw reads, one configuration, one
  version of the pipeline. **Use a fresh output folder for anything else.**
  [Run folders](docs/run-folders.md) lists what can be done in such a folder and
  what the messages mean.
- Every finished result has a record in the hidden folder `.l3rseq` of the run: the
  settings and the code of its step and of all steps before it, and checksums of
  what was read and written. Before a step changes anything, the records are
  compared with the files. A single command (`export`, `count`, `flag-bins`, ...)
  compares what it reads, the steps before and its own output; only the complete
  workflows notice missing or damaged tables of other steps. What is missing
  or was not finished is made. `L3Rseq` also makes a changed result of its own
  steps again, without a message; Snakemake refuses it. A changed file that a
  step only reads, and what belongs to another run or does not fit the steps
  before it, is refused with a sentence that says what to do.
  Until now `--start-at N` took what was there, and Snakemake went by names and
  time stamps. A step that was stopped or repeated alone, other raw reads, or a
  copied folder could end in tables of other molecules with exit status 0.
- The same command continues a run that was stopped, with both launchers, also
  when the other one began it. With another setting it repeats the steps
  concerned and those after them. Other raw reads are refused.
- `--start-at N` goes on in the run folder. Give this folder as `--input` too:
  until now the raw reads could stay there. With `--input <other run>` it starts
  from the results of that run, which is only read. Settings given for the steps
  before N must be those that the results were made with.
- **Results of v1.2.10 and earlier and of other programs have no records.** They
  are refused from step 5 on. `L3RSEQ_UNCHECKED_INPUT=1` takes them as they are,
  into another output folder. Reads that were joined, trimmed or demultiplexed
  elsewhere are taken without the switch, with a note.
- One command at a time works in a run folder. A file that changes while a step
  reads it is an error. Results are replaced, never written over or through a link.
- BLAST databases are compared by their sequences, not by path or name.

### Launchers

- Before the first step `L3Rseq run` reports a reference, RPI list (also that of
  one barcode), probe or list of regions that is not there, wrong numbers for the
  UMI join, and an output path with a space (steps 04 and 08 cannot work there).
- `--start-at 08` and `09` work, and step numbers outside 1 to 10 are errors.
  `--prefilter` works with `--start-at 4`, where it was ignored until now.
  Without step 4 it is an error, and so is an input folder without any sample.
- `skip_correct` refuses an output folder with results of steps 9 to 12.
- `L3Rseq correct` with a new output folder uses the `08_variants` beside its
  input. Without any list of sites it stops. Until now it left the 3' ends and
  edits of the molecules uncorrected and ended with status 0.
- `--ref <(zcat ref.fa.gz)` and other pipes are errors for files that are read
  more than once. The first sample read it all; `map` and `filter` then mapped
  every other sample to nothing and ended with status 0.
- `concat_prefix` of the config file is used by `L3Rseq run` and `L3Rseq concat`
  too. `flag-bins` as a command of its own reads `flag_low_reads` and
  `low_reads_span` (`--no-low-reads`: without this mark), `umi` reads `umi_method`
  and `umi_probe`. `correct` reads `count_pattern`, `introns`,
  `repair_indel_pairs`, `keep_chimeric` and the BLAST databases, which it ignored
  until now.
- RPI lists per barcode (`..._B01.fasta`) work for `.fa` and compressed files as
  well; a missing list is an error. RPIs with "unclassified" in their name are no
  longer skipped. Snakemake also processes RPIs that are not called
  `RPI_<number>` (letters, digits, `_`, `.` and `-`). Until now it left them out
  without a message.
- The raw reads may lie in the run folder itself. The second run took `01_concat`
  for a barcode, so that every sample was there twice. Files like
  `._reads.fastq.gz` that macOS writes are ignored.
- A reference or index that is a link, or has a second name elsewhere, is never
  written to; a copy is used.
- `L3Rseq count` stopped when the path had both a `'` and a `$` in it. Where a
  decimal comma is usual, two of its tables had 1,000 for a ratio of 1.

### Operations

- Step 01 avoids a second decompression for read totals. Trim and demux
  honour the job's thread settings. Extraction uses one cutadapt core.
  Step 04 puts the bins in place with hard links, and copies them where the file
  system has none.
- The folder `unclassified` of MinKNOW is left out with a message by both
  launchers. So are input folders without reads under Snakemake, which used
  to stop. An output folder may itself be a link.
- Step 11 first removes the tables that it wrote in an earlier run, and no
  others. A normalised table of a run with `housekeeping` used to stay next to
  new counts without it.
- The scripts in `examples/` work with an absolute `OUTDIR`. Two of them keep
  the results of steps 01 to 03 in a folder of their own (`<OUTDIR>_reads`).
- The instructions for Claude Code in the dev containers are shorter. Their
  template is now `.devcontainer/claude-code/CLAUDE.template.md`.
- A message of step 05 (no bins and no consensus) and three of `count` lacked the
  word `ERROR`: a search of the log for it missed them.
- The image also has the UMI scripts at their path in the repository
  (`/workspace/longread_umi_L3Rseq`, a link to the installed ones).
  `tests/test_docker_image.sh` failed without it, because the tests call these
  scripts directly.

## [1.2.10] - 2026-12-25

### Fixed
- **Step 04 counted a molecule twice when its UMI had been changed by one
  base in some of its reads** (`longread-umi` method). A changed UMI that was
  read once was given to its original all along. A changed UMI that was read
  twice or more became a UMI reference of its own and a bin of its own. The
  clustering of step 04 (`vsearch -cluster_fast -id 0.90`) was meant to join
  such UMIs and does not: vsearch wants all 8-base words of a 15-base UMI in
  the other UMI, and a substitution changes at least one (it joined 10 to 40
  of 160,000 to 990,000 UMIs per gene, UMIs with a run of one base or a
  repeat; the comment in the script said "allows 1bp mismatch").
  Now a UMI that is one substitution from a UMI of the same sample with at
  least `umi_join_ratio` times its reads (default 5; `--umi-join-ratio` for
  `L3Rseq run` and `L3Rseq umi`) gets no bin: its reads go to the bin of the
  larger UMI, also through a chain of such UMIs. A UMI whose larger
  neighbours lead to two or more bins is left out; its reads, and reads one
  substitution from it, are listed in `read_binning/umi_ties.txt`. No read
  leaves the record, and a bin that is neither joined nor the target of a
  join keeps exactly its reads. `read_binning/umi_joined.tsv` lists the
  joined UMIs, `umi_cluster_stats.tsv` their number. `umi_join_ratio: 0`
  switches the join off.
  The read numbers decide because two different molecules can carry UMIs one
  substitution apart, about ten times as often as an even base mix would
  give (the UMIs are 45-47% A; measured between the genes of one sample);
  such pairs have similar read numbers. A tolerant clustering without that
  condition would merge them.
  Measured on four genes of a PacBio run (81 samples each): 1,321 / 1,417 /
  1,185 / 15,320 UMIs are joined (1.5 / 0.7 / 0.2 / 5.6% of the UMIs read
  twice or more), of which 14 / 49 / 167 / 93 are expected to be unrelated
  molecules; 1 / 2 / 1 / 41 UMIs are left out. In 39 to 64% of the joined
  UMIs the changed base is the one next to the long flank.
  One gene run again from step 04 (85,690 bins before): with
  `umi_join_ratio: 0` every file of steps 04 to 12 equals the v1.2.9 output.
  With the join, 1,322 bins are gone; the 83,101 bins that are neither joined
  nor the target of a join are the same files, with the same consensus and
  the same rows in the step-10 tables; the 1,267 target bins hold their own
  reads, the 6,688 reads of the joined UMIs and 45 reads that had been tied
  between a UMI and its variant. Of the target molecules 1,252 of 1,262 have
  the same row in the step-10 table (apart from the read number in the name);
  10 differ by one or two bases (the length of a tail or of another run of
  one base, in 2 the count of edited sites). The tables have 71,858 rows
  instead of 73,172.
  To correct an earlier run, run again from step 04. Bin names do not shift.
  Note for run folders made with an earlier version: the Snakemake rule of
  step 04 has a new parameter, so Snakemake started with this version in the
  working folder of such a run plans steps 04 to 10 again for every sample
  and would replace the old output. Do not start it there unless that is
  wanted; give `--rerun-triggers mtime` to add a later step only, and write
  `umi_join_ratio: 0` into the config of a run that must stay as it was
  made. See `docs/troubleshooting.md`.

### Added
- **`L3Rseq flag-bins --low-reads`: a third mark, `low_reads`** (Snakemake:
  `flag_low_reads: true` together with `flag_bins: true`; off by default). A
  bin with fewer than 1/8 of the reads that are typical for a molecule of
  its length in its sample is marked; nothing is removed. In libraries where
  molecules get tens to thousands of reads, most such bins are copies that
  the marks `copy` and `carryover` cannot prove (the consensus of two or
  three reads differs by a base, or the content is too common to test). The
  typical number is taken per length, from the bins nearest in length in the
  sample (at least 61), as the median of the bins that are not themselves
  far below it; length is the length of the consensus sequence, so the rule
  is the same for every gene. It does not depend on the order of the bins.
  Where the typical number is about 16 or below, no bin can be marked.
  With the option `bin_flags.tsv` gets the column `typical_reads` and
  `bin_flags_summary.tsv` gets `low_reads`,
  `low_reads_also_copy_or_carryover`, `bins_with_any_mark`,
  `typical_reads_most_common_length` and `low_reads_test` behind the columns
  it had, which keep their meaning; without it all four tables of step 12
  are as before.
  Checked on five genes of a PacBio run with 4sU label (a labelled molecule
  is recognised by its conversions): 61 to 86% of the marked bins that can
  be tested are copies of a larger bin, against 0.4 to 7% of the unmarked
  ones; 8 to 2,406 of these copies per gene are missed by the two other
  marks. The mark is given to 1% (*nad6*, about 13 reads per molecule) to 69%
  (*cob*, about 1,800) of the bins. See `docs/troubleshooting.md`.

### Changed
- **Step 05: the default minimap2 setting is `lr:hq -f 50`**
  (`consensus_preset`; was `lr:hq`). A UMI bin with hundreds or thousands of
  reads of a molecule with a poly(A) tail of several hundred bases kept one
  core busy for minutes to hours, in every polishing round, while the other
  cores of the job waited: in a single-base run every position is the same
  seed, and minimap2 paired every position of the tail in a read with every
  position of the tail in the seed sequence. `-f 50` leaves out seeds that
  occur more than 50 times in the seed sequence (a single-base run of 69
  bases or more). Measured on three bins of a PacBio run, one core: 701 reads
  with a tail of 636 A's 584 s -> 2.1 s; 416 reads with 332 A's 292 s ->
  0.6 s; 1,731 reads with 221 A's 21 s -> 5 s; the same consensus each time.
  Seed sequences without such a run are processed exactly as before (50 is
  the lower limit of the preset as well). Checked on whole runs: all 203,480
  consensus sequences of two genes of a PacBio HiFi run are the same (330 of
  them with such a run); of 196,028 Nanopore consensus sequences of two runs
  one differs, in the length of its tail (70 instead of 78 A's; its four
  reads show 42 to 78). The preset string may hold further minimap2 options;
  step 05 prints the setting it uses. A bin that gives no consensus with
  such options is polished again with the preset alone, so they cannot cost
  a molecule (needed in made-up bins of 4 reads with 6% errors, where the
  few error-free seeds outside the tail do not place the reads; in none of
  the real bins). A config file written for an earlier version keeps its own
  `consensus_preset` line: add ` -f 50` there. See `docs/troubleshooting.md`.
- **Snakemake: building the job graph no longer reads every demultiplexed
  FASTQ.** To leave out RPI files with fewer than 10 reads, the Snakefile
  counted every line of every file in `03_demux/`, several times each time
  the job graph was built (at the start, after each demultiplexing job, in
  every dry run). Now it reads the first 40 lines of a file, as step 04
  does. Same samples as before. Measured on two finished runs with 14 GB of
  demultiplexed reads each: a dry run took 10.6 s and 9.5 s, now 0.5 s; for
  a run of 119 GB it was minutes.

## [1.2.9] - 2026-12-09

### Fixed
- **Step 04 put some reads into a UMI bin whose UMI they do not carry**
  (`longread-umi` method). Reads were given to bins by mapping the UMI of
  every bin with BWA onto all extracted UMIs, written one after the other.
  BWA also reported places that begin in one read's UMI and end in the next
  read's, and the pipeline did not check that a hit lay inside one UMI: the
  read in which such a hit began joined a molecule it does not belong to.
  When the best hit of a bin's UMI lay across such a border, the UMI was
  flagged unmapped and lost all its hits, and the reads with exactly that UMI
  got no bin. Hits with a gap and hits on the other strand were accepted too.
  Now a read joins the bin whose UMI its own 15 bases equal, or else the only
  bin one substitution away; a read one substitution from two or more bins is
  left out and listed in `read_binning/umi_ties.txt`. Only the same strand
  counts, in the clustering as well (vsearch `-strand plus`): cutadapt has
  already turned every read the same way, so a UMI read backwards on the
  other strand belongs to another molecule. One base missing or added inside
  the UMI is not accepted. BWA is no longer used; `umi_map.sai` and
  `umi_map.sam` are no longer written.
  Measured on two genes of a PacBio HiFi run (128 libraries, 4.1 million
  reads in 494,207 bins of two or more reads): with v1.2.8, 18,551 reads
  (0.45%) sat in a bin whose UMI differs from theirs by more than one
  substitution; 16,913 bins held at least one such read and 207 bins
  consisted of them by half or more; 362 bin UMIs had lost their hits (1,714
  reads without a bin). With the fix 17,580 reads leave their bin, 1,149 move
  to another and 1,728 get one; 413 bins of two or more reads are new and 2
  are gone. In most bins the other reads outvote a foreign read: 3,146
  consensus sequences and 838 rows of the step-10 tables change (of 491,157),
  409 rows are new and 11 are gone. The rows that matter are small bins made
  of unrelated reads, which had been reported as molecules that do not exist.
  In 60 Nanopore libraries of four earlier runs (step 04 only) 0.5% fewer
  reads are in a bin and there are 0.6% fewer bins of three or more reads
  (329,094 instead of 331,120).
  To correct an earlier run, run again from step 04. Bin names
  (`umi123bins`) shift in a few samples, because clusters are numbered by
  size: match the bins of two runs by UMI sequence (`umi_ref/umi_ref.fa`).
  See `docs/troubleshooting.md`.

## [1.2.8] - 2026-12-08

### Added
- **Step 09 can keep chimeric reads and mark them** (`keep_chimeric: true`,
  `--keep-chimeric` for `L3Rseq run` and `L3Rseq correct`; off by default). A
  read whose 3' clip is found in the cDNA database (the reverse transcriptase
  switched onto another RNA) is set aside by default and is in no later
  table. With the option it stays in the corrected BAM and the CSV, corrected
  like any other read, and carries `TL:i:2` (`translocation` column of the
  CSV; 1 is still a clip found in the organelle database). No
  `*_chimeric_rightclip` file is written then. An analysis that decides about
  chimeras itself needed a second run of steps 09-10 without BLAST to get
  these rows; with the option one run gives them. Checked on the two 4sU genes
  of a PacBio run (128 libraries): without the marked rows every CSV equals
  the table made with BLAST (2,726 rows marked), and with the mark set to 0
  every CSV equals the table made without BLAST, row for row. Step 11 counts
  the kept reads as molecules of the gene. The viewer shows them as a third
  group when reads are coloured or grouped by `TL`.

## [1.2.7] - 2026-12-08

### Fixed
- **Step 04 lost about a fifth of the molecules when it read the UMI**
  (`longread-umi` method). The UMI was cut out by cutadapt as the stretch
  between the long flank and the 5-base flank (`-g "LONG...SHORT" -e 0.2`,
  kept only when 15 bases long). cutadapt takes the first place where the
  short flank fits with one error. When the UMI itself contained such a
  place, the stretch came out shorter than 15 bases and the read was dropped.
  All reads of a molecule carry the same UMI, so the whole molecule was lost.
  Which UMIs are affected depends on their sequence only, not on the RNA: the
  loss lowered the yield and did not select molecules by 3' end, editing or
  label. Now cutadapt removes the long flank only; the UMI is the 15 bases
  that follow, and the short flank must stand right behind them (one
  substitution, or one base missing or added, is allowed, so that every read
  that got a UMI before gets the same one). Measured: in a PacBio run of 128
  libraries 21% of the UMIs seen in two or more reads had been lost; with the
  fix two genes of that run give 27% more molecules, and 99.8% of the earlier
  molecules come back with the same position, 3' end, tail and mismatches.
  In five Nanopore libraries 29-36% more reads get a UMI. Outputs of earlier
  versions are valid but hold fewer molecules; to recover them, run again from
  step 04. Molecule counts of runs made before and after this fix cannot be
  compared directly. With noisy reads a bin can also gain a read whose UMI
  had been dropped, which can change its consensus slightly (in the test
  fixture 5-12 of about 110 molecules per sample).
- **Step 04 joined unrelated UMIs that contain a run of one base.** vsearch
  masks low-complexity sequence by default before it clusters (a run of about
  eight T's is enough), and two masked UMIs could then count as identical.
  The reads of such a UMI were mostly lost; a few went into a neighbouring
  bin. Clustering now runs with `-qmask none`. In the run above this
  concerned 219 UMIs of two or more reads out of about 388,000.
- **Step 04 QC table: `total_reads` was the number of reads with a UMI**, the
  same number as `umis_extracted`, so the loss above could not be seen and
  the viewer's "Yield %" was too high. `total_reads` in
  `umi_cluster_stats.tsv` is now the number of reads given to cutadapt.

## [1.2.6] - 2026-12-03

### Added
- **Step 09: repair of insertion + deletion pairs made by 4sU conversions
  next to editing sites** (`repair_indel_pairs: true`, `--repair-indel-pairs`;
  off by default). Where an editing site has a U next to it, a molecule that
  is edited at the site and has that U converted reads like the reference
  shifted by one or two bases, and minimap2 writes an insertion plus a
  deletion instead of mismatches. The edited sites then read as unedited or
  deleted and the conversion is lost, more often the more conversions a
  molecule carries, which looks like an effect of labelling on editing. With
  the option, step 09 re-reads such a stretch without gaps and keeps the new
  reading only if every mismatch in it is a `count_pattern` conversion or a
  listed editing site (the sample's step-08 list plus the sites that at least
  half of the samples of the run list). Two forms: a pair inside the read,
  and one indel right after the read start. The corrected BAM, the tags and
  the CSV carry the repaired alignment; `<sample>_indel_repair.tsv` lists the
  repaired reads; the 3' end, tail and chimera calls do not change. For runs
  with 4sU labelling only: keep such libraries in a run of their own. Outputs
  of 4sU runs made with earlier versions: run steps 09 and 10 again. On the
  PacBio data set in which the problem was found, 2,284 of 193,599 reads of
  one gene were repaired (39 of 189,485 for the other); step 09 took 19.5 s
  instead of 18.9 s. See `docs/troubleshooting.md`.
- **`L3Rseq flag-bins` (Snakemake: `flag_bins: true`): marks for UMI bins
  that are probably not molecules of their sample.** In libraries where a few
  (long) molecules get hundreds of reads, such a molecule also turns up in
  bins of 2-5 reads under other UMIs of the same sample (*copy*) or under the
  same UMI in other samples (*carry-over*). The step writes tables to
  `12_flags/` and changes nothing else: `bin_flags.tsv` (the marked bins with
  the bin they derive from), `bin_flags_summary.tsv` (per sample),
  `carryover_check.tsv` (does the carry-over rule hold in this run?) and
  `library_check.tsv` (reads per bin by 3' end, and the share of the reads in
  bins with 100 reads or more). The marks are a lower bound: only exact
  copies are found, and copies of molecules that are common in every sample
  cannot be told from separate molecules. Needs the longread-umi method.

### Fixed
- **Snakemake: an on/off option given as `--config key=false` was read as
  true** (the text "false"). This held for `skip_correct` and
  `demux_drop_ambiguous`; values in the config file were read correctly.
  Anything other than true/false (yes/no, on/off, 1/0) is now an error.

## [1.2.5] - 2026-11-30

### Fixed
- **Step 08 never ended for a sample of about 25,000 molecules or more**
  (v1.2.3 and v1.2.4). Consensus reads have no base qualities, so LoFreq
  prints one "Base quality above allowed maximum" warning per base, more than
  2 GB for such a sample. Step 08 kept LoFreq's messages in a shell variable
  to show them after a failure, and bash stops for good once such a text
  passes 2 GB: the run stayed at the same step count with `lofreq` idle and
  its parent `bash` busy at about 90% CPU. The messages now go through a filter that
  drops this warning and keeps the last five lines in a file, which is shown
  after a failure and then removed. The variant lists are unchanged. Samples
  below the limit were not affected, apart from up to 2 GB of memory per job.
  A run that is stuck there: stop it, update, and start it again (Snakemake
  resumes at step 08). New test in `tests/test_shell_functions.sh` (a
  stand-in `lofreq` that writes 2.3 GB of warnings).

## [1.2.4] - 2026-11-30

### Changed
- **Steps 04 and 05 are four to five times faster; their output is
  unchanged.** These two steps take more than 90% of a run. Three changes,
  none of which alters a UMI bin or a consensus sequence:
  - *Step 04, read binning* (`umi_binning_single.sh`): the bins were joined,
    counted and sorted with a few processes per bin (one GNU parallel job,
    `wc`, `mv`). One gawk process and a shell loop do it now.
  - *Step 05, handing out the bins* (`consensus_racon.sh`): one GNU parallel
    job per bin is replaced by shells started with xargs that each take up
    to 16 bins, with fewer helper processes per bin.
  - *Step 05, polishing rounds*: polishing stops when a round returns the
    sequence it was given. minimap2 and racon use no random numbers and run
    on one thread here, so every later round would return the same sequence
    again. Bins whose sequence keeps changing still get all
    `consensus_rounds`. `L3RSEQ_RACON_ALL_ROUNDS=1` runs all rounds for every
    bin; `L3RSEQ_RACON_ROUNDS_LOG=<file>` records the rounds each bin ran.

  Measured with Snakemake on 32 cores, steps 04-05 on the same reads:

  | Run | Samples | UMI bins | v1.2.3 | Now |
  |---|---|---|---|---|
  | Nanopore | 18 | 108,674 | 10.6 min | 2.5 min |
  | PacBio HiFi, first amplicon | 153 | 521,289 | 44.5 min | 8.3 min |
  | PacBio HiFi, second amplicon | 153 | 978,390 | 92.8 min (*) | 17.2 min |

  (*) from the log of the complete run of October 2026 on the same machine;
  the other two were run again with the v1.2.3 code.

  Summed over the jobs of the first two runs, step 04 went from 1,781 s to
  80 s and from 7,114 s to 444 s; step 05 from 2,559 s to 1,980 s (xargs)
  to 959 s (early stop) and from 13,743 s to 10,378 s to 3,453 s. With the
  early stop a bin ran 1.9 rounds on average with Nanopore reads and 1.3 to
  1.4 with HiFi reads, instead of 4.

  In the first two runs all 629,963 UMI bins and all 629,907 consensus
  sequences are byte-identical between v1.2.3, the new code, and the new
  code with all rounds. For the third run the read-to-bin table, the bin
  sizes, the UMI references and all 978,358 consensus sequences are
  identical to the October run (its bin files were not kept).
  `tests/benchmarks/diff_umi_consensus.sh <run A> <run B>` makes this
  comparison for two run folders; where the order of the sequences in a
  consensus file differs, it compares sorted records.

  Continued to step 10, the first two runs give the same CSV tables and
  quality reports as v1.2.3 (342 files, 547,835 rows): 338 files are
  byte-identical, and the 4 CSV files of samples with more than 10,000
  molecules hold the same rows in another order. That difference is the one
  between any two runs of v1.2.3; the next entry removes it. (All these
  comparisons were made before that change.)
- **Step 05 writes the consensus file in the order of the bin numbers**
  (`umi1bins`, `umi2bins`, ...), so two runs on the same reads give the
  same files. Until now the order was that of the directory listing, and
  GNU find lists a folder of more than 10,000 entries by inode number: for
  a sample of more than 10,000 bins the sequences, and with them the rows
  of the later BAM and CSV files, came in another order in every run.
  Checked on the first PacBio run above: 28 samples (4 of them above 10,000
  bins) run twice give byte-identical consensus files and, continued to
  step 10, byte-identical CSV tables and quality reports. The sequences and
  rows themselves are unchanged. **Compared with a run made with v1.2.3 or
  earlier, the same sequences and CSV rows are in another order**, and a
  quality report can list entries with equal counts in another order. To
  compare such runs, sort the lines (`diff_umi_consensus.sh` does this for
  the consensus files).
- **Step 10 (`L3Rseq export`) is done by a Python module**,
  `src/l3rseq/export_csv.py`, instead of an awk program and Python text
  inside `scripts/10_export_csv.sh`. The CSV files and quality reports are
  byte-identical: compared for 959 samples (4.08 million rows) of real
  PacBio and Nanopore runs and for the test data.
  `tests/benchmarks/diff_step10.sh <run folder>` repeats the comparison
  against the v1.2.3 code. The module has unit tests, lint and type checks
  (it had none as text inside the shell script), the CSV header is defined
  in one place (it was also copied into the Snakefile), and file names are
  passed as arguments instead of being pasted into Python code.
- **Step 10: a corrected SAM that cannot be exported ends the sample with an
  error** that names the file, the line and the reason (for example a tag
  that should be a number and is not). The step then ends with exit status
  1, like any failed sample since v1.2.3, and no CSV or report is left for
  that sample. Until now the report code ran with its error output
  discarded: the CSV was written, the report was missing (or was the one of
  an earlier run), the only message was "Quality report generation failed
  (python3 required)", and the exit status was 0. Files that step 09 writes
  are not affected.
- **`L3Rseq discover-introns` is done by a Python module**,
  `src/l3rseq/discover_introns.py`, instead of Python text inside
  `scripts/discover_introns.sh`. BED files and reports are byte-identical
  (2,898 files from 21 real run folders with three parameter settings;
  `tests/benchmarks/diff_discover_introns.sh`). It is faster for samples
  with many spliced reads, where the old code summed each group of
  deletions again for every deletion: 0.95 s to 0.08 s for 18,054 reads,
  55 s to 0.5 s for 144,432 reads.
- Steps 10 and `discover-introns` run in the `l3rseq_py` environment, like
  steps 09 and 11 (both modules need only the Python standard library).
- CI lints `scripts/*.py` as well (ruff, the same rules as `src/`).
  `scripts/plot_umi_bins.py` was tidied to pass; its plots are unchanged
  (17 test plots byte-identical).
- **Documentation now matches what `L3Rseq run` deletes.** The unsorted
  `*_aligned.sam` and `*_aligned.bam` of step 07 are kept: the clean-up
  meant for them matched no file since the outputs got the RPI prefix
  (2026-04-02), so the code that never ran was removed and nothing changes
  in what a run leaves behind. The `--keep-intermediates` help text and
  `docs/code-overview.md` list what the option covers (steps 02 to 04).
- `docs/adaptation.md`: new section "Adapting with Claude Code" (what the
  Claude Code containers restrict, and how they are used to adjust the
  pipeline to your data); the README's Option C links to it.
- `docs/adaptation.md`: the opening sentence now says which defaults are
  specific to *Arabidopsis* ccmC (the step-06 target primer, the test
  reference) and that a reference must always be given.

## [1.2.3] - 2026-11-29

### Changed
- **`L3Rseq run`, `extract`, `map`, `variants`, `export`: a sample whose tool
  fails now makes the step end with an error** (exit status 1) after the
  other samples of that step are done; the failed samples are listed, their
  output files of that step are removed, and `L3Rseq run` stops before the
  next step. Until now steps 06, 07, 08 and 10 dropped the failure: the run
  went on without the sample and ended with exit status 0, and files of an
  earlier run in the same folder stayed and looked current (for example
  after a wrong `--preset`, a full disk or an unreadable file). A sample that
  is merely skipped (no input from the step before) is still a warning.
  Snakemake runs already stopped on such failures and are unchanged.
- Step 08: when LoFreq fails, its last messages are shown (they were
  discarded), and a failing `bcftools view` is an error instead of an empty
  variant list.
- **Step 04 (longread-umi): a failing tool is an error.** The UMI script did
  not look at the exit status of cutadapt, vsearch, bwa, samtools or GNU
  parallel: after a tool was killed (out of memory or disk) it went on with a
  partial file and reported fewer UMI bins, or "no UMI clusters", as a normal
  result. It now stops with exit status 2; step 04 reports the sample,
  finishes the others and ends with an error. A sample whose reads simply
  give no UMI group (an RPI that is not in the library) is still skipped with
  a warning.
- Step 05 says how many UMI bins of a sample gave no consensus sequence (in
  the real runs checked: 216 of 2.24 million bins, at most 0.5% of a sample),
  and warns above 5%. They used to be dropped without a message.

- **Image: Node.js 24** (was 20, which is past its end of life). Viewer test
  dependency Puppeteer 24 -> 25: `npm install` no longer reports "12 high
  severity vulnerabilities" (all were in Puppeteer's download helpers, used
  by the viewer tests only; `npm audit` now finds none). Puppeteer 25 uses a
  newer Chrome: in a dev container built before this release, rebuild it, or
  run the viewer tests with `PUPPETEER_EXECUTABLE_PATH` set to the Chrome in
  `/opt/puppeteer-cache`.
- Release workflow: `actions/download-artifact` v7 (v6 ran on Node 20).
- **`L3Rseq count` / Snakemake `rule count`: input that cannot be counted is
  an error, not a table of zeros.** A BAM without index, an unreadable BAM,
  or a regions file whose sequence names are not in the BAM files (`Chr1`
  against `chr1`) gave a count of 0 for every gene and exit status 0. The
  step now stops before writing anything and names the problem. If only some
  of the names are missing (regions for sequences that are not in the
  reference), the counts for those are 0 as before and a warning lists them.

### Fixed
- **Step 11 coverage ignored `--min-mapq`**: the per-base coverage files
  counted reads that the gene counts left out. No change with the default
  `--min-mapq 0`.
- **Reads longer than about 2 Mb stopped step 02** (`OverflowError:
  FASTA/FASTQ record does not fit into buffer`): on more than one core
  cutadapt reads its input in pieces of 4 MB. Steps 02, 03 and 04 now run
  cutadapt again with a 64 MB buffer and, if a record is longer still, on one
  core. Removing such reads beforehand is no longer needed. In step 04 this
  error was not noticed at all: the reads after the long one were left out.

## [1.2.2] - 2026-11-28

### Security
- **Viewer: command injection closed.** `/api/pileup?region=` was pasted into
  shell command lines, so a single request could run any command as the
  viewer's user. The viewer had no login, listened on all network interfaces
  and answered other web sites (`Access-Control-Allow-Origin: *`). Now: the
  region is validated and no value is part of a command string; the server
  listens on `127.0.0.1` unless `IGV_HOST` is set (VS Code/Codespaces port
  forwarding still works; `docker run -p` needs `IGV_HOST=0.0.0.0`, as the
  README and `docker-compose.yml` now show); no wildcard CORS header;
  `/data/` and `/extdata/` serve only `.bam`, `.bai` and `.csi` (they served
  every file of the workspace, including `.git`); symbolic links cannot lead
  out of the served folders. If you ran the viewer of v1.2.1 or earlier on a
  shared machine, treat anything readable from that container as exposed.
- Viewer: a single request no longer stops the server (`GET /%`, a folder
  such as `/js/`, an unreadable file, `?name=__proto__`, a malformed Host
  header all did).

### Fixed
- **Published image (v1.2.0, v1.2.1): steps 09 and 11 and `--config-file` did
  not work with `docker run`.** The image did not contain `src/`. Dev
  containers were not affected (they mount the repository).
- **Step 09 with a reference of more than one sequence** compared every read
  on the second and later sequences with bases of the first sequence, so
  editing count, noise count, mismatch list, 3' end and tail were wrong for
  those reads, without a message. Each read is now compared with the sequence
  it is aligned to. References with one sequence are unaffected.
- **Step 10 CSV on long references:** for reads ending beyond position
  ~214,748 step 09 cannot store the `DS` tag, and such a row then had one
  column fewer than the header, shifting `editing_count`, `noise_count` and
  the columns after them. The value is now restored in the CSV.
- **`L3Rseq run --start-at N --input <earlier run> --outdir <new folder>`**
  wrote the results of the steps it ran into the earlier run's folders
  (through links) and, with `--start-at 5`, deleted the earlier run's UMI
  bins. Only the steps before `--start-at` are linked now, and linked
  folders are not cleaned.
- **Step 04 into a folder with earlier results** kept the old UMI bins as
  extra molecules, and step 05 then skipped the sample as "already complete"
  and reused the old consensus. Each sample now starts from an empty folder
  and its step-05 marker is removed. Step 05 no longer marks a sample
  complete when its bins gave no consensus.
- **Step 04 stopped the run at the first RPI file that was empty or too
  small** (an RPI of the barcode FASTA that is not in the library). Files
  with fewer than 10 reads are skipped, as Snakemake already did; a sample
  for which the UMI tool fails is reported and skipped; the step fails only
  if no sample gives UMI bins. With `--umi-parallel-jobs` > 1 a failing
  sample used to be ignored silently.
- **`L3Rseq regions --discover-from`** lost genes on sequences with
  number-like names (1, 2, 10, ...) and found no reads when `07_map` was a
  link.
- `umi_size_thresh` in a `--config-file` was ignored by
  `L3Rseq run --method umic-seq` (the group size stayed 3). One setting now
  serves both UMI methods.
- A `--config-file` that cannot be parsed stops the run (it printed a warning
  and continued with built-in defaults).
- `L3Rseq run` checks `--rpi-fasta`, `--probe` and `--ref` before the first
  step, and rejects a non-numeric `--start-at`/`--stop-at` or start > stop
  (which used to skip every step and print "pipeline complete").
- Steps 01, 02 and 10 no longer stop the run without a message for a folder
  without `*fastq.gz`, a barcode without reads, or a sample without corrected
  reads; an `--input` without any `<barcode>/*.fastq.gz` is an error.
- Step 07/08 on a reference that cannot be written to (e.g. Docker's
  read-only input folder): a cleaned, indexed copy in `<outdir>/reference/`
  is used. Step 08 adds `##contig` lines before filtering LoFreq's VCF
  (htslib 1.24 warnings).
- `run --threads N` now reaches step 04.
- `scripts/setup_blast_db.sh` accepts relative `--dir` and FASTA paths.
- Viewer: the `.fai` it writes for references was wrong when one sequence
  name was the beginning of an earlier header line or a header had non-ASCII
  characters. `scripts/patch-igv.js` now fails when its patterns are missing
  (igv is pinned to 3.1.1).
- `scripts/bump-version.sh` turns the `[Unreleased]` section into the
  release instead of adding an empty section above it.
- Step 09 on spliced alignments: the 3' end (`3E`, CSV `ThreePrime_end`),
  the double-sorter (`DS`), the matched length (`mL`) and the start of the
  tail-correction walk now count `N` (intron skip) operations in the step-07
  CIGAR. They were computed as `aln_start - 1 + M + D`, so with a splice
  preset (`map_preset: splice:hq`, where minimap2 writes introns as `N`) every
  spliced molecule got a 3' end upstream by its intron length, and its right
  clip was compared with the wrong stretch of reference. The default `lr:hq`
  path (introns as `D`, converted to `N` after these metrics) was not
  affected, and now gives identical values for the same molecule.
  PacBio cox2 (splice:hq, 1,344-nt intron): 12,043 of 14,284 molecules in one
  sample had `ThreePrime_end` 1,344 nt too small; after the fix `3E` equals
  the alignment's reference end for all of them, and tail length / edit
  count changed for 1% / 0.5% of molecules. Editing positions (`VR`) were
  already correct. Outputs with `N` in step-07 CIGARs need steps 09-10 re-run.
- Step 08 can now be re-run in place: `lofreq call --force-overwrite`.
  Without it LoFreq refused to overwrite an existing `variants.vcf`; the
  Snakemake `variants` rule failed, and the dispatcher (which ignores
  per-sample errors) exited 0 while keeping stale variants. New regression
  test in `tests/run_tests.sh` (Test 2).
- `scripts/filter.sh` (`--prefilter`): keep primary alignments only
  (`samtools fastq -F 0x904`); `-F 4` also emitted secondary/supplementary
  records, i.e. duplicate or partial copies of a read.
- Step 05 warns when an RPI yields 0 consensus sequences from its UMI bins
  (racon failing on every bin was previously silent).
- `longread_umi_L3Rseq/scripts/consensus_racon.sh`: `-a` (extra racon
  arguments) passed only its first word through GNU parallel; all words are
  now forwarded.

### Changed
- Step 09 prints a warning when the right-clip BLAST search is off (database
  not given or not built). Before, nothing was said and every read got
  `TL:i:0`.
- Docker image: `bcftools` in the `LoFreq` env is pinned to 1.24 in a way
  that holds (the old `1.21` pin was dropped by the solver on fresh builds);
  `perl` is pinned to 5.32.1 next to GNU parallel (perl 5.44 crashed
  `parallel --pipe`).
- Release workflow: the image is published as `:<tag>`, tested (amd64, and
  for the first time arm64), and only then `:latest` is moved. A tag with a
  hyphen (`v1.2.2-rc1`) is built and tested without moving `:latest`.
- `sanitize_fasta` (step 07): removed the "rewrap lines longer than 80"
  branch, which could never run.
- Tests: `tests/run_tests.sh` has 199 checks (was 171), including the first
  test that runs UMIC-seq on reads, viewer security checks, and the two unit
  test files that no runner called. New pytest file for step 09 on real SAM
  files.
- Documentation corrected where it contradicted the code (step 02 removes no
  bases; BLAST databases are not shipped; `--var` replaces the step-08
  positions; output file names; differences between the two execution
  paths).

### Removed
- The bash implementation of step 09 (`scripts/legacy/`, replaced by
  `src/l3rseq/tail_correct.py` in v1.2.0), its benchmarks
  (`tests/benchmarks/bench_step09*.sh`, `diff_step09.sh`) and the shell tests
  of its helpers. It no longer matched the Python step 09 (no N-aware 3' end,
  no per-sequence reference lookup). It stays readable at tag v1.2.1.
- `tests/test_splice_real_data.sh`: it sourced a script path that no longer
  existed and needed data that is not in the repository.
- Finished planning and review notes from `docs/`
  (`PIPELINE_MODERNIZATION.md`, `pipeline_speed_investigation.md`,
  `pipeline_fast_storage_plan.md`, `parallel_step04_rollout_plan.md`,
  `umic_seq_speedup_plan.md`, `snakemake_skip_correct.md`,
  `step09_baseline.md`, `step09_phase1b_comparison.md`,
  `HANDOFF_sudo_restriction.md`, `REVIEW_firewall_hardening.md`). They are
  in the git history at tag v1.2.1.

### Added
- Dev container "L3Rseq Pipeline (Claude Code + Bayes)"
  (`.devcontainer/claude-code-bayes/`): the Claude Code Sandbox container plus
  a `bayes` conda env for Bayesian modelling (NumPyro/JAX, PyMC + nutpie,
  CmdStanPy + CmdStan, ArviZ) installed from an exact package list, optional
  GPU pass-through, and a fixed pipeline image tag (`L3RSEQ_IMAGE_TAG`, a new
  build argument of `claude-code/Dockerfile`, default `latest`). Analysis
  tooling; the pipeline does not use it.
- `demux_drop_ambiguous` config key (step 03, default `false`): move reads whose
  RPI barcode is within the allowed errors of two RPIs to
  `<barcode>_unclassified_ambiguous.fastq` instead of letting cutadapt give them
  to the RPI listed first in `rpi_fasta` (no warning). Per-RPI counts go to
  `<barcode>_ambiguous_report.tsv` and the `ambiguous` summary metric. Wired
  through the Snakefile `demux` checkpoint, `L3Rseq run` (via `--config-file`),
  and `L3Rseq demux --drop-ambiguous`. Motivation: with `demux_error_rate: 1`
  edits include indels, and 12 pairs of the 36 standard RPIs are only 2 edits
  apart (e.g. RPI_1/RPI_9, RPI_8/RPI_12), so a read with one barcode indel can
  match both. On PacBio HiFi libraries using RPI 1-33 this was 0.03-0.31% of
  reads; `--no-indels` would instead lose ~4.4% of reads. See
  docs/troubleshooting.md.
- `lofreq_args` config key (step 08): extra arguments for `lofreq call`, e.g.
  `"--no-baq"`. Wired through the Snakefile `variants` rule, `L3Rseq run` (via
  `--config-file`), and `L3Rseq variants --lofreq-args <str>`. Default `""`
  keeps current behavior. Motivation: on spliced alignments (CIGAR `N`, e.g.
  PacBio cox2 mapped with splice:hq) LoFreq's BAQ step missed 6 of 13 C-to-U
  sites edited in 20-82% of molecules; `--no-baq` recovered all of them and was
  near-neutral on unspliced genes. These site lists feed step 09's tail
  correction. See docs/troubleshooting.md.
- `consensus_racon_args` config key (step 05): extra arguments passed to racon
  in every polishing round, e.g. `"--no-trimming"`. Wired through the
  Snakefile `consensus` rule, `L3Rseq run` (via `--config-file`), and
  `L3Rseq consensus --racon-args <str>`. Default `""` keeps current behavior.
  Motivation: racon's default end-trimming can cut the 5' end of a UMI
  consensus, removing the `target_fwd` primer so that step 06 discards the
  molecule. On PacBio HiFi amplicons this lost 29-65% of molecules for some
  genes (fixed, sequence-dependent cut positions); `--no-trimming` restored
  them with identical consensus bodies. See docs/troubleshooting.md.

## [1.2.1] - 2026-04-25

### Changed
- Cleaned up `runs/` so it is purely an output directory. The previous
  example script that lived in `runs/` is now a generic template at
  `examples/run_pipeline_with_rpi_filter.sh` (demonstrates 3-phase
  resumable runs with optional RPI filtering and gene counting), and
  the `runs/README.md` placeholder was removed. Devcontainers symlink
  `runs/` to a fast Docker volume; tracking files inside that path
  caused permanent `D runs/...` entries in `git status`.
- **Snakemake is now the recommended execution path.** README leads with
  `snakemake --cores N --configfile config.yaml`; the bash dispatcher
  (`L3Rseq run`) is documented as the alternative for one-off invocations.
  Snakemake provides DAG-level parallelism across `{barcode, RPI}`
  samples, resume-from-failure, and per-rule resource isolation. On
  larger datasets this yields material speedups beyond what the bash
  dispatcher's `--umi-parallel-jobs N` can achieve (which only
  parallelizes step 04).
- Removed the hardcoded `/opt/miniforge/envs/longread_umi/bin/parallel`
  fallback from `scripts/04_umi.sh` (UMIC-seq branch). The fallback was
  introduced when the UMIC-seq conda env didn't ship `parallel`; that
  was fixed in v1.2.0 (Dockerfile change), so the workaround is no
  longer needed.

### Added
- README: "Performance notes" section honestly documents the
  small-dataset overhead of snakemake's per-rule scheduling vs the
  bash dispatcher's lighter-weight invocation.
- `tests/run_tests_snake.sh` + `tests/config_synthetic.yaml`
  (Phase 4 — snakemake test parity). CI now diffs the snakemake path's
  step-09 corrected BAMs and step-11 gene counts against the bash
  dispatcher's output on the synthetic fixtures, so future drift
  between the two execution paths fails CI. ~30s additional runtime
  in the existing `quick-test` job.

### Fixed
- `L3Rseq --version` now reports `1.2.1` (was stuck at `1.1.2` through
  the v1.2.0 release).

## [1.2.0] - 2026-04-25

### Added
- `--umi-parallel-jobs N` (also `UMI_PARALLEL_JOBS=N` env var): run N RPIs
  concurrently in step 04 via GNU parallel. Threads divided evenly across
  workers (`--threads / N` per worker). Default 1 = serial. Output is
  byte-identical to serial, verified on REP3 and LibCheck. Measured
  speedups: ~4-8× for `longread-umi`, ~6-7× for `umic-seq`.
- Docker named volume `l3rseq-runs` mounted at `/runs` (ext4) for pipeline
  output. `/workspace/runs` is symlinked to `/runs` on container create —
  existing `--outdir runs/foo` invocations transparently use the fast
  filesystem. `TMPDIR=/runs/.tmp` for tool scratch.
- `parallel` package added to UMIC-seq conda environment (Dockerfile).
- Investigation docs: `docs/pipeline_speed_investigation.md` (root-cause
  analysis of 9P slowdown), `docs/pipeline_fast_storage_plan.md` (storage
  rollout), `docs/umic_seq_speedup_plan.md` (UMIC-seq parallelism plan +
  benchmarks), `docs/parallel_step04_rollout_plan.md` (combined rollout).

### Performance
- Step 04 LibCheck (36 RPIs) on `/workspace` 9P: 22m 24s → 44s on `/runs`
  ext4 + parallel (30.5×, validated against prior Linux baseline of 76s).
- Step 04 REP3 (18 RPIs) UMIC-seq: 1h 48m serial → 16m 9s with
  `UMI_PARALLEL_JOBS=4` (6.71×, byte-identical output).

## [1.1.2] - 2026-04-05

### Added
- Shared viewer architecture: common CSS (`css/shared.css`) and JS (`js/shared.js`) extracted from inline code across all three pages
- Dev overlay for viewer (click "DEV" button to inspect component names and CSS selectors)
- Splice-aware gene counting: `N` (intron skip) operations excluded from overlap calculation
- Dataset descriptions shown in viewer dropdown and API responses
- Puppeteer viewer tests added to CI pipeline (Chrome installed in container)
- Viewer API stress test checklist in CLAUDE.md

### Fixed
- Header z-index: all content forced below sticky header via `z-index: 0` stacking context
- Header link click targets (nav links were unclickable in some layouts)
- Gene deselect on counts page
- Dev cache headers (`Cache-Control: no-cache`) on JS/CSS assets
- Display mode lost when re-grouping tracks
- Viewer listener leak, URL state preservation, test selectors
- 6 test suite issues: variant check tolerance, grep guards, `--test` flag coverage

### Changed
- Alignment page migrated to shared.css for consistent header behavior
- Removed unused `compression` dependency from viewer

## [1.0.15] - 2026-04-04

### Added
- CI test pipeline with shellcheck linting and quick test suite on every push
- Dispatcher argument parsing tests (21 checks)
- Test selectability (`--test N` flag for run_tests.sh)
- Shared shell library (`scripts/lib.sh`) with `iterate_samples`, `require_input` helpers
- `_conda_run` wrapper in dispatcher (replaces 22 duplicated conda blocks)
- `/healthz` endpoint for viewer health checks
- Graceful SIGTERM/SIGINT shutdown in viewer server
- Pre-commit hooks config with shellcheck
- CONTRIBUTING.md, API docs, troubleshooting guide
- Shared CSS for viewer pages
- `scripts/bump-version.sh` for atomic version updates

### Fixed
- Version skew across CITATION.cff, L3Rseq, and CHANGELOG.md
- XSS in viewer: innerHTML with user data replaced by DOM methods
- Step 09 error handling: enabled pipefail, fixed trap variable quoting
- Silent `_summary_append` failures now emit warnings
- Empty catch blocks in server.js now log warnings
- execSync calls in viewer now have timeouts (5-15s)
- Step 08 test validation now checks file content, not just existence

### Changed
- CIGAR parsing optimized: single awk pass replaces 9 subprocesses
- Steps 06-08, 10 refactored to use `iterate_samples` callbacks
- Hidden dataset list moved to configurable `HIDDEN_DATASETS` const
- Removed unused `compression` dependency from viewer

## [1.0.12] - 2026-04-02

### Added
- UMI histogram comparison page (`/umi`): interactive Chart.js-based cross-sample comparison of UMI bin size distributions with overlay, grid, and table views
- `/api/umi-stats` endpoint for serving step 04 TSV data as JSON
- Navigation links between alignment viewer (`/`) and UMI analysis (`/umi`) with shared dataset selection
- Puppeteer Chrome in the Claude Code devcontainer for headless UI screenshots
- Chromium shared libs in base Docker image (required by Puppeteer)
- `docs/` directory: advanced usage, testing, development, and requirements docs split from README

### Changed
- Output files in steps 06-09 now include the RPI name as a prefix (e.g., `barcode01_RPI_1_aligned.sort.bam`) for identification outside their directory context. Step 05 and 10 already used this convention.
- IGV viewer BAM discovery uses suffix matching instead of exact filenames, supporting the new prefixed names
- README restructured: reduced from 639 to 432 lines; advanced topics moved to `docs/` with cross-linked navigation
- Devcontainer CLAUDE.md expanded with container environment docs, conda env guide, and common gotchas
- Platform support table simplified to tested platforms only (macOS Apple Silicon, Linux x86_64)

### Fixed
- Scheer et al. 2020 DOI link in README (was pointing to wrong book chapter)
- Chimeric BAM filter in viewer used `startsWith("chimeric_")` which failed with prefixed filenames; now uses `includes("chimeric_")`

## [1.0.11] - 2026-04-01

### Added
- `--no-target-fwd` flag for `L3Rseq run`: skips the forward primer in step 06 (extract), trimming only the reverse adapter side. Useful for library checks or when the forward primer is unknown.
- Step 07 now generates `primary.sort.bam` (excludes secondary and supplementary alignments) alongside the existing `aligned.sort.bam`. The viewer defaults to `primary.sort.bam`.

### Fixed
- Step 04: crash when a sample produces zero UMI bins (empty `bins/` directory caused glob expansion failure in hard-link/copy)
- Steps 05, 06: `grep -c '^>'` on empty FASTA files returned exit code 1, aborting the pipeline under `set -e`
- Viewer: 416 Unsatisfiable Range errors caused by header-only BAMs (0 mapped reads); these are now skipped during track discovery

### Changed
- Viewer: tracks are now listed in natural numeric order (RPI_1, RPI_2, ..., RPI_10 instead of RPI_1, RPI_10, RPI_11, RPI_2)
- Viewer: step 07 track defaults to `primary.sort.bam`; `aligned.sort.bam` (all alignments) is available as a hidden track

## [1.0.10] - 2026-03-27

### Fixed
- 09d_rebuild_cigar.sh: clamp RESULT_CIGAR_Tail_new_S to 0 to prevent invalid negative soft-clip values in CIGAR strings
- 09_tail_correct.sh: add error guards on samtools view/sort/index calls that were silently ignored under `set +e`
- L3Rseq: `--start-at 9` with flat input now warns that variant auto-detection requires 08_variants/ or explicit `--var`

## [1.0.9] - 2026-03-27

### Fixed
- 09_tail_correct.sh: variant caller used original CIGAR instead of walk-corrected CIGAR, under-counting EC for reads where minimap2 soft-clipped at or before editing sites
- 09_tail_correct.sh: matched_length (mL tag) used original alignment length instead of walk-corrected length
- Claude Code devcontainer: firewall failed silently at startup, leaving container unrestricted

### Changed
- Devcontainer: split postStartCommand into independent firewall and IGV server tasks
- Devcontainer: added start-firewall.sh retry wrapper (3 attempts, 5s delay, logs to /tmp/firewall-init.log)

## [1.0.8] - 2026-03-27

### Fixed
- 09_tail_correct.sh: `set +e` leaked to caller, disabling error checking for subsequent pipeline steps
- 09c_walk_correction.sh: substring grep on variant positions caused false positive matches (e.g. position 606 matching 1606CT)
- L3Rseq: help text showed wrong default for `--method` (said umic-seq, actually longread-umi)
- UMIC-seq_fastq_v2.py: `similarity_histogram()` used wrong variable (`output_name` instead of parameter `outname`)
- UMIC-seq_fastq_v2.py: `ax1.set_xlabel()` was trapped inside a comment and never executed
- IGV viewer: `/extdata/` BAM paths resolved incorrectly in `generatePileup`
- IGV viewer: HTTP byte-range end not clamped to file size, producing incorrect headers

### Changed
- Dockerfile: replaced `git clone` with `curl+tar` for UMIC-seq (BuildKit compatibility)
- Dockerfile: purge arm64 build tools (cmake, g++, zlib1g-dev) after racon build to reduce image size
- Dockerfile: clean up `/tmp/UMIC-seq_fastq_v2.py` after install
- Dockerfile + devcontainer: removed `2>/dev/null` from `npm install` so errors are visible
- Dockerfile + devcontainer: IGV server logs to `/tmp/igv-server.log` instead of `/dev/null`
- Removed duplicate Node.js devcontainer feature (Dockerfile already installs it)

## [1.0.6] - 2026-03-27

### Changed
- CI: native arm64 GitHub Actions runner replaces QEMU emulation (~12 min vs ~30 min)
- CI: bumped all GitHub Actions to Node.js 24-compatible versions
- Added Docker Desktop requirement and Apple Silicon cross-reference to README Requirements section
- Added version field to CITATION.cff

## [1.0.5] - 2026-03-27

### Fixed
- macOS / Apple Silicon compatibility across the entire codebase
- Replaced ~40 `grep -P` (Perl regex) calls with portable `grep -E` + `sed`
- Replaced GNU-specific `sed -i`, `readlink -f`, `find -printf`, `split -d` with portable alternatives
- Replaced `zcat` with `gzip -dc` (macOS `zcat` expects `.Z` format)
- Replaced `lscpu`/`free`/`nproc`/`stat -c` with cross-platform alternatives in test scripts
- Added `curl` fallback for `wget` in `setup_blast_db.sh`
- Fixed `longread_umi.sh` symlink resolution (portable loop replacing `readlink -f`)

### Changed
- CI workflow now builds multi-arch Docker images (linux/amd64 + linux/arm64)
- Dockerfile: racon built from source on arm64 with safe `-march=armv8-a` flags (bioconda binary uses SIMD instructions unsupported by Docker Desktop virtualisation)
- Dockerfile: LoFreq install falls back to pip if bioconda arm64 build unavailable
- README: added Apple Silicon section with build instructions and performance notes

## [1.0.3] - 2026-03-26

### Changed
- Removed usearch support — vsearch is now the only clustering engine
- Removed `--engine` flag (vsearch always used)
- Moved `UMIC-seq_fastq_v2.py` from `.devcontainer/` to `UMIC-seq_L3Rseq/`
- Replaced `RPI_Barcode_20nt_Synth_Test.fasta` with full `RPI_Barcode_20nt.fasta` (36 RPIs)
- Consolidated `L3Rseq_current_state.md` and `testing_guide.md` into README
- Reorganized repo: `Ref_Docs/` → `dev/` (roadmap), `examples/` (template script), `runs/` (output)

### Added
- IGV viewer: track selector (toggle tracks on/off), group-by dropdown (SJ, EC, SC, NC, TL, strand)
- IGV viewer: position-independent TAG sort (works correctly within groups)
- `scripts/plot_umi_bins.py` — UMI bin analysis plots (single sample or method comparison)
- `examples/run_pipeline.sh` — copy-and-edit template for running the pipeline
- `runs/README.md` — user output directory with figures/ and reports/
- Real-data analysis guide in README (step-by-step for new users)
- Docker image verification in README

### Fixed
- IGV viewer: sort by SAM tag now works on all reads in all groups (not just reads at viewport center)
- Both Dockerfiles updated for moved UMIC-seq script path

## [1.0.1] - 2026-03-25

### Fixed
- GHCR username in docker-publish workflow (`akihito-mamiya-del` -> `akihitomamiya-del`)
- `--input` flag now works correctly with `--start-at` (previously ignored; required manual symlinks)
- README clone URL pointed to nonexistent `L3Rseq.git` instead of `L3R-seq.git`
- `L3Rseq --version` now prints 1.0.1 (was stuck at 1.0.0)
- IGV viewer: reference auto-detection now works when serving BAMs from Docker data mounts (`/extdata/` route)
- IGV viewer: dataset label no longer empty when `IGV_DATA_DIR` root contains pipeline output

### Changed
- Test suite no longer creates manual symlinks; relies on the `--start-at` fix in L3Rseq
- Moved test data generators to `tests/generators/`
- Removed dead quality report function, fixed stale Dockerfile comments
- README: added Docker usage example for the IGV viewer

## [1.0.0] - 2026-03-25

### Added
- 10-step pipeline as subcommands of `L3Rseq` dispatcher
- UMI methods: longread-umi (default, vsearch) and UMIC-seq (`--method umic-seq`)
- RNA editing quantification (`--pattern CT`, configurable for AG, etc.)
- CIGAR-walk 3' tail correction (step 09, split into 09a-09e subscripts)
- BLAST filtering for chimeric artifact detection and translocation flagging
- Secondary count-only pattern (`--count-pattern TC` for SLAM-seq)
- Splicing support (`--introns` flag or `discover-introns` subcommand)
- Per-read noise count (NC tag) separating biological editing from residual errors
- Quality report per sample (Q scores, indel breakdown, noise types, splicing efficiency)
- CSV export with 20-24 columns depending on features used
- IGV.js alignment viewer with sort-by-tag and color-by-tag controls (46 Puppeteer tests)
- Synthetic test suite (109 checks, fully self-contained)
- Docker distribution via GHCR (`ghcr.io/akihitomamiya-del/l3rseq:latest`)
- `l3rseq-docker` convenience wrapper with bind-mount data I/O
- `docker-compose.yml` with `.env.example` (EDIT_ME guards)
- GitHub Actions workflow for Docker image publish on version tags
- GitHub Codespaces support with pre-configured devcontainer
