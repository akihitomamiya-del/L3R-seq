# Troubleshooting

Common issues and solutions for the L3Rseq pipeline.

---

## Conda activation errors

**Symptom**: `CondaError: environment not found` or `ModuleNotFoundError` when
running pipeline steps.

**Cause**: Conda environments are pre-built in the Docker image and are
read-only. Do not attempt to create, modify, or reinstall them.

**Solution**: Use the correct environment name. Available environments:
`longread_umi`, `cutadaptenv`, `NanoporeMap`, `LoFreq`, `UMIC-seq`, `Entrez`,
`analysis`. The `L3Rseq` dispatcher activates them automatically -- you only
need manual activation when running tools outside the pipeline:

```bash
conda activate NanoporeMap && samtools view file.bam
```

---

## Network restrictions in the devcontainer

**Symptom**: `apt-get install`, `pip install`, or `curl` to external URLs fails
with connection timeout or refused errors.

**Cause**: The container runs behind a firewall that blocks most outbound
traffic. Only GitHub (`github.com`, `ghcr.io`), npm (`registry.npmjs.org`),
Anthropic APIs and the hosts listed in
`.devcontainer/claude-code/egress-allow.txt` (OpenAI and Google, for Codex and
Antigravity) are allowed. `egress-denied` lists the hostnames the egress proxy
refused since the container started. SSH (`ssh`, `scp`, `rsync` over SSH)
from inside the container reaches only GitHub: VS Code forwards your SSH agent
into the container, so open SSH would let any process use your keys, including
on the Docker host itself. Connecting to the container from your own computer
is not affected (VS Code reaches it through Docker).

**Solution**: All required tools are pre-installed in the Docker image. If you
need an additional package, add it to the Dockerfile and rebuild the image
rather than installing at runtime. If Codex or Antigravity reports a
connection error, run `egress-denied`: a hostname it needs may be missing from
`egress-allow.txt`. Add it to the file and rebuild, or, to try it first
without a rebuild, as root from the Docker host (an agent inside the container
cannot do this):

```bash
docker exec -u 0 <container> sh -c 'echo <hostname> >> /etc/egress-proxy/egress-allow.txt'
docker exec -u 0 <container> /usr/local/sbin/egress-proxy-start
```

`sudo /usr/local/bin/start-firewall.sh` only works when the firewall is not
up (a re-run would open egress while the rules are rebuilt). To re-initialise
it on purpose: `docker exec -u 0 <container> /usr/local/bin/init-firewall.sh`,
or restart the container.

---

## Viewer not starting

**Symptom**: `http://localhost:8080` returns connection refused or blank page.

**Cause**: Port 8080 occupied by a stale process, or the server crashed.

**Solution**:

```bash
L3Rseq viewer --stop                    # kill stale process
L3Rseq viewer --dir tests/output/demo   # restart
cat /tmp/igv-server.log                 # check for errors
```

In Codespaces or VS Code Remote, check the Ports tab for port 8080 forwarding.

---

## racon SIGILL on Apple Silicon

**Symptom**: `racon` crashes with `Illegal instruction (core dumped)` on Macs
with Apple Silicon (M1/M2/M3).

**Cause**: An image built before v1.0.4, or built locally in a way that
compiled racon for the build machine's CPU. The published image is
multi-architecture, and its arm64 racon is built from source with baseline
ARMv8 flags.

**Solution**: Pull the current image (`docker pull
ghcr.io/akihitomamiya-del/l3rseq:latest`). To build it yourself, run from the
repository root:

```bash
docker build -f .devcontainer/build/Dockerfile -t l3rseq .
```

---

## BLAST database setup

Step 09 warns `BLAST search of right clips is OFF` when both database
prefixes are absent or empty. This is the default in both launchers, even
if databases exist locally. A `TL:i:0` tag alone cannot distinguish an
unchecked clip from a search with no hit.

Use BLAST+ to build local databases. For example, from the repository root
with your reference FASTAs and `makeblastdb` on PATH, run

```bash
bash scripts/setup_blast_db.sh --organelle-fasta my_mtDNA.fa --transcriptome-fasta my_cDNA.fa
```

The script prints the database prefixes. With no arguments it downloads
Arabidopsis TAIR10 sequences and needs network access. Mock databases under
`resources/blast/` are for tests only.

Set `blast_db` and `blast_db2` in YAML or pass `--blast-db` and `--blast-db2`
to `L3Rseq run` or `L3Rseq correct`. Use the prefixes without extensions.
For the local FASTAs above the default names are

```yaml
blast_db: resources/blast/organelle/organelle_db
blast_db2: resources/blast/transcriptome/transcriptome_db
```

Step 09 searches **alignment-right soft clips longer than `clip_thresh`**
(default 50 nt) against the organelle database first. A hit sets `TL=1`.
Only misses enter the optional cDNA search, so `blast_db2` requires
`blast_db`. By default a cDNA hit sends the read to the chimeric output.
`keep_chimeric: true` keeps it in corrected output with `TL=2` and makes it
eligible for downstream counting.

Step 09 checks each configured database with `blastdbcmd` even if no clips
qualify. A database error, failed `blastn` or missing result table stops the
run. An empty result table after a successful search means no hits. A
successful rerun with no reads set aside removes the previous chimeric BAM
and index. A failed rerun can leave old files. Check exit status and use a
fresh directory for comparisons.

The result of step 09 is tied to the sequences in the databases, as `blastdbcmd`
lists them. When a database of the same name holds other sequences, step 09 has to
run again. One that was made again from the same FASTA counts as the same. BLAST
ends a name at a space: put a path with a space in double quotes inside the value,
`blast_db: '"/data/my runs/organelle_db"'`.

---

## Restarting a failed run

**Fix the cause and start the same command again.** What is finished is kept, and
what was stopped is made anew. For other raw reads, other settings or another version
of the pipeline use a fresh output folder. [Run folders](run-folders.md) lists what
can be done in a run folder, and what the messages mean.

## Empty pipeline output

**Symptom**: Pipeline steps complete but output directories are empty or contain
no reads.

**Cause**: Usually an input directory structure mismatch. The pipeline expects
the barcode/RPI hierarchy created by steps 01-03.

**Solution**:

1. Verify the step-03 output: `<outdir>/03_demux/<barcode>/<barcode>_RPI_<n>.fastq`
   (two scripts in `examples/` keep it in `<OUTDIR>_reads`)
2. Check the RPI barcode file matches your library prep
3. Check the log file (`l3rseq_*.log` in the output directory)

**One sample is empty, the others are not** (after v1.2.10): a demultiplexed
file with 10 reads or more whose reads give no UMI bin (carry-over reads of
an RPI that is not in the library, a library read too thinly) stays in the
run as an empty sample. Its step-04 folder holds `no_umi_bins.txt` and an
empty `UMIclusterfull/`; its CSV has the header only and its count is 0.
Until v1.2.10 `L3Rseq run` went on without such a sample and Snakemake
stopped the whole run ("Error in rule umi"). The run stops, with a message
about the UMI settings, only when every sample is empty.

---

## Step 05 stops with "a tool failed for N UMI bin(s)"

**Check the log and the sample folder** under `05_consensus/<barcode>/<sample>/`.
A failed polishing job exits with an error and produces no completed sample.
When available, `bins_failed.tsv` names the affected bins, the tool, its
exit status and its last message. Check memory and disk space, minimap2
and Racon arguments, and the FASTQ records. Read names (the first word of
each header) must be unique within a bin. A seed error can affect a whole
batch. Failures while listing files or verifying a sample can occur before
there is a per-bin table.

**A bin without consensus** appears in `bins_no_consensus.tsv` when
polishing finds no usable overlap or returns no sequence after any retries.
Racon exit 1 with "empty overlap set" counts as a missing overlap. In auto
mode, if a later round returns no sequence, step 05 keeps the previous
round's sequence. In one historical PacBio run 262 of 1,409,648 bins had
no consensus, including 257 two-read bins. That run did not record enough
tool exit statuses to establish the cause of every loss.

**If step 05 reports "Cannot verify sample"**, compare `UMIclusterfull/`
with the `kept` rows of `read_binning/umi_bin_size_dist.tsv` in the step 04
sample folder, when present. Names and read counts must agree. Step 05
checks that every input bin appears exactly once, either in the final FASTA
or in `bins_no_consensus.tsv`, with the expected read count. Restore the
complete bins or run step 04 again.

---

## Many molecules lost at step 06 (consensus starts inside or after the primer)

**Check the primer.** Compare step 05 and step 06 counts for each sample.
Inspect the 5' ends of discarded consensuses and the reads of their bins.
Step 06 requires the anchored `^target_fwd` primer. A consensus starting
inside or beyond the primer can map to the gene and still fail extraction.

**Check the trimming settings.** Overlaps can begin at the first shared
minimizer, leaving the primer poorly covered. Racon can trim those bases
over successive rounds. In a six-sample PacBio comparison, enabling trimming
lost 1,536 of 12,330 previous step 06 passers (12.5%). All losses were in
bins with mean read length above 1,000 nt, where 1,536 of 2,389 were lost
(64.3%).

**Rerun from step 05** with `consensus_window: auto` (the default), or
from step 04 if the bins have been removed. Auto adds `--no-trimming`.
For a numeric window, including the 500-base setting in v1.2.10, use
`consensus_racon_args: "--no-trimming"` to disable trimming explicitly
(`L3Rseq consensus --racon-args --no-trimming`). Check extraction again.
A primer can still fail, for example if the seed lacks bases or carries
errors near the end.

---

## Extra bases near positions 500, 1,000, 1,500 and later window boundaries

**Symptom.** A consensus has an insertion near a multiple of 500 nt, often
in a run of one base. Most reads lack it. After mapping, an editing site
near the gap may read as neither C nor U.

**Cause.** Racon builds a graph for each window. An extra base from one
read can start the path through the next window even when the other reads
disagree. A scan of 541,294 window boundaries in PacBio bins with at least
ten reads detected 28,634 insertion events in 26,983 bins. Some events
involved several bases. Even a deep bin can have few usable reads at a
particular boundary after quality filtering.

**Use `consensus_window: auto`** (`L3Rseq consensus --window auto`). Each
round uses one untrimmed window for sequences up to 8,000 nt, regardless
of bin depth. Longer sequences use multiple windows to limit memory use
and can still have boundary artefacts. Large windows can increase runtime
substantially in deep bins of long reads. Processor time of step 05 for the
six genes of a PacBio HiFi run (1.2 million bins of three reads or more,
estimated from 6,060 drawn at random by gene and depth):

| Version and settings | Hours of one core |
|---|---|
| this version | 48 |
| v1.2.10 with its defaults | 44 |
| v1.2.10 with `--racon-args "--no-trimming"` | 33 |

By gene it is 0.7 (*nad3-rps12*) to 2.9 times (*nad5a*) the time of v1.2.10
with its defaults. (With these v1.2.10 cut the ends again in every round and
stopped later: after 2.8 rounds instead of 1.6 in deep bins.) For a deep
sample of a long gene (2.8 GB of reads in 5,252 bins) `consensus_window: 500`
takes 39 minutes on one core instead of 93, but the bases added at the window
boundaries come back.

All these times are with the original racon 1.5.0. The patched one of the image
(`racon --version`: `1.5.0-bounded`) gives the same results. It was about five
times faster for the gene with the deepest bins, 1.1 to 2.4 times for samples of the
others, and does not help when the reads have many errors
([code overview](code-overview.md)).

Auto orders overlap groups by read name before Racon and retains the order
of hits for each read. Shuffling the reads of a deep *cob* sample gave
identical FASTAs in a paired test. Both orders yielded 1,180 sequences
from 1,183 bins, with the same three bins without consensus and 1,179
sequences passing step 06. All 24 orders of one four-read bin gave the
same base in auto mode. Reproducibility cannot resolve which allele is
correct when the reads disagree.

**To compare with v1.2.10**, use the same bins, read order, tool versions,
preset, round count and Racon arguments as the old run. Set
`consensus_window: 500` and `consensus_run_vote: false`. Numeric windows
keep the input overlap order. The seven PacBio samples compared with
production also used `consensus_racon_args: "--no-trimming"`. For those
settings the standalone options are
`--window 500 --no-run-vote --racon-args --no-trimming`.

---

## Substitutions near the ends of the consensus that no read supports

**Symptom.** Within about 100 bases of either end the consensus has bases
that only one read of the bin has. In short amplicons they look like editing
sites or conversions near the 5' end, or make step 06 miss the primer.

**Cause.** minimap2 reports an overlap from the first to the last seed match.
A wrong base in the seed read near an end removes the matches there, so all
other reads stop short of it and cannot outvote it.

**Now** (after v1.2.10, `consensus_window: auto`) an overlap is extended to
both ends of the seed read when what is left over is alike in both reads:
up to 50 bases in any case, up to 200 bases when the two leftovers differ
by no more than a tenth of the longer one. In simulated bins with 3% read
errors, bins with a wrong base in the first 100 went from 85 to 16 of 250.
Up to five bases that racon puts in front of the sequence it was given are
cut off, unless more than half of the reads that have the next 16 bases have
them too (then the seed read had lost them).
On this project's test data one of eight listed editing sites, 44CT, came
from two such bases and is gone: 11 of the 14 reads of the two molecules have C
there, as all the simulated molecules have, and both seed reads T.

**Limits.** Reads whose ends really differ by more than that (truncated
molecules, chimeras) are not extended there. With two reads nothing can be
outvoted. Rerun from step 05 to correct an older run.

**First and last bases.** racon can drop the first base or two although the
reads have them, and it keeps an extra first base of the seed read. After
the vote on the runs, the sequence is given the first (last) bases, up to 10,
that more than half of all reads of the bin, and at least three, have in
front of (behind) the same 12 bases. The changes are listed in
`ends_set_to_reads.tsv`. A sequence under 44 bases keeps its ends, and so
does one that has these 12 bases twice. Each read has one strand, for both its
ends and all its runs of one base. It is told by up to six pieces of the
consensus in every stretch between long runs and by the two ends of the read. A
read that has one of the pieces or an end on the other strand counts for
nothing, and so does a read that has none of the pieces unless it shows both
ends. In six genes of a PacBio HiFi run, none of 68.8 million reads had an end
that contradicts the rest of it, and step 05 changed an end of 7,670 of
1,404,311 sequences.
`consensus_run_vote: false` switches this off together with the vote.

---

## Poly(A) tail length in the consensus differs from the reads

**Check the read lengths near the adapter.** Racon's graph can favour a
long path through a run of one base. The numbers below are from six genes of a
PacBio HiFi run (1.40 million bins): 43,401 places with a run of ten bases or
more that at least half of the reads of the bin show, by the median length in
the reads. A run with other bases inside counts as one place here:

| Bases in the reads | racon alone, mean difference | after the vote |
|---|---|---|
| under 20 | +0.3 | +0.1 |
| 20–39 | +1.4 | +0.2 |
| 40–79 | +6.2 | +0.6 |
| 80–149 | +11.6 | +1.6 |
| 150 and more | +16.8 | +2.5 |

**What the vote does.** With `consensus_run_vote: true` (default), step 05
considers every uninterrupted A, C, G or T run of at least ten bases in the
sequence that racon wrote, including runs outside tails:

1. It looks for the 12 bases before the run and the 12 bases behind it in every
   read of the bin. A read shows the run when it has both, each once on its two
   strands together, one behind the other.
2. When **more than half of all reads of the bin, and at least two**, have
   nothing but the base of the run between them, the run gets the middle value
   of the numbers of bases there, over all reads that show the run. For an even
   number of reads that is the mean of the two middle ones, a half rounded up,
   so it can be a length that no read has.
3. Otherwise the run stays as racon wrote it and is listed in
   `runs_left_open.tsv`.

So where a run is judged, a pure run that more than half of all reads have is
the one written, whatever the other reads have. Every run is judged by itself: an error or
another length beside it does not count. Each read has one strand, for all its
runs and both its ends. One that has some parts of the consensus on one strand
and some on the other counts for none. A run is never deleted: a read in which
the 12 bases on the two sides touch counts as one without a pure run.

**The vote neither writes other bases into a run nor takes them out.** In a tail such
as A21 C A13 C A38 the reads differ in the length of every part. The C's of the
reads then stand in different places of racon's graph, and racon can lose them.
In the PacBio run above, the consensus lacks other bases that most of the reads
have at 1% of such places below 40 bases, 18% from 40 to 79 and 59% from 80 on.
Such a run keeps racon's length as well, and is listed (`other_bases`). To study the other bases
of long tails, use the reads and not the consensus.

Where racon did write other bases (A21 C A52), the lengths of the parts are not
voted either (`interrupted`): the length of a part is the place of the base
beside it, and the middle of two places is one that no read shows. This holds
for every part of ten bases or more, whichever end the tract is read from.

| Reason | Meaning |
|---|---|
| `near_end` | there are fewer than 12 bases beside the run |
| `interrupted` | racon wrote other bases inside: behind one to three of them the run goes on with at least 5 bases, also after shorter parts with one other base between them (A20 C A3 C A8). Or the run is one of two of ten bases or more with only such gaps between them: single other bases, or two or three beside a part of at least 5 (A20 CC A3 C A12: both) |
| `next_to_run` | another run of ten bases or more is closer than 12 bases |
| `anchors_not_unique` | the 12 bases on one side are there again in the sequence, or hold another letter than A, C, G, T |
| `too_few_reads` | no more than half of all reads show the run, or only one read does |
| `other_bases` | enough reads show it, and no more than half of all reads have nothing but its base there: the others have other bases inside, or no base at all |

For the first four reasons no read was looked at: the numbers of reads are 0 =
not counted. racon wrote ten identical bases or more in a row at 45,016 places
of the PacBio run: 13,815 got another length, 26,096 had that of the reads
already and 5,105 are listed (3,816 of them `interrupted`), in 4,208 of the
1.40 million bins. **Do not use the length of a listed run as a measurement**,
judge it from the reads. The first and last bases of the sequence are set to
those of the reads in a step of its own, behind the vote, other bases included.
They can lie in a run listed as `near_end`: read `runs_left_open.tsv` together
with `ends_set_to_reads.tsv`.

`runs_set_to_read_median.tsv` in the step 05 sample folder has the old and the
new length, the number of reads that show the run with the fewest and the most
bases there, the reads with the pure run and all reads of the bin. Positions
count from 0 in the sequence as racon wrote it. Voting uses no
reference or primer mask. Errors and repeat sequences can exclude reads,
so the qualifying subset may give a biased estimate. Compare tail lengths
and threshold-based counts using the same settings throughout. To keep
the runs as Racon wrote them, set `consensus_run_vote: false` or pass
`--no-run-vote` to `L3Rseq consensus`.

---

## Short molecules with many mismatches are missing (step 07)

Check `07_map/<barcode>/<sample>/<sample>_mapping_counts.tsv`. The four
categories are first-pass mappings, second-pass mappings, still unmapped
sequences with bases, and empty sequences. Their sum should equal the number
of extracted sequences. Step 07 checks for one primary record per input name.

Short inserts with many edits or 4sU conversions may lack enough exact seeds
to map. The default `lr:hq` chain needs at least three 19-base seeds. In six
PacBio gene datasets, 3.94–23.30% of extracted sequences per gene were
unmapped after the first pass, including empty sequences. The shortest mapped
sequences ranged from 41 to 80 nt by gene. These minima depend on the data.

```yaml
map_preset: "lr:hq"
map_second_pass: "-k11 -w5 -n2 -m20 -s40"
```

By default minimap2 retries nonempty unmapped inserts with shorter seeds
and lower thresholds. It retains the preset and appends `map_second_pass`.
An explicit empty string disables the retry (`L3Rseq map --second-pass ""`).
For spliced RNA against a genomic locus, consider `map_preset: "splice:hq"`
(`L3Rseq map --preset splice:hq`). Check known junctions, unspliced controls
and short terminal exons with that preset. Its scoring and clipping differ
from `lr:hq`. The pipeline rejects `--eqx` and `--sam-hit-only` in either
pass. End correction relies on `M` operations and the input check requires
unmapped records.

Already mapped records stay unchanged in `<sample>_aligned.sam`. Rescued
alignments replace the corresponding unmapped records and carry `XP:i:2`.
`<sample>_second_pass.tsv` lists the rescued primaries. Join it to corrected
results by **sample and QNAME** because step 09 rewrites tags. The full SAM
retains alternative and split alignments for inspection. Variant calling,
correction, export, region counts and depth use primary mappings. A split
molecule should contribute only its primary alignment to these analyses.

**Assess rescue specificity on your reference.** On the six gene references
the retry mapped 65,692 additional sequences, including 59,112 under 100 nt.
None of 94,179 shuffled controls mapped. On a roughly 90 Mb reference,
76 of 15,828 shuffled short sequences mapped with `-s40` and 5 with `-s60`
at `-k11`. Score thresholds are preset-dependent. Compare shuffled and
off-target controls, inspect competing loci and check read orientation.
A primary assignment can still select the wrong repeat copy.

**Check sensitivity to MAPQ.** On the six gene references, 30,403 rescues
had MAPQ below 20. A cutoff can also remove labelled first-pass molecules. Step
11 applies `min_mapq` (default 0, `L3Rseq count --min-mapq`) to counts and
depth. Compare results by pass, length and label status before imposing a
cutoff. The setting does not remove rows from step 10.

In a simulation with a single A as the tail, an end bonus of 10 extended
71.4% of mapped reads past the true end and left 5.1% short. Step 09 offers
an optional sensitivity analysis for clipped conversions. Rerun from
step 07 when changing mapping.

---

## Step 05 takes hours on a few UMI bins (long poly(A) tails)

**Symptom** (v1.2.9 and earlier, or a config file with
`consensus_preset: "lr:hq"`): step 05 of a sample does not end. One `minimap2`
process uses one core for minutes to hours while the other cores of the job
wait, and the same bin does this again in every polishing round.

**Cause**: a UMI bin with hundreds or thousands of reads of a molecule whose
poly(A) tail is several hundred bases long. Each round maps the reads of the
bin onto the bin's seed sequence. In a run of one base every position gives
the same seed, and with the preset alone minimap2 uses a seed that occurs up
to 500 times in the seed sequence (`lr:hq` sets `-U50,500`): every position
of the tail in a read is paired with every position of the tail in the seed.
The time grows with the number of reads and much faster than with the tail
length.

**Check `consensus_preset`.** The default `lr:hq -f 50` filters out
highly repeated seeds, including those from long single-base runs.
An older config can still specify `lr:hq` alone. Update the config or
pass `--preset "lr:hq -f 50"` to `L3Rseq consensus`.

Reads with many errors and little sequence outside the run may have too
few usable seeds left. If the preset with extra options gives no consensus,
step 05 retries from the seed read with the preset alone and reports how
many bins gave a sequence on retry. A tool error stops the sample.

These timings compare presets in an earlier one-core test with four rounds
per bin. Current auto window sizes can change the timings.

| UMI bin (PacBio HiFi, *ccmB*) | `lr:hq` | `lr:hq -f 50` | consensus |
|---|---|---|---|
| 701 reads, tail of 636 A's | 584 s | 2.1 s | same |
| 416 reads, tail of 332 A's | 292 s | 0.6 s | same |
| 1,731 reads, tail of 221 A's | 21 s | 5 s | same |

The earlier comparison found the following differences.

- PacBio HiFi, two genes of one run (128 samples): all 203,480 consensus
  sequences are the same with both settings, including the 330 that hold a
  single-base run of 69 bases or more.
- Nanopore, two runs (31 samples): 196,027 of 196,028 consensus sequences are
  the same. Of the 66 with such a run, 65 are the same and one has a tail of
  70 instead of 78 A's; the four reads of that bin show 42, 62, 70 and 78
  A's. So where the reads themselves disagree about the length of a long
  single-base run, the consensus length of that run can differ by a few
  bases (in the made-up bins with 6% errors: in up to 6 of 60). Nothing else
  was seen to change, and no bin needed the preset alone.

To isolate the preset in your own data, keep the step 04 bins and all
other polishing settings fixed. Use a fresh output directory. The command
below assumes the other settings are at their defaults.

```bash
L3Rseq consensus --input run/04_umi --outdir comparison --preset "lr:hq"
diff -rq run/05_consensus comparison/05_consensus
```

---

## A step fails when the output path has a space or a bracket

**Symptom.** `The output folder must not have a space in its path` (steps 04
and 08; the other steps work), or step 04 stops with "a tool failed" for every sample
(`[` or `]` in the path).

**Cause.** The tools these steps use do not handle such names. Nothing wrong
is written; the run stops.

**Fix.** Use an output folder without spaces and brackets in its whole path.

---

## Editing sites missing from step 08 on spliced genes

Compare `08_variants/<barcode>/<sample>/observed_variants.txt` with
`variants.vcf` and the primary alignments. Step 09 calls mismatches directly
from each corrected alignment. The site list influences which mismatches
it tolerates when walking into a clip or repairing an indel. A missing site
can therefore change a reported end, tail or count. The corrected CSV alone
cannot establish what LoFreq saw.

**Check base alignment quality (BAQ).** LoFreq can miss frequent mismatches
on spliced alignments containing `N` operations. Compare against a run with
`lofreq_args: "--no-baq"` (`L3Rseq variants --lofreq-args --no-baq`).
Hold the mapping fixed, inspect both junctions and unspliced regions, and
rerun from step 08 when changing this setting.

**Check the strand filter.** For these directional libraries, strand
imbalance can reflect the protocol. LoFreq's strand-bias filter can remove
sites with little or no support for the reference base. By default
`lofreq_strand_filter: false` disables that test. LoFreq coverage and
quality filtering and the subsequent `AF > min_af` check still apply.
Use `lofreq_strand_filter: true` (`L3Rseq variants --strand-filter`) to
compare with the earlier policy. A different set of input alignments can
also change the lists.

In a fixed-input comparison with BAQ disabled, we checked reference C
positions with at least ten forward primary bases in corrected alignments
and T in at least half. Disabling the strand test reduced missing sample/site
pairs from 196 of 2,912 to zero in *ccmB* and from 375 of 1,006 to 36 in
*nad5a*. The remaining 36 were missing even before filtering. Changing just
the lists shifted 372 *ccmB* primary ends by 1–9 nt and 68 *nad5a* ends by
1–10 nt with optional restoration off. These shifts measure sensitivity to
the lists. They do not show which end is correct.

**Multiple reference sequences.** Step 08 writes one-based sites such as
`121CT` for a single contig. With multiple contigs it adds the exact FASTA
sequence name and a tab before each site. Step 09 requires this format for
multi-contig site lists, including `--var`. Regenerate old unqualified lists
from step 08. Splice annotation in step 09 requires a single-contig
reference.

---

## Edited sites read as unedited in 4sU-labelled molecules

An edit next to a U-to-C conversion can look like a short shift. For
example, both C bases are edited and the intervening U is converted here.

```text
reference  G T T T C T C G
molecule   G T T T T C T G
```

An alignment with an insertion and deletion can hide all three mismatches.
Inspect the CIGAR before interpreting lower editing in labelled reads.
For 4sU runs, compare two runs from step 09 onwards. Use the following
settings in one and disable repair in the other.

```yaml
count_pattern: "TC"
repair_indel_pairs: true
```

The option `--repair-indel-pairs` in `L3Rseq run` and `L3Rseq correct` tries
a gapless alignment of nearby equal-length insertion/deletion pairs. It also
tests a single indel near the read start. Every mismatch in the proposed
reading must fit `count_pattern` or a listed edit. The repair uses the
sample's list plus sites in at least half of the **nonempty** lists, with
at least two such lists required for sharing. Inspect
`09_correct/indel_repair_run_sites.txt` and each `<sample>_indel_repair.tsv`.

The read-start repair can change POS, aligned span and the leading clip
even with end restoration disabled. It precedes both end walks. The sequence
alone may also fit a genuine indel or a sequencing error. Check unlabelled
controls, leave repair off unless justified and keep the cohort fixed when
comparing settings.

---

## Clipped conversions and uncertain ends in step 09

A 3′ clip starting with C opposite reference T can be a conversion or the
start of a tail. For example, `CTT` against `TTT` fits both readings.
A mismatch near the end can make `lr:hq` clip the last 1–3 templated bases,
depending on surrounding matches. `splice:hq` can clip farther from the
end. A 5′ clip can also hide a conversion near the primer.

**Keep restoration off for the primary comparison.** To assess sensitivity,
rerun from step 09 with the same mappings, site lists, cohort, annotation
and repair settings. Regenerate the CSV, counts and any flags for each run.

```yaml
count_pattern: "TC"
restore_clipped_ends: true
```

`--restore-clipped-ends` is available in `L3Rseq run` and `L3Rseq correct`.
The ordinary right walk allows reference matches and sample-listed edits.
The optional forward-strand walks also use conversions and shared editing
sites. The latter require support in at least half of **all samples with a
mapped SAM**, including empty site lists, with at least two samples required
for sharing. See `09_correct/restored_ends_run_sites.txt`.

* The 3′ walk needs an exact non-A match beyond the last conversion it
  restores. A C followed only by A bases cannot supply this support.
  The 5′ walk requires the whole clip to fit and, if it includes a conversion,
  an exact non-A match somewhere in that clip. Unknown bases stop the walk.
* Each end can add at most `min(4, SC + 1)` conversions, using SC on the
  alignment after any repair and before either walk. A conversion also
  present on an editing list still counts toward the cap. A failed support
  or cap check triggers a retry without conversions. This empirical rule
  allows more terminal conversions on molecules with higher existing SC.
* A walk entering an annotated intron is withheld. Supply `introns` for a
  single genomic locus and verify the parsed introns. A short terminal
  exon can remain clipped and a missing junction is still unresolved.
  A fortuitous match to a tail or adapter can still pass these checks.

With restoration enabled, each corrected record gets `r5` and `r3`
(`restored_5prime` and `restored_3prime` in the CSV). On forward alignments,
`r5` excludes any earlier movement by indel repair and `r3` includes the
ordinary right walk. A positive value alone does not establish that the
option changed the end. On reverse alignments the ordinary alignment is
retained and both tags are −1. The existing end and tail fields describe
alignment-right, which is the molecular 5′ side on reverse alignments.

Each `<sample>_restored_ends.tsv` compares every corrected primary with a
mapped soft clip to the result without restoration. Inspect the baseline
POS, CIGAR, end and tail, `legacy_right_walk`, `SC_without_restoration`,
`SC_change` and `notes`. Check whether an inferred end alone changes a label
assignment. Even without `count_pattern`, matching sequence can move.

### Natural substitutions in the conversion count

A known natural T-to-C change can contribute to the secondary count (SC)
with either restoration setting. For independently established substitutions,
use `exclude_conversions: "known.tsv"` or `--exclude-conversions known.tsv`
with `L3Rseq run` or `L3Rseq correct`. The default excludes nothing. Write
one exact substitution per line, with a literal tab after the FASTA name.
For example, for a known change at one-based position 1251 on a reference
called `target`, create the file with

```bash
printf 'target\t1251TC\n' > known.tsv
```

A single-contig run also accepts bare `1251TC`. The file must contain sites
matching both the reference and `count_pattern`. Keep the mask with the
configuration and use it consistently across conditions. Masked substitutions
remain in `VR` (`All_mismatches`) and do not become noise. They are excluded
from SC (`secondary_editing_count`) and from the existing SC that supports
additional conversions. They can still be aligned and count toward the
per-end cap. Apply the same mask in any separate analysis that recounts
conversions from `VR`.

---

## Missing columns in an empty step 10 CSV

Keep `<sample>_corrected.schema.json` beside `<sample>_corrected.sam`,
including for standalone `L3Rseq export`. The schema records step 09's
optional columns and editing pattern. A single-exon GFF with no parsed
introns adds no splice columns. Empty and populated samples from the same
run should have matching headers.

The quality report uses the recorded pattern to identify editing. On older
files without the schema, editing labels are inferred from counts and the
optional columns of an empty file depend on the settings supplied to the
export step. Rerun steps 09 and 10 together to regenerate the metadata.

---

## Fewer molecules in runs made with v1.2.6 or earlier (UMI reading in step 04, fixed in v1.2.7)

**Symptom**: none in the output itself. In `04_umi/.../umi_ref/umi_trim.log`
cutadapt reports about a quarter of the reads as "too short", and
`umi_cluster_stats.tsv` shows the same number for `total_reads` and
`umis_extracted`.

**Cause**: step 04 (`longread-umi` method) cut the UMI out as the stretch
between the long flank and the 5-base flank, and cutadapt took the first
place where the 5-base flank fits with one error. About a fifth of all
15-base UMIs contain such a place. For these the stretch was shorter than 15
bases, the read was dropped, and with it every read of that molecule. The
share depends on the base composition of the UMIs (21-25% in PacBio runs,
about a third for UMIs with equal base frequencies, as in the test fixture).
Selection depended on the bases in the UMI. The matching rule did not
test the molecule's 3′ end, editing or 4sU label.

Since v1.2.7, step 04 reads the UMI by position (by default the 15 bases
after the long flank) and checks the short flank immediately afterwards.
To compare molecule counts across versions, rerun from step 04 with
consistent settings and a fresh output directory.

## Reads in a UMI bin whose UMI they do not carry (step 04, fixed in v1.2.9)

**Symptom**: none in the tables. In a run made with v1.2.8 or earlier
(`longread-umi` method), compare the UMI of each read
(`04_umi/.../umi_ref/umi.fa`) with the UMI of the bin it was put in
(`umi_ref.fa`, `read_binning/umi_bin_map.txt`): a few reads per thousand
differ from their bin's UMI at many places. With HiFi reads they also differ
from the other reads of the bin in length.

**Cause**: reads were given to bins by mapping the UMI of every bin with BWA
onto all extracted UMIs, written one after the other in one index. BWA also
reported places that begin in one read's UMI and end in the next read's, and
the pipeline did not check that a hit lay inside one UMI. The read in which
such a hit began then joined a molecule whose UMI it does not have. Three
smaller effects of the same step: a bin UMI whose best hit lay across such a
border was flagged unmapped and lost all its hits, so the reads with exactly
that UMI stayed without a bin; hits with a gap were accepted; and hits on the
other strand were accepted (also in the clustering), although every read has
already been turned the same way, so that a UMI read backwards on the other
strand belongs to another molecule.

Measured in a PacBio HiFi run (128 libraries, two genes, 4.1 million reads in
494,207 bins of two or more reads): 18,551 reads (0.45%) sat in a bin whose
UMI differs from theirs by more than one substitution; 16,913 bins (3.4%)
held at least one such read and 207 bins consisted of them by half or more;
362 bin UMIs had lost their hits (1,714 reads without a bin). In most bins
the consensus outvotes one foreign read: 3,146 consensus sequences and 838
rows of the step-10 tables (of 491,157) change with the fix, 409 molecules
appear that were missing and 11 rows are gone. The bins that matter are small
bins made of foreign reads: there a molecule was reported that does not
exist. In 60 Nanopore libraries (four earlier runs, step 04 only) the fix
leaves 0.5% fewer reads in a bin and 0.6% fewer bins of three or more reads.

Version 1.2.9 replaced BWA with same-strand exact matches and a fallback
to a unique bin one substitution away. Ambiguous assignments appear in
`read_binning/umi_ties.txt`. Later versions also join UMI references.
Several differences between a read's UMI and its final bin can therefore
result from a documented join. Check the join table before attributing
them to the old mapping problem.

## One molecule in two UMI bins whose UMIs differ by one base (step 04)

A small bin beside a much larger one can be a copying or sequencing error
in the UMI. It can also be an independent molecule with a similar UMI. Look
at both the exact UMI counts and the insert lengths before interpreting a
change in molecule count. The following rules apply to `longread-umi`.

### How to check a join

1. Find the two UMIs in `04_umi/<barcode>/<sample>/umi_ref/umi_ref.fa`.
   Each reference is an exact UMI seen at least twice. Its `size=` counts
   exact matches before joining. Vsearch still counts distinct UMIs, but
   the pipeline no longer clusters them by similarity or writes `umi_c.fa`
   and `umi_c.txt`.
2. Check `read_binning/umi_joined.tsv` under the same sample. By default a
   possible parent must have at least five times the exact reads of the
   smaller UMI (`umi_join_ratio: 5`). A single substitution qualifies.
   An apparent insertion requires additional evidence from the flanks.
3. Read `status` and `joined_to`. One allowed destination gives `joined`.
   Several distinct destinations give `left_out` and the ambiguous reads
   appear in `read_binning/umi_ties.txt`. If the length test excludes
   every destination, the smaller UMI keeps its bin (`kept_apart`).
   `compared_with` shows the largest immediate neighbour. A chain can
   end at a different UMI.
4. Use `read_binning/umi_bin_map.txt` for individual assignments and
   `read_binning/umi_bin_size_dist.tsv` for final bin sizes and retention.
   Reads without an exact reference can still enter a unique bin through
   a one-substitution match. The writer preserves input order within bins.

To measure sensitivity to the ratio, repeat step 04 in a fresh output
folder with `--umi-join-ratio 0` or `umi_join_ratio: 0`. This disables
joining between references. It preserves the current flank, reference
construction and read assignment rules, so older releases can still give
different results. Compare by barcode, sample and UMI sequence. Numeric bin
names can change between runs. Before using Snakemake in a completed run,
check `--dry-run` for upstream jobs that would replace earlier output.

### A UMI with one inserted base, the length rule, and no clustering (after v1.2.10)

**Insertion evidence.** An extra base between the flanks can shift a
15-base UMI window. For an insertion candidate the short flank must be
exactly one base late in more than half the smaller UMI's reads and in its
usual position in more than half the larger UMI's reads. A tie fails this
test. The fourth field of `umi_ref/umi_reads.tsv` is `s` for the recognized
one-base shift, `n` for the normal position and `o` for other accepted
matches. The third field is the estimated insert length. It excludes the
extra base for `s` reads. `inserted_base_neighbours` counts supported
candidates before the length check. The sample statistic
`umis_joined_inserted_base` counts joined references with an accepted
insertion path.

**Length check.** At `umi_join_length_tol: 20`, at least two reads and a
strict majority of the smaller UMI's reads must lie within 20 bases of
its median length for a veto. The lower middle length is used for an even
count. The veto applies if that median lies more than 20 bases outside the
larger UMI's 10th–90th percentile range. Step 04 checks each immediate
neighbour and each possible final destination. For example, a chain of
uniform groups at 100, 120 and 140 bases cannot carry the 100-base group
into the 140-base bin. A difference of exactly 20 is allowed. Set
`umi_join_length_tol: 0` to disable this check.

These thresholds are empirical. The rule ignores editing and conversion
sites, so distinct molecules with similar lengths can still merge. A
minority with few reads is especially vulnerable. Variable tails or
sequencing errors can also hide a real length difference. Inspect
`read_binning/umi_bin_lengths.tsv` for distinct length groups. A gap
greater than 20 bases starts a new group in this diagnostic table.

**What the PacBio comparison measured.** In a six-gene study, the
substitution-only model without clustering gave 1,409,673 bins. Sequence
alone suggested 5,468 insertion candidates. Of 5,434 pairs with comparable
3′ ends, 5,277 agreed (97%). Requiring flank support reduced the bin count
by 5,302 overall, including two ties. This net change differs from the
number of accepted insertion joins. Across 24 shuffled comparisons, the
mean number of chance pairs fell from 79.5 to 1.0. Agreement at the end
alone cannot establish that two bins came from one molecule.

In the original 419-sample comparison, the old flank with the length
check off gave 1,404,371 bins. With the new flank and length check,
233 references kept their own bin (232 formerly joined, one formerly
tied) and 35 bins disappeared, leaving 1,404,569. These are historical
measurements from before the changes to shifted lengths and chain checks.
In a separate four-sample test of the insertion join alone, 176 CSV rows
disappeared, 170 of them marked `low_reads`. Shared rows kept their 3′
ends and conversion counts. One tail changed.

### Fewer reads after changing the UMI flank

The default long flank `TGGAATTCTCGGGTGCCAAGGA` ends in the base written
by the PCR primer in the tested libraries. The default error limit is
three. The old default ended in C and allowed a rate of 0.2. An old
configuration containing that exact C-ending sequence is automatically
read as the A-ending sequence. Check `umi_ref/effective_flank3.txt` for
the sequence used.

If the C is intentional, pass `--umi-flank3 TGGAATTCTCGGGTGCCAAGGC` to
`L3Rseq umi` or `L3Rseq run`, or use the following configuration. The
last line also restores the historical error rate.

```yaml
umi_flank3: TGGAATTCTCGGGTGCCAAGGC
umi_flank3_literal: true
umi_flank_errors: 0.2
```

The A-ending flank with three errors yielded 7,049 fewer extracted reads
net out of 70,050,235 in the PacBio comparison (about 0.01%). In one
Nanopore run the net decrease was 4,847 out of 1,243,120 (0.39%). That
net change included 4,878 lost reads and 31 gained reads. Another 42
shared reads changed UMI calls. Compare read identities and the expected
primer sequence as well as the total yield when evaluating another library.

### Step 04 stops or a sample is empty

- Make the first whitespace-delimited FASTQ identifier unique within each
  sample. Changing only the comment leaves the same key. Duplicate keys
  among extracted reads stop `longread-umi` because they can send reads to
  the wrong bin.
- A sample with fewer than ten input reads is skipped before either UMI
  method runs. An eligible sample with no usable bin gets an empty
  `UMIclusterfull/` and `no_umi_bins.txt`. Check the flank or probe and
  minimum bin size. A run with no usable sample fails.
- Tool errors and failed bin staging stop the step. For `longread-umi`,
  compare the kept entries in `read_binning/umi_bin_size_dist.tsv` with
  the staged FASTQs before step 05 cleanup. Check permissions and free
  space if linking and copying both fail.
- `... has <sample>, which is not in this run` means that an earlier result
  belongs to a sample that is not among the present ones with enough reads.
  Check the demultiplexed FASTQs and use a fresh output folder for a changed
  set of samples. The tables would show the earlier sample.

## The same molecule in several UMI bins, or in several samples

A small bin can resemble a larger one if a PCR product primes on another
molecule or a product acquires another sample's index after pooling.
Independent molecules can also share a common end or UMI. Use step 12
to assess how much these possibilities affect an analysis.

```bash
L3Rseq flag-bins --input /path/to/run --low-reads
```

Omit `--low-reads` for just the copy and carry-over checks. In a configured
run use `flag_bins: true` and optionally `flag_low_reads: true`. Step 12
reads corrected primary alignments from step 09 and uses step 04 UMI
references for carry-over. It writes tables under `12_flags/` and leaves
the BAM, CSV and counts unchanged.

Join `bin_flags.tsv` by barcode, sample and read name. One bin can have
several rows. The default checks have different meanings.

- **`copy`** identifies a rare combination of reference, 3′ end, tail
  length, mismatches and indels within a sample. The largest bin must have
  at least three times as many reads as the others combined. The rarity
  check uses other samples of the barcode. See `copy_test` for skipped tests.
- **`carryover`** compares a bin with the largest bin carrying its UMI in
  another sample. The partner must have at least three times as many reads,
  map to the same reference and end within two bases. Missing UMI references
  prevent this comparison. Inspect `carryover_check.tsv` for excess end
  agreement relative to shuffled pairs, particularly for large partners.
- **`low_reads`** indicates unusually low depth for the bin's length. It
  supplies a local typical read count without assigning a parent. Inspect
  `library_check.tsv` for concentration of reads in a few very large bins.

### How the low-read threshold works

Step 12 uses the length of the step 09 SAM `SEQ` field, including the
tail. It groups bins by barcode, sample and reference sequence name.
Genes on one contig can therefore share a comparison group. Bins without
a known length and groups with fewer than 61 usable bins are skipped.

1. For each length, take all bins within ±25 bases (`--low-reads-span`).
   If there are fewer than 61, add the nearest lengths until there are at
   least 61 (`--low-reads-window`). Include all bins tied in distance.
2. Sort bins by increasing read count. Find the count at which the
   cumulative number of reads reaches a quarter of the neighbourhood's
   reads. Keep bins with at least one eighth of that count for the median.
3. Take the median of their read counts once. Mark any bin at the focal
   length whose count is strictly below one eighth of that median.

The span smooths abrupt changes at common lengths. In a PacBio *cob*
comparison, 10,526 of 214,962 bins became shorter, including 366 shortened
by 3–11 bases. The v1.2.10 rule changed 3,817 marks and the current rule
changed 69. Moving a single bin by one base changed at most 327 other
marks under the old rule and seven under the current one. Rerun the
command above on the same corrected SAMs to update the tables.

**Read the summary locally.** In `bin_flags_summary.tsv`, `bins_marked`
counts bins with a copy or carry-over mark. `bins_with_any_mark` also
includes `low_reads`. Check `low_reads_test` for skipped references.
`typical_reads_most_common_length` describes just the most frequent length
on the reference with the most bins. A typical value of 16 or less rules
out a mark **at that length** when the minimum bin size is two. Other
lengths may still have marks. One *nad3-rps12* sample had a modal-length
value of six and 668 marks elsewhere.

**How strong is the evidence?** The following historical comparison used
five genes from one 4sU-labelled PacBio run. A testable bin had at least
five T→C conversions. A proxy match required another bin of that gene
with at least three times the reads, an end within two bases, at least
four shared conversion sites and a Jaccard similarity of at least 0.8
(shared sites divided by all distinct sites).

| Measure | *ccmB* | *ccmC* | *nad6* | *cob* | *nad3-rps12* |
|---|---:|---:|---:|---:|---:|
| Median of sample typical counts at the most common length | 190 | 31 | 13 | 1,952.5 | 133.5 |
| Bins marked `low_reads` | 17,868 | 12,624 | 5,473 | 146,231 | 13,581 |
| Also marked copy or carry-over | 58% | 69% | 45% | 51% | 44% |
| Proxy matches among testable marked bins | 898/1,121 | 680/798 | 136/207 | 4,922/5,887 | 491/610 |
| Proxy matches among testable unmarked bins | 1.0% | 2.0% | 1.2% | 3.2% | 0.4% |

A proxy match suggests duplication but cannot establish its cause. The
comparison covers only molecules with many conversions. Amplification,
tail length and isoform mixtures affect which bins are marked. A single
large neighbour can dominate the threshold, while a group of mostly small
bins may have few marks. Compare results with and without marked bins,
especially in shallow libraries or when comparing labelled and unlabelled
molecules.

---

## Reads assigned to the wrong RPI of a close pair

**Symptom**: none visible — step 03 reports nothing unusual. A few reads per
sample carry a barcode that is one edit from two RPIs.

**Cause**: `demux_error_rate: 1` allows one edit, insertions and deletions
included. The 36 standard RPIs differ at 3 or more positions, but 12 pairs are
only 2 edits apart once indels count (RPI_1/RPI_9, RPI_7/RPI_31, RPI_8/RPI_12,
RPI_8/RPI_25, RPI_11/RPI_24, RPI_13/RPI_15, RPI_14/RPI_27, RPI_25/RPI_31,
RPI_26/RPI_34, RPI_29/RPI_32, RPI_29/RPI_36, RPI_33/RPI_34). Example: RPI_1
(index `CGTGAT`) with its G deleted and RPI_9 (`CTGATC`) with its C deleted
both read `ACGAGATCTGATGTGACTG`. cutadapt gives such a read to the RPI listed
first in `rpi_fasta`.

**Effect**: only libraries that use both RPIs of a pair. On PacBio HiFi data
0.03-0.31% of reads were tied. With `umi_size_thresh` >= 2 a misassigned read
is usually a singleton UMI in the wrong sample and is dropped, so molecule
counts barely change; read-level and UMI-bin statistics shift slightly.

**Solution**: set `demux_drop_ambiguous: true` (`L3Rseq demux --drop-ambiguous`
for the standalone subcommand) and re-run from step 03. Tied reads go to
`03_demux/<bc>/<bc>_unclassified_ambiguous.fastq`, counted per RPI in
`<bc>_ambiguous_report.tsv`. `cutadapt --no-indels` also removes the ties but
discards every read with a barcode indel (~4.4% of HiFi reads).

---

## "Unknown option" errors

**Symptom**: `ERROR: unknown option --foo` when running a subcommand.

**Cause**: Options vary by subcommand. Using a flag with the wrong subcommand
triggers this error.

**Solution**: Check the help for the specific subcommand:

```bash
L3Rseq run --help
L3Rseq count --help
L3Rseq regions --help
L3Rseq viewer --help
```

Common mistakes:
- `--pattern` is for `L3Rseq run` / `L3Rseq variants`, not `L3Rseq count`
- `--regions` is for `L3Rseq count`, not `L3Rseq run`
- `--method` is for `L3Rseq run` / `L3Rseq umi`, not other subcommands
- `--dir` is for `L3Rseq viewer`, not `L3Rseq run` (use `--outdir` instead)

---

## Viewer shows no tracks / "No BAM files found"

The viewer discovers datasets by scanning for directories containing `07_map/`
or `09_correct/`. BAM files must be sorted and indexed (`.sort.bam` +
`.sort.bam.bai`). Verify files exist, restart the viewer with `L3Rseq viewer
--stop && L3Rseq viewer --dir <outdir>`, and check what the server sees via
`curl http://localhost:8080/api/datasets`.
