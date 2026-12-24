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

**Symptom**: Step 09 prints `WARNING: BLAST search of right clips is OFF`,
every read has `TL:i:0`, and there is no `*_chimeric_rightclip.sam`.

**Cause**: The BLAST databases are not in the repository or the image; they
are built locally.

**Solution** (no conda environment is needed; `makeblastdb` is on the PATH):

```bash
# Arabidopsis TAIR10 (downloads; not possible behind the AI Agent Sandbox firewall)
bash scripts/setup_blast_db.sh

# Your own sequences
bash scripts/setup_blast_db.sh --organelle-fasta my_mtDNA.fa --transcriptome-fasta my_cDNA.fa
```

Pass `--blast-db resources/blast/mydb/mydb_db` to `L3Rseq run` or `L3Rseq correct`.
Mock databases for testing are in `resources/blast/mock_chrm/` and `mock_cdna/`.

---

## Empty pipeline output

**Symptom**: Pipeline steps complete but output directories are empty or contain
no reads.

**Cause**: Usually an input directory structure mismatch. The pipeline expects
the barcode/RPI hierarchy created by steps 01-03.

**Solution**:

1. Verify the step-03 output: `<outdir>/03_demux/<barcode>/<barcode>_RPI_<n>.fastq`
   (`03_demux_all/` exists only after the RPI filter of the scripts in `examples/`)
2. Check the RPI barcode file matches your library prep
3. For re-runs, `rm -rf runs/MyRun` first -- leftover `03_demux_all/` breaks
   RPI filtering
4. Check the log file (`l3rseq_*.log` in the output directory)

---

## Many molecules lost at step 06 (consensus starts inside or after the primer)

**Symptom**: For some genes, step 06 (target extraction) keeps only a fraction
of the UMI consensus sequences (e.g. 30-60%), while other genes keep >95%. The
discarded consensus sequences map to the target, but their 5' ends start at a
fixed position just inside or after the `target_fwd` primer.

**Cause**: racon's default consensus end-trimming (step 05). Each read is
aligned to the seed from its first shared minimizer, so the first bases of the
seed look uncovered and racon trims them; repeated polishing rounds can cut
further. The cut position depends only on the sequence, so it is the same for
every molecule of a gene. Step 06 requires the primer at the 5' end
(`^target_fwd`), so those molecules are discarded. The raw reads are fine.

**Check**: map the step-05 consensus to the reference and look at the 5' start
positions; or compare `05_consensus` counts with `06_extract` counts per RPI.

**Solution**: disable racon's trimming and re-run from step 05:

```yaml
consensus_racon_args: "--no-trimming"
```

(`L3Rseq consensus --racon-args --no-trimming` for the standalone subcommand.)
The consensus body is unchanged; only the trimmed ends are kept.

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

**Fix**: the default is now `consensus_preset: "lr:hq -f 50"` (the preset,
then a further minimap2 option; `lr:hq` until v1.2.9). `-f 50` leaves out
seeds that occur more than 50 times in the seed sequence, which only a
single-base run of 69 bases or more produces; the reads are still placed by
the seeds outside the run. For a seed sequence without such a run minimap2
works exactly as before, because 50 is also the lower limit of the preset. A
config file written for an earlier version keeps its own line: add ` -f 50`
there. `L3Rseq consensus --preset "lr:hq"` gives the old setting.

A bin that gives no consensus with the options of the setting is polished
again with the preset alone, as until v1.2.9, so the option cannot cost a
molecule; step 05 says how many bins of a sample that were. This matters for
reads with many errors and little sequence outside the run, where too few
error-free seeds are left to place the reads: in made-up bins of 4 reads
with 6% errors and a tail of 150 A's, 1 to 6 of 60 bins gave no consensus
with `-f 50` alone (1 of 60 with 300 bases between primer and tail, 6 of 60
with 27). It did not happen in the real runs below.

Measured, one core, four polishing rounds per bin:

| UMI bin (PacBio HiFi, *ccmB*) | `lr:hq` | `lr:hq -f 50` | consensus |
|---|---|---|---|
| 701 reads, tail of 636 A's | 584 s | 2.1 s | same |
| 416 reads, tail of 332 A's | 292 s | 0.6 s | same |
| 1,731 reads, tail of 221 A's | 21 s | 5 s | same |

What it changes in the sequences:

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

Check on a run of your own (the bins of step 04 must still be there): make
the consensus again with the other setting into another folder and compare
the files.

```bash
L3Rseq consensus --input <run>/04_umi --outdir <new> --preset "lr:hq"   # plus --racon-args as in the run
diff -rq <run>/05_consensus <new>/05_consensus
```

---

## Editing sites missing from step 08 on spliced genes

**Symptom**: For an intron-containing gene mapped with `splice:hq`, the step-08
site list (`08_variants/<bc>/<rpi>/observed_variants.txt`) lacks sites that
many molecules clearly carry (compare with the `All_mismatches` column of the
step-10 CSV).

**Cause**: LoFreq's BAQ (base alignment quality) recalibration on alignments
that contain `N` (intron) operations down-weights real mismatches.

**Effect**: Per-molecule editing counts and `All_mismatches` are computed from
the alignments and are not affected. Step 09's tail correction uses the step-08
list to tolerate edited bases in the 3' soft clip, so molecules ending just
before a missed site can get an overstated 3' tail.

**Solution**: disable BAQ and re-run from step 08:

```yaml
lofreq_args: "--no-baq"
```

(`L3Rseq variants --lofreq-args --no-baq` for the standalone subcommand.) On
unspliced genes this changes the site list little or not at all.

---

## Edited sites read as unedited in 4sU-labelled molecules

**Symptom**: In a run with 4sU labelling (`count_pattern: "TC"`), molecules
with many U-to-C conversions look less edited than unlabelled molecules of the
same kind, at editing sites that have a U next to them. The affected reads
carry an insertion and a deletion of the same length a few bases apart (or one
of the two right after the read start).

**Cause**: A molecule that is edited at such a site AND has the neighbouring U
converted reads like the reference shifted by one or two bases:

```
reference  G T T T C T C G      (editing sites: both C)
molecule   G T T T T C T G      edited at both, the U between them converted
```

The true reading has three mismatches. minimap2 (`lr:hq`) writes one inserted
and one deleted base instead. The edited sites then read as reference C or as
deleted, and the conversion is not counted. The more conversions a molecule
has, the more often this happens, so it looks like an effect of labelling on
editing.

**Solution**: switch the repair on and re-run steps 09 and 10:

```yaml
repair_indel_pairs: true
```

(`--repair-indel-pairs` for `L3Rseq run` and `L3Rseq correct`.) Step 09 then
re-reads every such pair without gaps and keeps the new reading only if each
mismatch in it is a `count_pattern` conversion or an editing site of the
step-08 list (`observed_variants.txt`, or the `--var` file; the sites that at
least half of the samples of the run list are used for every sample, see
`09_correct/indel_repair_run_sites.txt`). The corrected
BAM, the tags and the CSV carry the repaired alignment;
`09_correct/<bc>/<rpi>/<rpi>_indel_repair.tsv` lists the repaired reads with
their alignment before and after. The 3' end, the tail and the reference span
of a read do not change.

Leave the option off for runs without 4sU: there the same pattern arises only
from a sequencing or PCR error (about 0.04% of reads in one data set) and the
output stays identical to earlier versions. Not repaired: other indels that a
conversion can cause away from editing sites (for example a converted U that
lengthens a C run); these do not change editing calls.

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
Which molecules were lost depends on the UMI sequence only: lost and kept
molecules had the same 3' ends, editing and 4sU label.

**Fix**: since v1.2.7 the UMI is read by position (the 15 bases after the
long flank; the short flank is checked right behind them). Earlier outputs
are valid. To recover the molecules, run again from step 04 (steps 04 and 05
are most of a run's time). Do not compare molecule counts of runs made before
and after the fix.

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

**Fix**: since v1.2.9 a read joins the bin whose UMI its own 15 bases equal,
or else the only bin one substitution away (same strand, no gap). A read one
substitution from two or more bins is left out and listed in
`read_binning/umi_ties.txt`. BWA is no longer used. To correct an earlier
run, run again from step 04. Bin names (`umi123bins`) can shift between the
versions in a few samples, because clusters are numbered by size: match bins
of two runs by their UMI sequence (`umi_ref.fa`), not by name.

## The same molecule in several UMI bins, or in several samples

**Symptom**: A few molecules have hundreds of reads (typically long products
that the library preparation favours), and next to such a bin there are bins
of 2-5 reads with exactly the same 3' end, tail and mismatches under other
UMIs, in the same sample or in other samples of the run.

**Cause**: In the PCR, products can prime on each other. A short product
that carries a UMI primes on a finished molecule: the molecule gets another
UMI (a *copy*, in the same sample), or, after the samples are pooled, the
index of another sample (*carry-over*; the UMI then stays the same). The
copy's UMI is unrelated to the original one, so UMI clustering cannot merge
it.

**Solution**: mark such bins and leave them out downstream where it matters:

```bash
L3Rseq flag-bins --input <run_dir>        # or flag_bins: true (Snakemake)
```

`12_flags/bin_flags.tsv` lists the marked bins with the bin they derive from.
No file of the pipeline is changed; join the table by barcode, sample and
read name. Read `carryover_check.tsv` first for a new kind of library: the
carry-over mark relies on bins with the same UMI and many more reads in
another sample having the same 3' end far more often than shuffled pairs.
`library_check.tsv` shows how uneven a library is: reads per bin by 3' end
and the share of the reads that bins with 100 reads or more take.

The marks are a lower bound. Copies of molecules that are common in every
sample (for example the mature, fully edited form) cannot be told from
separate molecules and are not marked, and only exact copies are found (a
copy whose consensus differs by one base is not).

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
