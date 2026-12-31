[README](../README.md) | [Adaptation](adaptation.md) | [Requirements](requirements.md) | [Code Overview](code-overview.md) | [Development](development.md)

---

# Run folders

The output folder of a run (`--outdir`, `output_dir`) holds **one run**: one set of
raw reads, one configuration, one version of the pipeline.

**Use a fresh output folder for other raw reads, other settings or another version
of the pipeline**, and keep the old one. This is the simplest way, and the results of
the two runs can be compared.

## What you can do

| You want to | Do this |
|---|---|
| Analyse a data set | Give an output folder that does not exist yet. |
| Go on after a stop or an error | Fix the cause and start the same command again. What is finished is kept. |
| Make a step again | Delete its folder and those of the later steps, and start the same command again. |
| Add a library | Put its folder beside the others in `input_dir` and start the same command again. Steps 09 to 12 run again for all samples, and after a finished `L3Rseq run` without `--keep-intermediates` also step 04. |
| Try another setting of a later step | A fresh output folder with `L3Rseq run --input <first run> --start-at N`. The steps before N are links to the first run, which is only read. |
| Start from reads that were joined or demultiplexed elsewhere | `L3Rseq run --input <folder> --start-at 2` (`<barcode>.fastq.gz`) or `--start-at 4` (`<barcode>/<barcode>_<RPI>.fastq`). The reads are taken as they are, and a note says so. |
| Save disk space | See [below](#saving-disk-space). |

Both launchers can work on the same run folder, one command at a time.

When a setting, the reference or the pipeline has changed, the same command in the
same folder repeats the steps concerned and all steps after them. The earlier results
of these steps are replaced. Other raw reads are refused.

## Records

Every finished result has a record in the hidden folder `.l3rseq` of the run: the
settings and the code of its step and of all steps before it, and checksums of the
files that it was made from and of its own files. Before a step changes anything, the
records are compared with the files:

- a result that is missing or was not finished is made;
- a result that was changed is refused by Snakemake and by every step that reads it.
  `L3Rseq run` and the single commands make a changed result of their own steps again
  without a message, so keep edited copies outside the step folders;
- a result that belongs to another run or does not fit the steps before it is refused,
  with a sentence that says what to do.

A single command (`L3Rseq export`, `count`, `flag-bins`, ...) compares what it reads, the
results of the steps before and its own output. It does not notice missing or damaged
tables of other steps. Only the complete workflows, `L3Rseq run` and Snakemake with the
config file of the run, compare all their steps.

`L3Rseq run --start-at N` compares the content of the files that step N reads, and the
size of the others. Snakemake compares the content of all finished results; a file is
read again only when its size or its times are not those in the record.

Copy or move a run folder as a whole, with `.l3rseq`. Do not edit the records, and do
not put results of another run into the folder. Notes and tables of your own are in
nobody's way.

## Results without a record

Runs of v1.2.10 and earlier and results of other programs have no records. Nothing
tells whether their files belong together. Analyse the raw reads again in a fresh
output folder. To use such results as they are, at your own responsibility, set
`L3RSEQ_UNCHECKED_INPUT=1` for the command and give another output folder:

```bash
L3RSEQ_UNCHECKED_INPUT=1 L3Rseq run --input old_run --outdir new_run --start-at 9 --ref ref.fa
L3RSEQ_UNCHECKED_INPUT=1 L3Rseq count --input old_run --outdir new_tables --regions regions.tsv
```

The same switch accepts the results of steps whose code has changed since.

## Saving disk space

In a finished run the folders `01_concat`, `02_trim`, `03_demux` and `04_umi` can be
deleted, and the raw reads can be moved away. Snakemake still finds steps 05 to 12 up to
date; the barcode folders in `input_dir` must stay, but may be empty. `L3Rseq run` needs
`--start-at 6` or a later step then. Two things need `04_umi`: other settings of step 05,
and the search of `flag-bins` for carry-over (`umi_ref/umi_ref.fa` of each sample).

`L3Rseq run` deletes the bins of step 04 at its end unless `--keep-intermediates` is
given. Snakemake keeps them.

## Messages

| Message | What to do |
|---|---|
| `Use a fresh output folder.` | The folder holds results of other reads, of another run or without a record. They were left as they are. |
| `Start again at step N, or use a fresh output folder.` | `L3Rseq run --input <run folder> --outdir <run folder> --start-at N` with the other options of the run (for step 1: the original command). With Snakemake delete the folder of step N and start again. |
| `Delete <folder> and start again.` | A file of a finished result was changed or deleted. Snakemake makes the folder and what follows again. |
| `step N was not finished for ...` | The step failed or was stopped. Start the same command again, or start at step N. |
| `another L3Rseq command is at work in ...` | Wait until it has ended. Programs that a killed command left behind count too: look for them with `ps -ef`. |
| `... was changed while step N was at work` | The file was still being copied, or somebody edited it. Nothing was recorded. Start again when the file is complete. |
| `Refusing to write through the link ...` | The folder belongs to another run. Use a fresh output folder and give the other run as `--input`. |
| `NOTE: ... has no records of this pipeline for ... The reads are taken as they are.` | Reads from elsewhere, or of v1.2.10 and earlier. Whether they belong to the raw reads in `input_dir` cannot be told. |
| `NOTE: ... is not compared with that of the results` | A file or BLAST database of the run is not there any more. This command does not read it. |
| `Directory cannot be locked` (Snakemake) | Snakemake was killed, or another one runs in the same working folder. When none is running, start it once with `--unlock` added. |
| `The files below seem to be incomplete` (Snakemake) | Snakemake was killed. Start it once with `--rerun-incomplete` added. |

---

[README](../README.md) | [Adaptation](adaptation.md) | [Requirements](requirements.md) | [Code Overview](code-overview.md) | [Development](development.md)
