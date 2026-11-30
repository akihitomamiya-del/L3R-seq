# Attribution

This directory contains scripts adapted from the
[longread_umi](https://github.com/SorenKarst/longread_umi) project by
Søren M. Karst and Ryan M. Ziels, licensed under GPL-3.0.

## Modified files

| File | Change |
|---|---|
| `scripts/dependencies.sh` | Replaced hardcoded usearch with vsearch and added compatibility flags |
| `scripts/consensus_racon.sh` | Uses `$USEARCH_SORTOUT_FLAG` for vsearch compatibility; passes all words of `-a` (extra racon arguments) to racon, not just the first; the seed is the read of median length (was the usearch centroid); the bins are worked through by shells started with xargs, several bins per shell (was one GNU parallel job per bin); polishing stops when a round returns the sequence it was given (the remaining rounds would return it again; `L3RSEQ_RACON_ALL_ROUNDS=1` runs all rounds); the consensus file lists the sequences in the order of the bin numbers (was the order of the directory listing) |

## New files

| File | Description |
|---|---|
| `scripts/umi_binning_single.sh` | Single-UMI binning for 3' RNA-seq libraries (based on the dual-UMI `umi_binning.sh` design) |

## Unmodified files

| File | Description |
|---|---|
| `longread_umi.sh` | Original dispatcher (entry point for `longread_umi` conda command) |

## Reference

Karst SM, Ziels RM, Kirkegaard RH, Sørensen EA, McDonald D, Zhu Q,
Knight R, Albertsen M. (2021). High-accuracy long-read amplicon sequences
using unique molecular identifiers with Nanopore or PacBio sequencing.
*Nature Methods*, 18, 165-169.
