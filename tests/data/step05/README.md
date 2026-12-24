# Step 05 fixtures

`noisy_polya_bin.fastq`: one UMI bin of four made-up reads with many errors (3% substitutions, 3% insertions or
deletions): 21-base gene primer, 27 bases of body, a tail of about 150 A's, then the 83 bases of the adapter side.
With the minimap2 setting `lr:hq -f 50` the seeds of the tail are left out and the few error-free seeds outside it
do not place the reads: racon returns no sequence. With `lr:hq` alone the bin gives a consensus. The test suite
uses it to check that such a bin is polished again with the preset alone (`consensus_racon.sh`).
