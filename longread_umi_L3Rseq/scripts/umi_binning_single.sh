#!/bin/bash

# DESCRIPTION
#    Script for binning long reads based on a single UMI. Part of
#    longread_umi. Designed for 3' RNA-seq libraries with one UMI
#    within the adapter structure.
#
#    Uses cutadapt --revcomp for orientation-independent UMI extraction,
#    usearch for clustering, and BWA for read-to-bin assignment.
#
# IMPLEMENTATION
#    author   Based on umi_binning.sh by Søren Karst and Ryan Ziels
#             (https://github.com/SorenKarst/longread_umi)
#             New script for L3Rseq (2026) — not part of the original project
#    license  GNU General Public License

USAGE="
-- longread_umi umi_binning_single: Single-UMI detection and read binning.
   For libraries with a single UMI flanked by known adapter sequences.
   Uses cutadapt --revcomp for orientation-independent UMI extraction.

usage: $(basename "$0" .sh) [-h] (-d file -o dir -f string -r string)
(-l value -n value -t value)

where:
    -h  Show this help text.
    -d  Reads in fastq format (pre-trimmed/filtered).
    -o  Output directory.
    -f  5' UMI flanking sequence (e.g., CTGAC).
    -r  3' UMI flanking sequence (e.g., TGGAATTCTCGGGTGCCAAGGC).
    -l  UMI length [Default: 15].
    -n  Minimum bin size [Default: 4]. Bins below this are moved
        to bins_small/ for inspection.
    -t  Number of threads [Default: all available].
"

### Terminal Arguments ---------------------------------------------------------

# Import user arguments
while getopts ':hd:o:f:r:l:n:t:' OPTION; do
  case $OPTION in
    h) echo "$USAGE"; exit 1;;
    d) READ_IN=$OPTARG;;
    o) OUT_DIR=$OPTARG;;
    f) FLANK5=$OPTARG;;
    r) FLANK3=$OPTARG;;
    l) UMI_LENGTH=$OPTARG;;
    n) MIN_BIN_SIZE=$OPTARG;;
    t) THREADS=$OPTARG;;
    :) printf "missing argument for -%s\n" "$OPTARG" >&2; exit 1;;
    \?) printf "invalid option for -%s\n" "$OPTARG" >&2; exit 1;;
  esac
done

# Check missing arguments
MISSING="is missing but required. Exiting."
if [ -z ${READ_IN+x} ]; then echo "-d $MISSING"; echo ""; echo "$USAGE"; exit 1; fi
if [ -z ${OUT_DIR+x} ]; then echo "-o $MISSING"; echo ""; echo "$USAGE"; exit 1; fi
if [ -z ${FLANK5+x} ]; then echo "-f $MISSING"; echo ""; echo "$USAGE"; exit 1; fi
if [ -z ${FLANK3+x} ]; then echo "-r $MISSING"; echo ""; echo "$USAGE"; exit 1; fi

# Defaults
if [ -z ${UMI_LENGTH+x} ]; then UMI_LENGTH=15; fi
if [ -z ${MIN_BIN_SIZE+x} ]; then MIN_BIN_SIZE=4; fi
if [ -z ${THREADS+x} ]; then THREADS=$(nproc 2>/dev/null || echo 1); fi

### Source dependencies --------------------------------------------------------
. $LONGREAD_UMI_PATH/scripts/dependencies.sh

# Suppress tool diagnostic output unless --verbose
_TOOL_STDERR=/dev/null
[ "${L3RSEQ_VERBOSE:-0}" = "1" ] && _TOOL_STDERR=/dev/stderr

# Exit status of this script: 1 = the reads gave no usable UMI (the two
# "ERROR: No UMI..." messages below; normal for an RPI that is not in the
# library), 2 = a tool failed (killed, out of memory or disk, not installed).
# Until v1.2.2 tool failures were not checked: the script went on with a
# partial or empty file and reported fewer bins, or none, as a normal result.
tool_failed() {
  echo "[umi_binning_single] ERROR: $1 failed (exit status $2). Re-run with --verbose to see the tool's messages." >&2
  exit 2
}

### Setup output directories ---------------------------------------------------
mkdir -p $OUT_DIR
TRIM_DIR=$OUT_DIR/trim
UMI_DIR=$OUT_DIR/umi_ref
BINNING_DIR=$OUT_DIR/read_binning
mkdir -p $TRIM_DIR $UMI_DIR $BINNING_DIR $BINNING_DIR/bins

# Symlink input reads for downstream compatibility
ln -sf "$(cd "$(dirname "$READ_IN")" && pwd -P)/$(basename "$READ_IN")" "$TRIM_DIR/reads_tf.fq"

### Extract UMIs with cutadapt -------------------------------------------------
echo "[umi_binning_single] Extracting UMIs with cutadapt --revcomp..."

# Reverse the adapter search order: use reverse-complements so the long,
# specific FLANK3_RC (22bp) is searched first as the 5' adapter in -g.
# This avoids spurious matches from the short FLANK5 (5bp).
# With --revcomp, cutadapt handles both read orientations.
FLANK3_RC=$(echo "$FLANK3" | tr 'ACGTacgt' 'TGCAtgca' | rev)
FLANK5_RC=$(echo "$FLANK5" | tr 'ACGTacgt' 'TGCAtgca' | rev)

# The UMI is the $UMI_LENGTH bases that follow the long flank; the short flank must
# then stand right behind them (at most one substitution). Until v1.2.6 cutadapt
# searched the short flank as the second part of a linked adapter
# (-g "${FLANK3_RC}...${FLANK5_RC}"): it took the FIRST place where the 5-base
# flank fits with one error, also inside the UMI, and the read was then dropped
# as "too short". About a fifth of all UMIs contain such a place, so a fifth of
# the molecules were lost (all reads of a molecule have the same UMI).
#
# A read longer than cutadapt's 4 MB input buffer stops it ("record does not
# fit into buffer") after part of the reads; then it is run again with a 64 MB
# buffer and, if needed, on one core (no limit). Same output either way.
for CUTADAPT_EXTRA in "" "--buffer-size=64000000" "--cores=1"; do
  CUTADAPT_RC=0
  $CUTADAPT -j $THREADS -e 0.2 -O 11 \
    --discard-untrimmed \
    --revcomp \
    -g "${FLANK3_RC}" \
    -o $UMI_DIR/umi_flank_trimmed.fq $CUTADAPT_EXTRA \
    $TRIM_DIR/reads_tf.fq > $UMI_DIR/umi_trim.log 2>&1 || CUTADAPT_RC=$?
  [ "$CUTADAPT_RC" -ne 0 ] && [ "$CUTADAPT_EXTRA" != "--cores=1" ] \
    && grep -q 'does not fit into buffer' $UMI_DIR/umi_trim.log || break
  echo "[umi_binning_single] A read is too long for cutadapt's input buffer; running cutadapt again."
done
if [ "$CUTADAPT_RC" -ne 0 ]; then
  tail -n 3 $UMI_DIR/umi_trim.log >&2
  tool_failed "cutadapt (UMI extraction)" "$CUTADAPT_RC"
fi

# Keep a read when the short flank stands right behind the UMI, with at most one
# error (a substitution, or one base missing or added after the flank's first
# base: the reads cutadapt kept before are all kept, with the same UMI).
$GAWK -v n="$UMI_LENGTH" -v f="$FLANK5_RC" '
  function flank_follows(s,    L, i, d, a, b) {
    L = length(f)
    if (length(s) < n + L - 1) return 0
    a = substr(s, n + 1, L); d = 0
    for (i = 1; i <= L; i++) if (substr(a, i, 1) != substr(f, i, 1)) d++
    if (d <= 1) return 1
    a = substr(s, n + 1, L - 1); b = substr(s, n + 1, L + 1)
    for (i = 2; i <= L; i++) {
      if (substr(f, 1, i - 1) substr(f, i + 1) == a) return 1                       # one base of the flank missing
      if (length(b) == L + 1 && substr(b, 1, i - 1) substr(b, i + 1) == f) return 1 # one base added
    }
    return 0
  }
  NR%4==1 { h = $0 }
  NR%4==2 { s = $0 }
  NR%4==0 {
    total++
    if (flank_follows(s)) { print h "\n" substr(s, 1, n) "\n+\n" substr($0, 1, n); kept++ }
  }
  END { printf "reads with the long flank: %d; UMI followed by the short flank: %d\n", total, kept > "/dev/stderr" }
' $UMI_DIR/umi_flank_trimmed.fq > $UMI_DIR/umi_extracted.fq 2>> $UMI_DIR/umi_trim.log \
  || tool_failed "gawk (UMI extraction)" $?
rm -f $UMI_DIR/umi_flank_trimmed.fq
READS_IN=$($GAWK '/^Total reads processed:/ { gsub(",", "", $4); print $4; exit }' $UMI_DIR/umi_trim.log)

# Check output
if [ ! -s "$UMI_DIR/umi_extracted.fq" ]; then
  echo "[umi_binning_single] ERROR: No UMIs extracted. Check flanking sequences." >&2
  exit 1
fi

# Convert extracted UMIs to FASTA (keep read names)
$GAWK '
  NR%4==1 {print ">" substr($1, 2)}
  NR%4==2 {print $0}
' $UMI_DIR/umi_extracted.fq > $UMI_DIR/umi.fa

UMI_COUNT=$(grep -c '^>' $UMI_DIR/umi.fa)
echo "[umi_binning_single] $UMI_COUNT UMIs extracted."

### Cluster UMIs ---------------------------------------------------------------
echo "[umi_binning_single] Clustering UMIs..."

# Deduplicate (without -relabel; we sort and relabel deterministically below)
$USEARCH -fastx_uniques $UMI_DIR/umi.fa \
  -fastaout $UMI_DIR/umi_u_unsorted.fa \
  -sizeout -minuniquesize 1 -strand both 2>"$_TOOL_STDERR" \
  || tool_failed "vsearch fastx_uniques" $?

# Sort deterministically: descending size (primary), lexicographic sequence
# (secondary). This ensures identical umi1, umi2, ... labels regardless of
# which engine is used (vsearch and usearch have different hash-table iteration
# order in fastx_uniques, causing non-deterministic output within same-size groups).
$GAWK '
  /^>/ { if (name) { seqs[name] = seq }; name = $0; seq = ""; next }
  { seq = seq $0 }
  END {
    if (name) seqs[name] = seq
    for (n in seqs) {
      match(n, /size=([0-9]+)/, a)
      print a[1]+0 "\t" seqs[n] "\t" n
    }
  }
' $UMI_DIR/umi_u_unsorted.fa | sort -k1,1nr -k2,2 | \
$GAWK -v pre="umi" '
  { printf ">%s%d;size=%d\n%s\n", pre, NR, $1, $2 }
' > $UMI_DIR/umi_u.fa

rm -f $UMI_DIR/umi_u_unsorted.fa

# Cluster at 90% identity (allows 1bp mismatch on 15bp UMIs).
# -qmask none: by default vsearch masks low-complexity sequence (a run of
# about eight T's is enough) and then joined UMIs that have nothing in common.
# Kept as a safety net: on some datasets this merges near-identical UMIs
# that deduplication missed. Consistent with the 1-mismatch tolerance
# used in the BWA bin assignment stage.
$USEARCH -cluster_fast $UMI_DIR/umi_u.fa \
  -id 0.90 -qmask none \
  -centroids $UMI_DIR/umi_c.fa \
  -uc $UMI_DIR/umi_c.txt \
  -sizein -sizeout -strand both $USEARCH_MINSIZE_FLAG $USEARCH_MINSEQLENGTH_FLAG 2>"$_TOOL_STDERR" \
  || tool_failed "vsearch cluster_fast" $?

CLUSTER_COUNT=$(grep -c '^>' $UMI_DIR/umi_c.fa)
echo "[umi_binning_single] $CLUSTER_COUNT UMI clusters after dedup + clustering."

### Write cluster size statistics ----------------------------------------------
echo "[umi_binning_single] Writing cluster statistics..."

$GAWK '
  /^>/ {
    match($0, /size=([0-9]+)/, a)
    size = a[1] + 0
    sizes[NR] = size
    count[size]++
    total++
    sum += size
    if (size == 1) s1++
  }
  END {
    # Summary stats file
    print "stage\tmetric\tvalue" > BD "/umi_cluster_stats.tsv"
    print "extract\ttotal_reads\t" TR > BD "/umi_cluster_stats.tsv"
    print "extract\tumis_extracted\t" UE > BD "/umi_cluster_stats.tsv"
    print "dedup\tunique_umis\t" total > BD "/umi_cluster_stats.tsv"
    print "dedup\tsingleton_umis\t" s1+0 > BD "/umi_cluster_stats.tsv"
    print "dedup\tnon_singleton_umis\t" total-(s1+0) > BD "/umi_cluster_stats.tsv"
    print "dedup\tmax_cluster_size\t" max_s > BD "/umi_cluster_stats.tsv"
    print "dedup\tmean_cluster_size\t" sprintf("%.1f", sum/total) > BD "/umi_cluster_stats.tsv"

    # Full size distribution
    print "cluster_size\tcount" > BD "/umi_cluster_size_dist.tsv"
    for (s = 1; s <= max_s; s++) {
      if (count[s] > 0) print s "\t" count[s] > BD "/umi_cluster_size_dist.tsv"
    }
  }
  BEGIN {max_s = 0}
  /^>/ {
    match($0, /size=([0-9]+)/, a)
    if (a[1]+0 > max_s) max_s = a[1]+0
  }
' TR="${READS_IN:-$UMI_COUNT}" UE="$UMI_COUNT" BD="$BINNING_DIR" $UMI_DIR/umi_c.fa

# Build UMI references: remove singletons (size=1).
# Singletons are UMIs seen in only 1 read — likely sequencing errors.
# Removing them from the reference prevents them from acting as false
# attractors during BWA mapping, allowing those reads to join real bins.
$GAWK '
  /^>/ {
    match($0, /size=([0-9]+)/, a)
    keep = (a[1] + 0 >= 2)
  }
  keep { print }
' $UMI_DIR/umi_c.fa > $UMI_DIR/umi_ref.fa

if [ ! -s "$UMI_DIR/umi_ref.fa" ]; then
  echo "[umi_binning_single] ERROR: No UMI clusters with size >= 2." >&2
  exit 1
fi

REF_COUNT=$(grep -c '^>' $UMI_DIR/umi_ref.fa)
echo "[umi_binning_single] $REF_COUNT UMI references after singleton removal."

### Bin reads by UMI mapping ---------------------------------------------------
echo "[umi_binning_single] Mapping UMI references to extracted UMIs..."

# Index per-read extracted UMIs (one UMI per read, named by read)
$BWA index $UMI_DIR/umi.fa 2>"$_TOOL_STDERR" || tool_failed "bwa index" $?

# Map UMI references against extracted UMIs
# -n 2: search radius of 2 mismatches (broad search, ensures reads whose
#        singleton reference was removed can find the nearest real reference)
# -N: report all hits (needed for best-match assignment in gawk)
$BWA aln $UMI_DIR/umi.fa $UMI_DIR/umi_ref.fa \
  -n 2 -t $THREADS -N 2>"$_TOOL_STDERR" > $BINNING_DIR/umi_map.sai \
  || tool_failed "bwa aln" $?
$BWA samse -n 10000000 $UMI_DIR/umi.fa \
  $BINNING_DIR/umi_map.sai $UMI_DIR/umi_ref.fa 2>"$_TOOL_STDERR" | \
  $SAMTOOLS view -F 4 - > $BINNING_DIR/umi_map.sam
PIPE_RC=("${PIPESTATUS[@]}")
[ "${PIPE_RC[0]}" -eq 0 ] || tool_failed "bwa samse" "${PIPE_RC[0]}"
[ "${PIPE_RC[1]}" -eq 0 ] || tool_failed "samtools view" "${PIPE_RC[1]}"

### Filter and assign reads to bins --------------------------------------------
# NM <= 1: strict assignment (max 1 mismatch accepted).
# BWA -n 2 casts a wide search net, but only high-quality matches are kept.
echo "[umi_binning_single] Filtering UMI matches (max 1 mismatch, best-match)..."

$GAWK \
  -v BD="$BINNING_DIR" \
  '
  {
    # Reset per-record
    perr = ""
    delete shits

    # Extract NM (edit distance) and XA (secondary hits) from SAM optional fields
    for (i = 12; i <= NF; i++) {
      if ($i ~ /^NM:i:/) { sub("NM:i:", "", $i); perr = $i }
      if ($i ~ /^XA:Z:/) { sub("XA:Z:", "", $i); split($i, shits, ";") }
    }

    # Primary hit: $1=UMI ref name (query), $3=read name (target)
    if (perr + 0 <= 1) {
      if (!($3 in match_err) || match_err[$3] > perr + 0) {
        match_umi[$3] = $1
        match_err[$3] = perr + 0
      }
    }

    # Secondary hits from XA tag (format: read_name,pos,CIGAR,NM;...)
    for (i in shits) {
      split(shits[i], tmp, ",")
      if (tmp[1] != "" && tmp[4] + 0 <= 1) {
        if (!(tmp[1] in match_err) || match_err[tmp[1]] > tmp[4] + 0) {
          match_umi[tmp[1]] = $1
          match_err[tmp[1]] = tmp[4] + 0
        }
      }
    }
  }
  END {
    # Count reads per bin
    for (read in match_umi) {
      umi_n[match_umi[read]]++
    }

    # Print per-bin read counts
    print "umi_name\tread_count" > BD "/umi_binning_stats.txt"
    for (u in umi_n) {
      print u "\t" umi_n[u] > BD "/umi_binning_stats.txt"
    }

    # Print read-to-bin assignments (3-column TSV)
    for (read in match_umi) {
      print match_umi[read], read, match_err[read]
    }
  }
' $BINNING_DIR/umi_map.sam > $BINNING_DIR/umi_bin_map.txt \
  || tool_failed "gawk (UMI match filter)" $?

ASSIGNED=$(wc -l < $BINNING_DIR/umi_bin_map.txt)
echo "[umi_binning_single] $ASSIGNED reads assigned to bins."

### Extract binned reads -------------------------------------------------------
echo "[umi_binning_single] Extracting binned reads..."

# Until v1.2.3 the three phases below started a few processes for every bin:
# one GNU parallel job (a shell and `cat`) to put a bin's reads together, then
# `wc` and `mv` to count and sort it. With thousands of bins per sample that
# was almost all of this script's run time, for work that is only file
# copying. The phases now run in one gawk process, one shell loop without
# external commands and one `mv` per folder. The files written are the same,
# byte for byte, in the same folders, and the size table has the same order.

# Leftovers of an interrupted run in this folder (phase A appends).
rm -rf $BINNING_DIR/bins/job*

# Phase A: split the reads into one file per bin, in one folder per block of
# input (job1, job2, ...; a new block every 300 MB).
umi_binning() {
  # Input
  local UMIMAP=$1
  local OUT=$2

  # Binning — adapted from umi_binning.sh (removed "./" prefix for absolute paths)
  $GAWK -v out="$OUT" '
    BEGIN {g=1; outsub=out"/"g; system("mkdir -p \047" outsub "\047");}
    NR==FNR {
      # Get read name (strip ;size=N suffix)
      sub(";.*", "", $1);
      # Associate read name and umi match
      bin[$2]=$1;
      # Assign umi to a folder group if it has none
      if (foldergrp[$1] == ""){
        j++;
        if (j <= 4000){
          foldergrp[$1]=g;
        } else {
          j = 0;
          g++;
          foldergrp[$1]=g;
          outsub=out"/"g;
          system("mkdir -p \047" outsub "\047");
        }
      }
      next;
    }
    FNR%4==1 {
      read=substr($1,2);
      bin_tmp=bin[read]
      if ( bin_tmp != "" ){
        binfile=out"/"foldergrp[bin_tmp]"/"bin_tmp"bins.fastq";
        # The four lines of the read are written at once and the file is
        # closed again. Keeping every bin file open (as `print > binfile`
        # per line did) made gawk search its list of open files, thousands
        # long, for every read.
        rec = $0;
        getline; rec = rec "\n" $0;
        getline; rec = rec "\n" $0;
        getline; rec = rec "\n" $0;
        print rec >> binfile;
        close(binfile);
      }
    }
  ' $UMIMAP -
}

export -f umi_binning

cat $TRIM_DIR/reads_tf.fq | \
  $GNUPARALLEL \
    --env umi_binning \
    -L4 \
    -j $THREADS \
    --block 300M \
    --pipe \
  "mkdir -p $BINNING_DIR/bins/job{#}; \
  cat | umi_binning $BINNING_DIR/umi_bin_map.txt \
  $BINNING_DIR/bins/job{#}" \
  || tool_failed "read binning (GNU parallel)" $?

### Aggregate bins -------------------------------------------------------------

# Phase B: put the parts of each bin together (a bin has one part per input
# block that held a read of it) in bins/<N>/, 4000 bins per folder. As
# before, the bins are numbered in the order of `sort`, and the parts of a
# bin are joined in the order in which the shell lists bins/job*/*/. The
# number of lines of each bin is noted for phase C.
#
# The shell writes the list of parts itself (`printf` is part of the shell),
# so no command line can become too long.
BIN_PARTS=$BINNING_DIR/.bin_parts.txt
BIN_LINES=$BINNING_DIR/.bin_lines.tsv
: > $BIN_LINES
printf '%s\n' $BINNING_DIR/bins/job*/*/*bins.fastq > $BIN_PARTS

if [ -e "$(head -n 1 $BIN_PARTS)" ]; then
  sed 's|.*/||' $BIN_PARTS | sort | uniq | \
    LC_ALL=C $GAWK -v out="$BINNING_DIR/bins" -v cnt="$BIN_LINES" '
      # First file: the parts, in shell order
      NR == FNR {
        name = $0; sub(/.*\//, "", name)
        part[name, ++nparts[name]] = $0
        next
      }
      # Then the bin names, sorted
      {
        name = $0
        dir = out "/" int((FNR - 1) / 4000)
        if (!(dir in made)) {
          if (system("mkdir -p \047" dir "\047") != 0) exit 1
          made[dir] = 1
        }
        target = dir "/" name
        lines = 0
        for (i = 1; i <= nparts[name]; i++) {
          src = part[name, i]
          while ((rc = (getline line < src)) > 0) { print line > target; lines++ }
          if (rc < 0) { print "cannot read " src > "/dev/stderr"; exit 1 }
          close(src)
        }
        if (close(target) != 0) { print "cannot write " target > "/dev/stderr"; exit 1 }
        print name "\t" lines > cnt
      }
    ' $BIN_PARTS - \
    || tool_failed "bin aggregation (gawk)" $?
fi
rm -f $BIN_PARTS

# Clean up job directories
rm -rf $BINNING_DIR/bins/job*

### Bin size filtering ---------------------------------------------------------
echo "[umi_binning_single] Filtering bins by minimum size ($MIN_BIN_SIZE reads)..."

mkdir -p $BINNING_DIR/bins_small

# Phase C: record every bin and its number of reads, and move the bins under
# the minimum size to bins_small/. The line counts come from phase B; the
# loop uses no external command, and the small bins of a folder are moved
# with one `mv`.
declare -A BIN_NLINES
while IFS=$'\t' read -r _bin_file _bin_lines; do
  BIN_NLINES[$_bin_file]=$_bin_lines
done < $BIN_LINES
rm -f $BIN_LINES

{
  echo "bin_name	reads	status"

  for bin_dir in $BINNING_DIR/bins/*/; do
    [ -d "$bin_dir" ] || continue
    subdir=${bin_dir%/}
    subdir=${subdir##*/}
    small_bins=()

    for fq in "$bin_dir"/*bins.fastq; do
      [ -f "$fq" ] || continue
      fq_name=${fq##*/}
      bname=${fq_name%.fastq}
      if [ -z "${BIN_NLINES[$fq_name]+x}" ]; then
        echo "[umi_binning_single] ERROR: no line count for $fq" >&2
        exit 2
      fi
      nreads=$(( BIN_NLINES[$fq_name] / 4 ))
      if [ "$nreads" -lt "$MIN_BIN_SIZE" ]; then
        echo "${bname}	${nreads}	small"
        small_bins+=("$fq")
      else
        echo "${bname}	${nreads}	kept"
      fi
    done

    if [ ${#small_bins[@]} -gt 0 ]; then
      mkdir -p "$BINNING_DIR/bins_small/$subdir"
      printf '%s\0' "${small_bins[@]}" \
        | xargs -0 mv -t "$BINNING_DIR/bins_small/$subdir/" \
        || tool_failed "moving small bins (mv)" $?
    fi
  done
} > $BINNING_DIR/umi_bin_size_dist.tsv

# Final summary stats
KEPT_BINS=$(grep -c 'kept$' $BINNING_DIR/umi_bin_size_dist.tsv)
SMALL_BINS=$(grep -c 'small$' $BINNING_DIR/umi_bin_size_dist.tsv)
TOTAL_KEPT_READS=$(awk -F'\t' '$3=="kept"{s+=$2} END{print s+0}' $BINNING_DIR/umi_bin_size_dist.tsv)

# Append bin-level stats to the cluster stats file
printf "bins\ttotal_bins\t%d\n" "$((KEPT_BINS + SMALL_BINS))" >> $BINNING_DIR/umi_cluster_stats.tsv
printf "bins\tkept_bins\t%d\n" "$KEPT_BINS" >> $BINNING_DIR/umi_cluster_stats.tsv
printf "bins\tsmall_bins\t%d\n" "$SMALL_BINS" >> $BINNING_DIR/umi_cluster_stats.tsv
printf "bins\treads_in_kept_bins\t%d\n" "$TOTAL_KEPT_READS" >> $BINNING_DIR/umi_cluster_stats.tsv
printf "bins\treads_assigned\t%d\n" "$ASSIGNED" >> $BINNING_DIR/umi_cluster_stats.tsv
printf "bins\tmin_bin_size\t%d\n" "$MIN_BIN_SIZE" >> $BINNING_DIR/umi_cluster_stats.tsv

echo "[umi_binning_single] $KEPT_BINS bins kept (>= $MIN_BIN_SIZE reads), $SMALL_BINS bins moved to bins_small/."
echo "[umi_binning_single] $TOTAL_KEPT_READS reads in kept bins."
echo "[umi_binning_single] Stats: $BINNING_DIR/umi_cluster_stats.tsv"
echo "[umi_binning_single] Cluster size distribution: $BINNING_DIR/umi_cluster_size_dist.tsv"
echo "[umi_binning_single] Bin size distribution: $BINNING_DIR/umi_bin_size_dist.tsv"
echo "[umi_binning_single] Done. Output in $OUT_DIR/"

exit 0
