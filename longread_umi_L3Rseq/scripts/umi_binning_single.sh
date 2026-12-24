#!/bin/bash

# DESCRIPTION
#    Script for binning long reads based on a single UMI. Part of
#    longread_umi. Designed for 3' RNA-seq libraries with one UMI
#    within the adapter structure.
#
#    Uses cutadapt --revcomp for orientation-independent UMI extraction,
#    vsearch for clustering, and a whole-UMI comparison (identical or one
#    substitution) for read-to-bin assignment. A UMI one substitution from a
#    UMI with many more reads is joined to it (-j).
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
(-l value -n value -t value -j value)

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
    -j  Join ratio [Default: 5]. A UMI that differs by one substitution
        from a UMI with at least this many times its reads gets no bin of
        its own: its reads go to the bin of that UMI. The joined UMIs are
        listed in read_binning/umi_joined.tsv. 0 = no join (as until
        v1.2.9); otherwise a number above 1.
"

### Terminal Arguments ---------------------------------------------------------

# Import user arguments
while getopts ':hd:o:f:r:l:n:t:j:' OPTION; do
  case $OPTION in
    h) echo "$USAGE"; exit 1;;
    d) READ_IN=$OPTARG;;
    o) OUT_DIR=$OPTARG;;
    f) FLANK5=$OPTARG;;
    r) FLANK3=$OPTARG;;
    l) UMI_LENGTH=$OPTARG;;
    n) MIN_BIN_SIZE=$OPTARG;;
    t) THREADS=$OPTARG;;
    j) JOIN_RATIO=$OPTARG;;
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
if [ -z ${JOIN_RATIO+x} ]; then JOIN_RATIO=5; fi

### Source dependencies --------------------------------------------------------
. $LONGREAD_UMI_PATH/scripts/dependencies.sh

# The join ratio is 0 (no join) or a number above 1. At 1 or below two UMIs
# with the same number of reads would each be joined to the other. Exit
# status 2, not 1: status 1 means "no UMI in these reads" to the caller, and
# the sample would be skipped with a warning.
if ! [[ "$JOIN_RATIO" =~ ^[0-9]+([.][0-9]+)?$ ]] \
   || ! $GAWK -v r="$JOIN_RATIO" 'BEGIN { exit !(r == 0 || r > 1) }'; then
  echo "[umi_binning_single] ERROR: -j (join ratio) must be 0 (no join) or a number above 1, got '$JOIN_RATIO'." >&2
  exit 2
fi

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
  -sizeout -minuniquesize 1 -strand plus 2>"$_TOOL_STDERR" \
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

# Cluster at 90% identity. This call names the references (centroids) and
# their read numbers; it joins almost no UMIs. One difference in 15 bases is
# above 90%, but vsearch looks for a centroid by the 8-base words of the UMI
# and wants every one of them in the centroid (it asks for 12 shared words,
# or for all words when a sequence has fewer; a 15-base UMI has 8), and a
# substitution changes at least one word. So two UMIs one substitution apart
# stay two clusters, unless the UMI repeats its words (runs of one base): 0
# of 3,000 made-up pairs were joined, and 10 to 40 of 160,000 to 990,000 UMIs
# per gene in a PacBio run, some of them UMIs shifted by one base. (Until
# v1.2.9 this comment said that the call "allows 1bp mismatch on 15bp UMIs"
# and called it a safety net; the options are unchanged.) UMIs one
# substitution apart are handled further down: a UMI read once by the
# assignment of the reads, a UMI read twice or more by the join.
# Do not make this call tolerant instead (shorter words): it has no condition
# on the read numbers, and two UMIs one substitution apart with similar read
# numbers are mostly two molecules (docs/troubleshooting.md).
# -qmask none: by default vsearch masks low-complexity sequence (a run of
# about eight T's is enough) and then joined UMIs that have nothing in common.
# -strand plus (here and in fastx_uniques; "both" until v1.2.8): cutadapt
# --revcomp has turned every read the same way, so a UMI that is the reverse
# complement of another belongs to another molecule.
$USEARCH -cluster_fast $UMI_DIR/umi_u.fa \
  -id 0.90 -qmask none \
  -centroids $UMI_DIR/umi_c.fa \
  -uc $UMI_DIR/umi_c.txt \
  -sizein -sizeout -strand plus $USEARCH_MINSIZE_FLAG $USEARCH_MINSEQLENGTH_FLAG 2>"$_TOOL_STDERR" \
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
# attractors during the assignment, allowing those reads to join real bins.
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

### Join UMIs and assign reads to UMI references ------------------------------
# A read joins a UMI reference when its whole UMI (the 15 bases as extracted,
# same strand) is that reference, or differs from it by one substitution.
#   1. an identical reference wins;
#   2. otherwise the read goes to the only reference one substitution away;
#   3. with two or more such references the read is left out and listed in
#      umi_ties.txt (read, UMI, number of references).
# A read whose UMI was a singleton cluster can so still join a real bin.
#
# Until v1.2.8 the references were mapped with BWA onto all extracted UMIs
# written one after the other. BWA reported hits that began in one read's UMI
# and ended in the next read's, and the loop that read them did not check
# that a hit lay inside one UMI: such reads were given to a molecule whose
# UMI they do not carry. A reference whose best hit crossed such a border was
# flagged unmapped and lost all its hits, so reads with exactly its UMI
# stayed unassigned. Hits with a gap or on the other strand were accepted as
# well; cutadapt --revcomp has already turned every read the same way, so a
# UMI read on the other strand is another UMI. See docs/troubleshooting.md.
#
# The join (-j, JOIN_RATIO; not done when it is 0). The rules above give a
# UMI that was read once to the molecule it came from. A UMI variant that was
# read twice or more is a reference of its own, so until v1.2.9 it became a
# bin of its own: the molecule was counted twice (1,200 to 15,300 such UMIs
# per gene in a PacBio run, 0.2% to 5.6% of the UMIs read twice or more; most
# in the library that was read deepest).
# Now a reference that is one substitution from a reference with at least
# JOIN_RATIO times its reads gets no bin; its UMI stands for the bin of the
# larger one, for its own reads and for reads one substitution from it.
#   - "Reads" of a reference: the number in its name (size=), the reads that
#     carry exactly this UMI (and, for the few UMIs that vsearch clustered,
#     those of the UMIs clustered with it).
#   - The larger reference may itself be joined to a still larger one; the
#     reads then go to the bin at the end of the chain.
#   - If the larger neighbours lead to two or more bins, the UMI gets no bin
#     and its reads are left out and listed in umi_ties.txt, as for a read.
#     The same holds for a read one substitution from such a UMI: the bins
#     the UMI could belong to count as bins the read could belong to.
#   - So a bin that is neither joined nor the target of a join keeps exactly
#     the reads it had without the join: reads only move into targets or
#     into umi_ties.txt.
#   - umi_joined.tsv lists every joined or left-out UMI.
# The condition on the read numbers is what makes this safe. Two UMIs one
# substitution apart also arise from two molecules (about ten times as often
# as an even base mix would give, because the UMIs are A-rich), and such
# pairs have similar read numbers; a copy made by an error has far fewer
# reads than its original. With a ratio below 5 real molecules are merged in
# libraries with many molecules and few reads each.
if [ "$JOIN_RATIO" != "0" ] && $GAWK -v r="$JOIN_RATIO" 'BEGIN { exit !(r > 0) }'; then
  echo "[umi_binning_single] Joining UMIs one substitution from a UMI with >= $JOIN_RATIO times their reads, then assigning reads (whole UMI, max 1 substitution)..."
else
  JOIN_RATIO=0
  echo "[umi_binning_single] Assigning reads to UMI references (whole UMI, max 1 substitution)..."
fi
rm -f $BINNING_DIR/umi_joined.tsv

: > $BINNING_DIR/umi_ties.txt
LC_ALL=C $GAWK -v BD="$BINNING_DIR" -v ratio="$JOIN_RATIO" '
  BEGIN { split("A C G T", base, " ") }
  # Number of positions at which two UMIs of the same length differ
  function differ(x, y,    k, d) {
    d = 0
    for (k = 1; k <= length(x); k++) if (substr(x, k, 1) != substr(y, k, 1)) d++
    return d
  }
  # The bins at the end of the chains of larger neighbours of reference i:
  # i itself when it has no larger neighbour. Larger neighbours have more
  # reads (ratio > 1), so this ends.
  function chain_ends(i,    c, j, e, x) {
    if (i in n_end) return
    if (n_larger[i] == 0) { n_end[i] = 1; end[i, 1] = i; return }
    n_end[i] = 0
    for (c = 1; c <= n_larger[i]; c++) {
      j = larger[i, c]
      chain_ends(j)
      for (e = 1; e <= n_end[j]; e++) {
        x = end[j, e]
        if (!((i, x) in has_end)) { has_end[i, x] = 1; end[i, ++n_end[i]] = x }
      }
    }
  }
  # Join the references (see the comment above). Afterwards ref[] maps the
  # UMI of a joined reference to the name of the bin that takes its reads.
  function join_umis(    i, k, b, cur, u, t, x, out) {
    out = BD "/umi_joined.tsv"
    print "umi\tsequence\treads\tstatus\tjoined_to\tjoined_to_sequence\tjoined_to_reads\tsubstitutions\tlarger_neighbours\tcandidate_bins" > out
    for (i = 1; i <= nref; i++) {
      u = ref_seq[i]; n_larger[i] = 0
      for (k = 1; k <= length(u); k++) {
        cur = substr(u, k, 1)
        for (b = 1; b <= 4; b++) {
          if (base[b] == cur) continue
          t = substr(u, 1, k - 1) base[b] substr(u, k + 1)
          if (!(t in ref_index)) continue
          x = ref_index[t]
          # ">" as well, so that the chains always end (a name without size=)
          if (ref_size[x] >= ratio * ref_size[i] && ref_size[x] > ref_size[i]) larger[i, ++n_larger[i]] = x
        }
      }
    }
    for (i = 1; i <= nref; i++) chain_ends(i)
    for (i = 1; i <= nref; i++) {
      if (n_larger[i] == 0) continue
      u = ref_seq[i]
      if (n_end[i] == 1) {
        x = end[i, 1]
        ref[u] = ref_order[x]; alias_err[u] = differ(u, ref_seq[x]); n_joined++
        print ref_short[i], u, ref_size[i], "joined", ref_short[x], ref_seq[x], ref_size[x], alias_err[u], n_larger[i], 1 > out
      } else {
        # No bin of its own and no single bin to go to. The UMI stays known
        # with its candidate bins: a read one substitution from it is as
        # undecided as the UMI itself (see the reads below).
        delete ref[u]; left_out[u] = n_end[i]; n_left_out++
        for (k = 1; k <= n_end[i]; k++) left_bin[u, k] = ref_order[end[i, k]]
        print ref_short[i], u, ref_size[i], "left_out", "", "", "", "", n_larger[i], n_end[i] > out
      }
    }
    close(out)
  }
  # First file: the references (name line, then the UMI)
  NR == FNR {
    if ($0 ~ /^>/) { name = substr($1, 2); next }
    s = toupper($0)
    if (!(s in ref)) {
      ref[s] = name; ref_order[++nref] = name
      ref_seq[nref] = s; ref_index[s] = nref; bin_seq[name] = s
      ref_short[nref] = name; sub(/;.*/, "", ref_short[nref])
      ref_size[nref] = (match(name, /size=([0-9]+)/, m) ? m[1] + 0 : 0)
    }
    next
  }
  # Second file: the UMI of every read, in the order of the reads
  FNR == 1 && ratio > 0 { OFS = "\t"; join_umis(); OFS = " " }
  /^>/ { read = substr($1, 2); next }
  {
    t = toupper($0)
    if (t in ref) { assign(read, ref[t], (t in alias_err) ? alias_err[t] : 0); next }
    if (t in left_out) { print read "\t" t "\t" left_out[t] > (BD "/umi_ties.txt"); next }
    n = 0; delete hit
    for (i = 1; i <= length(t); i++) {
      cur = substr(t, i, 1)
      for (b = 1; b <= 4; b++) {
        if (base[b] == cur) continue
        s = substr(t, 1, i - 1) base[b] substr(t, i + 1)
        if (s in ref) {
          if (!(ref[s] in hit)) { hit[ref[s]] = 1; n++; last = ref[s] }
        } else if (s in left_out) {
          # A left-out UMI one substitution away: its candidate bins (two or
          # more) are candidates of this read too, so the read is left out
          # and listed. (Without this a read next to such a UMI only would
          # vanish without a record, and a read next to it and to one bin
          # would be given to that bin although it was a tie before.)
          for (k = 1; k <= left_out[s]; k++)
            if (!(left_bin[s, k] in hit)) { hit[left_bin[s, k]] = 1; n++ }
        }
      }
    }
    if (n == 1) assign(read, last, differ(t, bin_seq[last]))
    else if (n > 1) print read "\t" t "\t" n > (BD "/umi_ties.txt")
  }
  function assign(read, umi, err) {
    umi_n[umi]++
    # Read-to-bin assignments (3 columns: reference, read, substitutions)
    print umi, read, err
  }
  END {
    # Reads per bin, in the order of the references
    print "umi_name\tread_count" > (BD "/umi_binning_stats.txt")
    for (i = 1; i <= nref; i++)
      if (ref_order[i] in umi_n) print ref_order[i] "\t" umi_n[ref_order[i]] > (BD "/umi_binning_stats.txt")
    if (ratio > 0) printf "%d %d\n", n_joined, n_left_out > (BD "/.join_counts")
  }
' $UMI_DIR/umi_ref.fa $UMI_DIR/umi.fa > $BINNING_DIR/umi_bin_map.txt \
  || tool_failed "gawk (UMI assignment)" $?

TIES=$(wc -l < $BINNING_DIR/umi_ties.txt)
ASSIGNED=$(wc -l < $BINNING_DIR/umi_bin_map.txt)
UMIS_JOINED=0; UMIS_LEFT_OUT=0
if [ "$JOIN_RATIO" != "0" ]; then
  read -r UMIS_JOINED UMIS_LEFT_OUT < $BINNING_DIR/.join_counts
  rm -f $BINNING_DIR/.join_counts
  echo "[umi_binning_single] UMIs joined to the bin of a UMI with >= $JOIN_RATIO times their reads: $UMIS_JOINED (left out, because their larger neighbours lead to two or more bins: $UMIS_LEFT_OUT). List: $BINNING_DIR/umi_joined.tsv"
fi
echo "[umi_binning_single] $ASSIGNED reads assigned to bins ($TIES left out: two or more references one substitution away)."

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
# Only with the join, so that a run without it writes the table of v1.2.9.
if [ "$JOIN_RATIO" != "0" ]; then
  printf "join\tjoin_ratio\t%s\n" "$JOIN_RATIO" >> $BINNING_DIR/umi_cluster_stats.tsv
  printf "join\tumis_joined\t%d\n" "$UMIS_JOINED" >> $BINNING_DIR/umi_cluster_stats.tsv
  printf "join\tumis_left_out\t%d\n" "$UMIS_LEFT_OUT" >> $BINNING_DIR/umi_cluster_stats.tsv
fi

echo "[umi_binning_single] $KEPT_BINS bins kept (>= $MIN_BIN_SIZE reads), $SMALL_BINS bins moved to bins_small/."
echo "[umi_binning_single] $TOTAL_KEPT_READS reads in kept bins."
echo "[umi_binning_single] Stats: $BINNING_DIR/umi_cluster_stats.tsv"
echo "[umi_binning_single] Cluster size distribution: $BINNING_DIR/umi_cluster_size_dist.tsv"
echo "[umi_binning_single] Bin size distribution: $BINNING_DIR/umi_bin_size_dist.tsv"
echo "[umi_binning_single] Done. Output in $OUT_DIR/"

exit 0
