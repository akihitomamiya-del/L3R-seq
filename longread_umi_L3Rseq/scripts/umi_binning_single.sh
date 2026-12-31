#!/bin/bash

# DESCRIPTION
#    Script for binning long reads based on a single UMI. Part of
#    longread_umi. Designed for 3' RNA-seq libraries with one UMI
#    within the adapter structure.
#
#    Uses cutadapt --revcomp for orientation-independent UMI extraction,
#    vsearch to count the different UMIs (no clustering), and a whole-UMI
#    comparison (identical or one substitution) for read-to-bin assignment.
#    A UMI one substitution or one inserted base from a UMI with many more
#    reads is joined to it (-j), unless their reads differ in length (-L).
#    The bins are written by umi_write_bins.py (beside this script).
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
(-l value -n value -t value -j value -L value -e value)

where:
    -h  Show this help text.
    -d  Reads in fastq format (pre-trimmed/filtered).
    -o  Output directory.
    -f  5' UMI flanking sequence (e.g., CTGAC).
    -r  3' UMI flanking sequence as it stands in the reads (e.g.,
        TGGAATTCTCGGGTGCCAAGGA; the L3R-seq adapter oligo ends in C, but the
        PCR primer writes A there).
    -l  UMI length [Default: 15].
    -n  Minimum bin size [Default: 4]. Bins below this are moved
        to bins_small/ for inspection.
    -t  Number of threads [Default: all available].
    -j  Join ratio [Default: 5]. A UMI that differs by one substitution
        from a UMI with at least this many times its reads, or is such a UMI
        with one inserted base (shown by its reads), gets no bin of its own:
        its reads go to the bin of that UMI. The joined UMIs are listed in
        read_binning/umi_joined.tsv. 0 = no join (as until v1.2.9);
        otherwise a number above 1.
    -L  Length tolerance of the join, in bases [Default: 20]. A UMI is not
        joined to a larger UMI when its reads have a clearly different insert
        length: most of its reads agree on a length (within this many bases),
        and that length lies more than this many bases outside the range that
        holds the middle 80% of the larger UMI's reads. Such a UMI keeps its
        bin (status kept_apart in umi_joined.tsv). 0 = join whatever the
        lengths (as in v1.2.10).
    -e  Errors allowed in the 3' flank [Default: 3]; given to cutadapt -e
        (a whole number = errors in the full flank, below 1 = a rate).
"

### Terminal Arguments ---------------------------------------------------------

# Import user arguments
while getopts ':hd:o:f:r:l:n:t:j:L:e:' OPTION; do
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
    L) JOIN_LENGTH_TOL=$OPTARG;;
    e) FLANK_ERRORS=$OPTARG;;
    # exit status 2, not 1: status 1 means "no UMI in these reads" to the caller
    :) printf "missing argument for -%s\n" "$OPTARG" >&2; exit 2;;
    \?) printf "invalid option for -%s\n" "$OPTARG" >&2; exit 2;;
  esac
done

# Check missing arguments
MISSING="is missing but required. Exiting."
if [ -z ${READ_IN+x} ]; then echo "-d $MISSING"; echo ""; echo "$USAGE"; exit 2; fi
if [ -z ${OUT_DIR+x} ]; then echo "-o $MISSING"; echo ""; echo "$USAGE"; exit 2; fi
if [ -z ${FLANK5+x} ]; then echo "-f $MISSING"; echo ""; echo "$USAGE"; exit 2; fi
if [ -z ${FLANK3+x} ]; then echo "-r $MISSING"; echo ""; echo "$USAGE"; exit 2; fi

# Defaults
if [ -z ${UMI_LENGTH+x} ]; then UMI_LENGTH=15; fi
if [ -z ${MIN_BIN_SIZE+x} ]; then MIN_BIN_SIZE=4; fi
if [ -z ${THREADS+x} ]; then THREADS=$(nproc 2>/dev/null || echo 1); fi
if [ -z ${JOIN_RATIO+x} ]; then JOIN_RATIO=5; fi
if [ -z ${JOIN_LENGTH_TOL+x} ]; then JOIN_LENGTH_TOL=20; fi
if [ -z ${FLANK_ERRORS+x} ]; then FLANK_ERRORS=3; fi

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

if ! [[ "$JOIN_LENGTH_TOL" =~ ^[0-9]+$ ]]; then
  echo "[umi_binning_single] ERROR: -L (length tolerance of the join) must be a whole number of bases (0 = off), got '$JOIN_LENGTH_TOL'." >&2
  exit 2
fi
if ! [[ "$FLANK_ERRORS" =~ ^([0-9]+|0?[.][0-9]+)$ ]]; then
  echo "[umi_binning_single] ERROR: -e (errors in the 3' flank) must be a whole number or a rate below 1, got '$FLANK_ERRORS'." >&2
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
mkdir -p "$OUT_DIR" || tool_failed "creating output directory" $?
TRIM_DIR=$OUT_DIR/trim
UMI_DIR=$OUT_DIR/umi_ref
BINNING_DIR=$OUT_DIR/read_binning
mkdir -p "$TRIM_DIR" "$UMI_DIR" "$BINNING_DIR" "$BINNING_DIR/bins" || tool_failed "creating directories" $?
printf '%s\n' "$FLANK3" > "$UMI_DIR/effective_flank3.txt" || tool_failed "writing effective flank" $?

# Link to the input reads, for whoever looks at this folder later. The link
# names the real file: Snakemake hands the reads over as a link in a temporary
# folder that is removed when the step ends, and until v1.2.10 that temporary
# path was stored here, so every reads_tf.fq of a Snakemake run was a dead link.
READ_REAL=$(readlink -f -- "$READ_IN" 2>/dev/null || true)
if [ -z "$READ_REAL" ] || [ ! -f "$READ_REAL" ]; then
  echo "[umi_binning_single] ERROR: cannot read -d $READ_IN" >&2
  exit 2
fi
ln -sf "$READ_REAL" "$TRIM_DIR/reads_tf.fq" || tool_failed "linking input reads" $?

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
#
# Errors in the long flank: -e $FLANK_ERRORS (3: three errors in the full
# flank). Until v1.2.10 this was a rate of 0.2, four errors in the 22 bases
# of the L3R-seq flank, of which the default flank used up one: it ended in
# the base of the adapter oligo, where the reads carry the base of the PCR
# primer. With the flank as it stands in the reads and three errors the same
# reads are found. Four real errors would mostly add products primed inside
# the transcript, whose "UMI" is gene sequence.
for CUTADAPT_EXTRA in "" "--buffer-size=64000000" "--cores=1"; do
  CUTADAPT_RC=0
  $CUTADAPT -j $THREADS -e "$FLANK_ERRORS" -O 11 \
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
#
# The same pass writes umi_reads.tsv, one line per kept read: read name, UMI,
# insert length (the bases behind UMI and short flank) and where the short
# flank stands: "n" exactly in its place, "s" exactly one base late (the UMI
# has one base too many, or the flank a base added in front), "o" otherwise.
# The join, the assignment of the reads and the table of the bins' read
# lengths further down read this table.
$GAWK -v n="$UMI_LENGTH" -v f="$FLANK5_RC" -v tsv="$UMI_DIR/umi_reads.tsv" '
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
  BEGIN { printf "" > tsv; late = substr(f, 1, 1) f }
  NR%4==1 { h = $0; h1 = $1 }
  NR%4==2 { s = $0 }
  NR%4==0 {
    total++
    if (flank_follows(s)) {
      if (h1 in seen) {
        print "[umi_binning_single] ERROR: duplicate FASTQ identifier " h1 > "/dev/stderr"
        exit 2
      }
      seen[h1] = 1
      print h "\n" substr(s, 1, n) "\n+\n" substr($0, 1, n); kept++
      ilen = length(s) - n - length(f); if (ilen < 0) ilen = 0
      where = "o"
      if (substr(s, n + 1, length(f)) == f) where = "n"
      else if (substr(s, n + 1, length(f) + 1) == late) {
        where = "s"
        ilen--   # the extra base precedes the short flank, outside the insert
      }
      print substr(h1, 2) "\t" substr(s, 1, n) "\t" ilen "\t" where > tsv
    }
  }
  END { printf "reads with the long flank: %d; UMI followed by the short flank: %d\n", total, kept > "/dev/stderr" }
' $UMI_DIR/umi_flank_trimmed.fq > $UMI_DIR/umi_extracted.fq 2>> $UMI_DIR/umi_trim.log \
  || { rc=$?; tail -n 3 "$UMI_DIR/umi_trim.log" >&2; tool_failed "gawk (UMI extraction)" "$rc"; }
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
' $UMI_DIR/umi_extracted.fq > $UMI_DIR/umi.fa \
  || tool_failed "gawk (UMIs to FASTA)" $?

UMI_COUNT=$(grep -c '^>' $UMI_DIR/umi.fa)
echo "[umi_binning_single] $UMI_COUNT UMIs extracted."

### Cluster UMIs ---------------------------------------------------------------
echo "[umi_binning_single] Counting the different UMIs..."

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
# gawk | sort | gawk: the status of each part (a `sort` that runs out of
# temporary space would leave a list cut short, and fewer bins, without a word)
_PIPE_RC=("${PIPESTATUS[@]}")
for _rc in "${_PIPE_RC[@]}"; do
  [ "$_rc" -eq 0 ] || tool_failed "sorting the unique UMIs (gawk | sort | gawk)" "$_rc"
done

rm -f $UMI_DIR/umi_u_unsorted.fa

# The UMI references are the exact UMIs: no clustering call. Until v1.2.10
# vsearch cluster_fast -id 0.90 ran here. It joined almost no UMIs (a
# substitution changes at least one of the 8-base words it looks for), but
# where a UMI repeats its words (a run of one base, a short repeat) it joined
# UMIs that differ by a shift of one base or by up to 13 substitutions, added
# their reads to the size= of the centroid (which decides the join below) and
# removed the UMI from the references: its reads were then in no bin, also
# when it was a molecule of its own with hundreds of reads (115 UMIs and 479
# reads of a PacBio run of six genes). UMIs one substitution or one inserted
# base apart are handled further down (a UMI read once by the assignment of
# the reads, a UMI read twice or more by the join), with a condition on the
# read numbers.
CLUSTER_COUNT=$(grep -c '^>' $UMI_DIR/umi_u.fa)
echo "[umi_binning_single] $CLUSTER_COUNT different UMIs."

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
' TR="${READS_IN:-$UMI_COUNT}" UE="$UMI_COUNT" BD="$BINNING_DIR" $UMI_DIR/umi_u.fa \
  || tool_failed "gawk (UMI statistics)" $?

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
' $UMI_DIR/umi_u.fa > $UMI_DIR/umi_ref.fa \
  || tool_failed "gawk (UMI references)" $?

if [ ! -s "$UMI_DIR/umi_ref.fa" ]; then
  echo "[umi_binning_single] ERROR: No UMI was read twice or more." >&2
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
#     carry exactly this UMI.
#   - The larger reference may itself be joined to a still larger one; the
#     reads then go to the bin at the end of the chain, subject to the
#     same length check against that final destination.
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
#
# One inserted base (not in v1.2.10 and earlier; part of the join, so not done when
# JOIN_RATIO is 0). The UMI is read as the UMI_LENGTH bases behind the long
# flank. A read with one base too many in the UMI has UMI_LENGTH + 1 bases
# between the flanks; its window ends one base early, and the read passes the
# short-flank check only when the base cut off equals the first base of the
# short flank (the check reads it as a flank with one base added). Such
# reads, when two or more of a molecule carry the same extra base, were a
# reference of their own and so a second bin of that molecule (5,468 of 1.41
# million bins of a PacBio run, 1.5% in the library read deepest).
# A reference U joins a reference T with at least JOIN_RATIO times its reads
# when
#   - T is U with one base taken out and the first base of the short flank
#     added at the end (U is T with one base inserted, cut to UMI_LENGTH), and
#   - the reads show it: in more than half of the reads of U the short flank
#     stands one base late (UMI_LENGTH + 1 bases between the flanks), and in
#     more than half of the reads of T it stands in its place.
# The second condition is what the reads of a molecule with an inserted base
# look like, and what two unrelated UMIs do not look like: by the sequences
# alone about 80 of 5,466 such pairs of that run are expected to be two
# molecules (UMIs are A-rich), with the condition on the reads about one.
# A UMI that is seen only with UMI_LENGTH + 1 bases between the flanks and
# has no such partner keeps its bin: it is a molecule whose adapter has one
# base more (1,834 bins of that run, with the read numbers of other
# molecules).
#
# Read lengths and the join (-L, JOIN_LENGTH_TOL; not used when it is 0).
# Two UMIs that the rules above would join are not always one molecule: two
# unrelated UMIs are neighbours by chance, and a molecule with few reads (a
# short one, in libraries that favour long products) then lies next to one
# with many. In a PacBio run about 2 in 100 UMIs joined by one substitution
# were such pairs (233 of 20,563 are kept apart by the rule below; the other
# chance pairs have inserts of the same length and cannot be seen in the
# reads). So before a UMI is joined to a larger neighbour, the insert lengths
# of the reads that carry exactly the two UMIs are compared (the lengths
# stand in umi_reads.tsv):
#   - the length of the UMI: the median of its reads' lengths (the lower of
#     the two middle ones); it counts only if at least two reads and more
#     than half of the reads lie within TOL bases of it;
#   - the range of the neighbour: from the 10th to the 90th percentile of its
#     reads' lengths, widened by TOL bases on both sides;
#   - the neighbour is refused when the UMI has a length that counts and it
#     lies outside that range. A UMI whose reads do not agree on a length is
#     joined as before.
# A UMI all of whose larger neighbours were refused keeps its bin (status
# kept_apart). The reads of a molecule vary in length too (runs of one base,
# cut-off reads), mostly by a few bases; that is what the percentiles and
# TOL are for. With noisier reads the neighbour's range is wider by itself.
# The rule looks at the length of the reads only, never at their content: a
# rule on content (editing sites, conversions) would treat labelled and
# unlabelled molecules differently.
#
# The same program notes the insert length of every assigned read, and its
# END block writes umi_bin_lengths.tsv: for every bin the number of reads,
# the median length, and the two largest groups of reads of similar length
# (a gap of more than 20 bases between two lengths starts a new group). A
# bin whose second group is not small holds two different inserts under one
# UMI.
# The ratio has already been validated. Normalize all spellings of zero
# without a second tool call whose failure might disable the join.
if ! [[ "$JOIN_RATIO" =~ ^0+([.]0+)?$ ]]; then
  echo "[umi_binning_single] Joining UMIs one substitution or one inserted base from a UMI with >= $JOIN_RATIO times their reads, then assigning reads (whole UMI, max 1 substitution)..."
else
  JOIN_RATIO=0
  echo "[umi_binning_single] Assigning reads to UMI references (whole UMI, max 1 substitution)..."
fi
rm -f "${BINNING_DIR:?}"/umi_joined.tsv "${BINNING_DIR:?}"/umi_bin_lengths.tsv

# With the join the table of the reads is read twice: first for the flank
# positions and insert lengths of the reads of the references, then for the
# assignment.
NPASS=1
[ "$JOIN_RATIO" != "0" ] && NPASS=2
READS_FILES="$UMI_DIR/umi_reads.tsv"
[ "$NPASS" = 2 ] && READS_FILES="$UMI_DIR/umi_reads.tsv $UMI_DIR/umi_reads.tsv"

: > $BINNING_DIR/umi_ties.txt
LC_ALL=C $GAWK -v BD="$BINNING_DIR" -v ratio="$JOIN_RATIO" -v tol="$JOIN_LENGTH_TOL" -v npass="$NPASS" -v lgap=20 -v f1="${FLANK5_RC:0:1}" '
  BEGIN { split("A C G T", base, " "); f1 = toupper(f1) }
  # Number of positions at which two UMIs of the same length differ
  function differ(x, y,    k, d) {
    d = 0
    for (k = 1; k <= length(x); k++) if (substr(x, k, 1) != substr(y, k, 1)) d++
    return d
  }
  # The bins at the end of the chains of larger neighbours of reference i:
  # i itself when it has no larger neighbour. Larger neighbours have more
  # reads (ratio > 1), so this ends.
  function chain_ends(i,    c, j, e, x, accepted) {
    if (i in n_end) return
    if (n_larger[i] == 0) { n_end[i] = 1; end[i, 1] = i; return }
    n_end[i] = 0
    for (c = 1; c <= n_larger[i]; c++) {
      j = larger[i, c]
      chain_ends(j)
      accepted = 0
      for (e = 1; e <= n_end[j]; e++) {
        x = end[j, e]
        # A series of permissible short steps can reach an incompatible
        # final parent, even one we refused directly. Filter before dedup.
        if (tol > 0 && x != j && other_length(i, x)) continue
        accepted = 1
        if (!((i, x) in has_end)) { has_end[i, x] = 1; end[i, ++n_end[i]] = x }
      }
      if (!accepted) n_refused[i]++
      else if (via_insert[i, c]) accepted_ins[i] = 1
    }
    # Every path was vetoed. This reference is now its own terminal bin.
    if (!n_end[i]) { n_end[i] = 1; end[i, 1] = i }
  }
  # The larger neighbours of every reference by sequence and read number
  # alone: cand[], with cand_kind[] "s" (one substitution) or "i" (one
  # inserted base). What the reads say is looked at in join_umis().
  function find_candidates(    i, k, b, cur, u, t, x, w) {
    for (i = 1; i <= nref; i++) {
      u = ref_seq[i]; n_cand[i] = 0
      for (k = 1; k <= length(u); k++) {
        cur = substr(u, k, 1)
        for (b = 1; b <= 4; b++) {
          if (base[b] == cur) continue
          t = substr(u, 1, k - 1) base[b] substr(u, k + 1)
          if (!(t in ref_index)) continue
          x = ref_index[t]
          # ">" as well, so that the chains always end (a name without size=)
          if (ref_size[x] >= ratio * ref_size[i] && ref_size[x] > ref_size[i]) {
            cand[i, ++n_cand[i]] = x; cand_kind[i, n_cand[i]] = "s"
            is_cand[i, x] = 1; want[i] = 1; want[x] = 1
          }
        }
      }
      # One base inserted: u is a larger UMI t read with one base too many,
      # so that the window ends one base early. The base cut off is the first
      # base of the short flank (f1), or the read would not have passed the
      # flank check: t is u f1 with one base taken out. (Taking out either
      # base of a run gives the same t, and a t one substitution from u is a
      # candidate already.)
      if (f1 == "") continue
      w = u f1
      for (k = 1; k <= length(u); k++) {
        t = substr(w, 1, k - 1) substr(w, k + 1)
        if (t == u || !(t in ref_index)) continue
        x = ref_index[t]
        if ((i, x) in is_cand) continue
        if (ref_size[x] >= ratio * ref_size[i] && ref_size[x] > ref_size[i]) {
          cand[i, ++n_cand[i]] = x; cand_kind[i, n_cand[i]] = "i"
          is_cand[i, x] = 1; want[i] = 1; want[x] = 1
        }
      }
    }
  }
  # 1 when the reads show that i is x with one inserted base: most reads of
  # i have the short flank one base late, most reads of x have it in place.
  function flank_support(i, x) {
    return (2 * n_shift[i] > ref_size[i] && 2 * n_norm[x] > ref_size[x])
  }
  # The read lengths of reference i, sorted, into SL[1..n]; returns n.
  function sorted_lengths(i,    k, n, m, c, tmp) {
    delete SL; n = 0
    if (n_len[i] + 0 == 0) return 0
    for (k = 1; k <= n_len[i]; k++) tmp[k] = len_list[i, k] + 0
    m = asort(tmp)
    for (k = 1; k <= m; k++) for (c = 1; c <= len_cnt[i, tmp[k]]; c++) SL[++n] = tmp[k]
    return n
  }
  # The length of reference i (see the comment above the program): sets
  # own_len[i], own_agree[i] (reads within tol of it) and own_n[i].
  function own_length(i,    n, k, a) {
    n = sorted_lengths(i); own_n[i] = n; own_len[i] = ""; own_agree[i] = 0
    if (n == 0) return
    own_len[i] = SL[int((n + 1) / 2)]
    a = 0
    for (k = 1; k <= n; k++) if (SL[k] - own_len[i] <= tol && own_len[i] - SL[k] <= tol) a++
    own_agree[i] = a
  }
  # 10th and 90th percentile of the read lengths of reference x: q_lo[x], q_hi[x]
  function length_range(x,    n, k) {
    if (x in q_lo) return
    n = sorted_lengths(x)
    if (n == 0) { q_lo[x] = ""; q_hi[x] = ""; return }
    k = int(0.1 * n); if (k < 0.1 * n) k++; if (k < 1) k = 1
    q_lo[x] = SL[k]
    k = int(0.9 * n); if (k < 0.9 * n) k++; if (k < 1) k = 1
    q_hi[x] = SL[k]
  }
  # 1 when the reads of i show another insert length than the reads of x
  function other_length(i, x) {
    if (own_len[i] == "" || own_agree[i] < 2 || 2 * own_agree[i] <= own_n[i]) return 0
    length_range(x)
    if (q_lo[x] == "") return 0
    return (own_len[i] < q_lo[x] - tol || own_len[i] > q_hi[x] + tol)
  }
  # Join the references (see the comments above). Afterwards ref[] maps the
  # UMI of a joined reference to the name of the bin that takes its reads.
  function join_umis(    i, k, c, x, u, out, first, extra) {
    out = BD "/umi_joined.tsv"
    print "umi\tsequence\treads\tstatus\tjoined_to\tjoined_to_sequence\tjoined_to_reads\tsubstitutions\tlarger_neighbours\tcandidate_bins\tinserted_base_neighbours\tneighbours_refused\tlength\treads_at_length\treads_with_length\tcompared_with\tcompared_reads\tcompared_length_from\tcompared_length_to" > out
    for (i = 1; i <= nref; i++) {
      n_larger[i] = 0; n_refused[i] = 0; n_nb[i] = 0; n_ins[i] = 0
      if (n_cand[i] == 0) continue
      if (tol > 0) own_length(i)
      for (c = 1; c <= n_cand[i]; c++) {
        x = cand[i, c]
        if (cand_kind[i, c] == "i") {
          # an inserted base only when the reads show it
          if (!flank_support(i, x)) continue
          n_ins[i]++
        }
        nb[i, ++n_nb[i]] = x
        if (tol > 0 && other_length(i, x)) { n_refused[i]++; continue }
        larger[i, ++n_larger[i]] = x
        via_insert[i, n_larger[i]] = (cand_kind[i, c] == "i")
      }
    }
    for (i = 1; i <= nref; i++) chain_ends(i)
    for (i = 1; i <= nref; i++) {
      if (n_nb[i] == 0) continue
      u = ref_seq[i]
      extra = "\t\t\t\t\t\t\t"
      if (tol > 0) {
        # the numbers of the comparison with the larger neighbour that has most reads
        first = nb[i, 1]
        for (c = 2; c <= n_nb[i]; c++) if (ref_size[nb[i, c]] > ref_size[first]) first = nb[i, c]
        length_range(first)
        extra = own_len[i] "\t" own_agree[i] "\t" own_n[i] "\t" ref_short[first] "\t" ref_size[first] "\t" q_lo[first] "\t" q_hi[first]
        extra = "\t" extra
      }
      extra = n_ins[i] "\t" n_refused[i] extra
      if (end[i, 1] == i) {
        # every larger neighbour was refused: the UMI keeps its bin
        n_apart++
        print ref_short[i], u, ref_size[i], "kept_apart", "", "", "", "", n_nb[i], 0, extra > out
      } else if (n_end[i] == 1) {
        x = end[i, 1]
        ref[u] = ref_order[x]; alias_err[u] = differ(u, ref_seq[x]); n_joined++
        if (accepted_ins[i]) n_joined_ins++
        print ref_short[i], u, ref_size[i], "joined", ref_short[x], ref_seq[x], ref_size[x], alias_err[u], n_nb[i], 1, extra > out
      } else {
        # No bin of its own and no single bin to go to. The UMI stays known
        # with its candidate bins: a read one substitution from it is as
        # undecided as the UMI itself (see the reads below).
        delete ref[u]; left_out[u] = n_end[i]; n_left_out++
        for (k = 1; k <= n_end[i]; k++) left_bin[u, k] = ref_order[end[i, k]]
        print ref_short[i], u, ref_size[i], "left_out", "", "", "", "", n_nb[i], n_end[i], extra > out
      }
    }
    close(out)
  }
  # First file: the references (name line, then the UMI)
  ARGIND == 1 {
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
  # The reads (umi_reads.tsv: read name, UMI, insert length, place of the
  # short flank; one line per read, in the order of the reads). With the join
  # the file is given twice. First time: for the reads that carry exactly the
  # UMI of a reference, where the short flank stands ("n" in its place, "s"
  # one base late), and the insert lengths of the references that could be
  # joined or joined to.
  npass == 2 && ARGIND == 2 {
    if (FNR == 1) find_candidates()
    t = toupper($2)
    if (t in ref_index) {
      i = ref_index[t]
      if ($4 == "s") n_shift[i]++
      else if ($4 == "n") n_norm[i]++
      if (tol > 0 && (i in want)) {
        rlen = $3 + 0
        if (!((i, rlen) in len_cnt)) len_list[i, ++n_len[i]] = rlen
        len_cnt[i, rlen]++
      }
    }
    next
  }
  # Last file: the UMI of every read
  FNR == 1 && npass == 2 { OFS = "\t"; join_umis(); OFS = " " }
  {
    read = $1; rlen = $3 + 0
    t = toupper($2)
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
    # insert lengths of the reads of the bin, for umi_bin_lengths.tsv
    if (!((umi, rlen) in bl_cnt)) bl_list[umi, ++bl_n[umi]] = rlen
    bl_cnt[umi, rlen]++
    # Read-to-bin assignments (3 columns: reference, read, positions at which
    # the UMI of the read differs from that of the bin)
    print umi, read, err
  }
  # The read lengths of one bin: number of reads, median, the two largest
  # groups of reads of similar length. The median is the length of the read
  # that step 05 takes as seed (its seed is the read of median length; of an
  # even number of reads the longer of the two middle ones).
  function bin_lengths(umi, out,    k, m, n, tmp, c, g, ng, gn, glo, ghi, s, half, med, a, b2, gmed, x, seed_in, short) {
    m = 0; delete tmp
    for (k = 1; k <= bl_n[umi]; k++) tmp[++m] = bl_list[umi, k] + 0
    if (m == 0) return
    m = asort(tmp)
    n = 0; ng = 0
    for (k = 1; k <= m; k++) {
      c = bl_cnt[umi, tmp[k]]; n += c
      if (k == 1 || tmp[k] - tmp[k - 1] > lgap) { ng++; gn[ng] = 0; glo[ng] = k }
      gn[ng] += c; ghi[ng] = k
    }
    half = int(n / 2) + 1; s = 0
    for (k = 1; k <= m; k++) { s += bl_cnt[umi, tmp[k]]; if (s >= half) { med = tmp[k]; break } }
    # largest group a, second largest b2 (the shorter one of two equals first)
    a = 1; for (g = 2; g <= ng; g++) if (gn[g] > gn[a]) a = g
    b2 = 0; for (g = 1; g <= ng; g++) if (g != a && (b2 == 0 || gn[g] > gn[b2])) b2 = g
    for (x = 1; x <= 2; x++) {
      g = (x == 1 ? a : b2); gmed[x] = ""
      if (g == 0) continue
      half = int(gn[g] / 2) + 1; s = 0
      for (k = glo[g]; k <= ghi[g]; k++) { s += bl_cnt[umi, tmp[k]]; if (s >= half) { gmed[x] = tmp[k]; break } }
    }
    seed_in = "other"
    if (med >= tmp[glo[a]] && med <= tmp[ghi[a]]) seed_in = "main"
    else if (b2 && med >= tmp[glo[b2]] && med <= tmp[ghi[b2]]) seed_in = "second"
    short = umi; sub(/;.*/, "", short)
    print short "bins", n, med, gn[a], gmed[1], (b2 ? gn[b2] : 0), gmed[2], n - gn[a] - (b2 ? gn[b2] : 0), seed_in > out
  }
  END {
    # Reads per bin, in the order of the references
    print "umi_name\tread_count" > (BD "/umi_binning_stats.txt")
    for (i = 1; i <= nref; i++)
      if (ref_order[i] in umi_n) print ref_order[i] "\t" umi_n[ref_order[i]] > (BD "/umi_binning_stats.txt")
    if (ratio > 0) printf "%d %d %d %d\n", n_joined, n_left_out, n_apart, n_joined_ins > (BD "/.join_counts")
    out = BD "/umi_bin_lengths.tsv"; OFS = "\t"
    print "bin_name", "reads", "length_median", "main_reads", "main_length", "second_reads", "second_length", "other_reads", "seed_in" > out
    for (i = 1; i <= nref; i++) if (ref_order[i] in bl_n) bin_lengths(ref_order[i], out)
    close(out)
  }
' $UMI_DIR/umi_ref.fa $READS_FILES > $BINNING_DIR/umi_bin_map.txt \
  || tool_failed "gawk (UMI assignment)" $?

TIES=$(wc -l < $BINNING_DIR/umi_ties.txt)
ASSIGNED=$(wc -l < $BINNING_DIR/umi_bin_map.txt)
UMIS_JOINED=0; UMIS_LEFT_OUT=0; UMIS_KEPT_APART=0; UMIS_JOINED_INS=0
if [ "$JOIN_RATIO" != "0" ]; then
  read -r UMIS_JOINED UMIS_LEFT_OUT UMIS_KEPT_APART UMIS_JOINED_INS < "$BINNING_DIR/.join_counts" \
    || tool_failed "reading join counts" $?
  rm -f "${BINNING_DIR:?}"/.join_counts
  echo "[umi_binning_single] UMIs joined to the bin of a UMI with >= $JOIN_RATIO times their reads: $UMIS_JOINED, $UMIS_JOINED_INS of them by an inserted base (left out, because their larger neighbours lead to two or more bins: $UMIS_LEFT_OUT). List: $BINNING_DIR/umi_joined.tsv"
  [ "$JOIN_LENGTH_TOL" != "0" ] && echo "[umi_binning_single] UMIs kept apart from a larger neighbour because their reads have another insert length (tolerance $JOIN_LENGTH_TOL bases): $UMIS_KEPT_APART."
fi
echo "[umi_binning_single] $ASSIGNED reads assigned to bins ($TIES left out: two or more references one substitution away)."

### Extract binned reads -------------------------------------------------------
echo "[umi_binning_single] Extracting binned reads..."

# umi_write_bins.py (beside this script; Python standard library) reads the
# map of reads to bins and the reads once and writes: every bin to
# bins/<N>/<umi>bins.fastq (4000 bins per folder, the bins numbered in the
# order of their names), the bins under the minimum size to bins_small/<N>/,
# and the table of bin sizes.
#
# Until v1.2.10 this was done in three phases: GNU parallel cut the reads
# into blocks of 300 MB and started a gawk for each, which loaded the whole
# map and wrote its part of every bin; a second gawk joined the parts of
# each bin line by line; a shell loop counted and moved the small bins. All
# reads were written twice.
#
# Order of the reads in a bin: the order of the reads file. Until v1.2.10 it
# was that order only up to 2.8 GB of reads; above that the parts of a bin
# were joined in the order in which the shell listed them, which depends on
# the locale (block 10 before block 1 in the pipeline image).
# L3RSEQ_BIN_ORDER=v1.2.10 gives that order (to compare with an old run: the
# files are then the same, byte for byte, as the three phases wrote).

# Leftovers of an interrupted run of v1.2.10 or earlier in this folder.
rm -rf "${BINNING_DIR:?}"/bins/job*

echo "[umi_binning_single] Filtering bins by minimum size ($MIN_BIN_SIZE reads)..."
python3 "$(dirname "${BASH_SOURCE[0]}")/umi_write_bins.py" --order "${L3RSEQ_BIN_ORDER:-input}" \
  $TRIM_DIR/reads_tf.fq $BINNING_DIR/umi_bin_map.txt $BINNING_DIR $MIN_BIN_SIZE \
  || tool_failed "writing the bins (umi_write_bins.py)" $?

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
  printf "join\tumis_joined_inserted_base\t%d\n" "$UMIS_JOINED_INS" >> $BINNING_DIR/umi_cluster_stats.tsv
  printf "join\tjoin_length_tol\t%s\n" "$JOIN_LENGTH_TOL" >> $BINNING_DIR/umi_cluster_stats.tsv
  printf "join\tumis_kept_apart\t%d\n" "$UMIS_KEPT_APART" >> $BINNING_DIR/umi_cluster_stats.tsv
fi

echo "[umi_binning_single] $KEPT_BINS bins kept (>= $MIN_BIN_SIZE reads), $SMALL_BINS bins moved to bins_small/."
echo "[umi_binning_single] $TOTAL_KEPT_READS reads in kept bins."
echo "[umi_binning_single] Stats: $BINNING_DIR/umi_cluster_stats.tsv"
echo "[umi_binning_single] Cluster size distribution: $BINNING_DIR/umi_cluster_size_dist.tsv"
echo "[umi_binning_single] Bin size distribution: $BINNING_DIR/umi_bin_size_dist.tsv"
echo "[umi_binning_single] Done. Output in $OUT_DIR/"

exit 0
