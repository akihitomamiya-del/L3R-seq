#!/bin/bash
# DESCRIPTION
#    Script for finding consensus from UMI read bins.
#    Raw read centroid found with usearch/vsearch and used as seed for
#    <ROUNDS> x times racon polishing.
#
#    This script is a part of the longread-UMI-pipeline.
#
# IMPLEMENTATION
#    author   Søren Karst (sorenkarst@gmail.com)
#             Ryan Ziels (ziels@mail.ubc.ca)
#    license  GNU General Public License
#
# MODIFICATIONS FOR L3Rseq (2026)
#    - Replaced hardcoded '-fastaout' in sortbysize with $USEARCH_SORTOUT_FLAG
#      for vsearch compatibility (vsearch uses --output instead)
#    - Seed read: the read of median length (was the usearch centroid)
#    - The bins are worked through by shells started with xargs, several
#      bins per shell (was one GNU parallel job per bin), with fewer helper
#      processes per bin. Same consensus sequences.
#    - Polishing stops when a round returns the sequence it was given; the
#      remaining rounds would return it again. Same consensus sequences.
#      L3RSEQ_RACON_ALL_ROUNDS=1 runs all rounds.
#    - The consensus file lists the sequences in the order of the bin numbers
#      (was the order of the directory listing, which is not the same in
#      every run when a sample has more than 10,000 bins).
#    - The preset string may hold further minimap2 options ('lr:hq -f 50'
#      is the L3Rseq default, 'lr:hq' until v1.2.9; see the polishing loop).
#      A bin that gives no consensus with them is polished again with the
#      preset alone, so the options cannot cost a molecule.
#    Original: https://github.com/SorenKarst/longread_umi

### Description ----------------------------------------------------------------

USAGE="
-- longread_umi consensus_racon: Generate UMI consensus sequence with racon
   Raw read centroid found with usearch and used as seed for
   (r) x times racon polishing.

usage: $(basename "$0" .sh) [-h] (-d dir -o dir -p string -r value -t value -n file -a string) 

where:
    -h  Show this help text.
    -d  Directory containing UMI read bins in the format
        'umi*bins.fastq'. Recursive search.
    -o  Output directory.
    -p  Minimap2 preset. 'map-ont' for Nanopore and 'asm20' for PacBio CCS.
        Further minimap2 options may follow the preset in the same string
        (L3Rseq passes 'lr:hq -f 50').
    -a  Additional arguments for racon.
    -r  Number of racon polishing rounds.
    -t  Number of threads to use.
    -n  Process n number of bins. If not defined all bins
        are processed.
"

### Terminal Arguments ---------------------------------------------------------

# Import user arguments
while getopts ':hzd:o:p:a:r:t:n:' OPTION; do
  case $OPTION in
    h) echo "$USAGE"; exit 1;;
    d) IN=$OPTARG;;
    o) OUT=$OPTARG;;
    p) PRESET=$OPTARG;;
    a) RACON_ARG=$OPTARG;;
    r) ROUNDS=$OPTARG;;
    t) THREADS=$OPTARG;;
    n) SAMPLE=$OPTARG;;
    :) printf "missing argument for -$OPTARG\n" >&2; exit 1;;
    \?) printf "invalid option for -$OPTARG\n" >&2; exit 1;;
  esac
done

# Check missing arguments
MISSING="is missing but required. Exiting."
if [ -z ${IN+x} ]; then echo "-d $MISSING"; echo "$USAGE"; exit 1; fi; 
if [ -z ${OUT+x} ]; then echo "-o $MISSING"; echo "$USAGE"; exit 1; fi; 
if [ -z ${PRESET+x} ]; then echo "-p $MISSING"; echo "$USAGE"; exit 1; fi;
if [ -z ${RACON_ARG+x} ]; then RACON_ARG=""; fi; 
if [ -z ${ROUNDS+x} ]; then echo "-r $MISSING"; echo "$USAGE"; exit 1; fi; 
if [ -z ${THREADS+x} ]; then echo "-t is missing. Defaulting to 1 thread."; THREADS=1; fi;

### Source commands and subscripts -------------------------------------
. $LONGREAD_UMI_PATH/scripts/dependencies.sh # Path to dependencies script

### Usearch centroid and racon polishing --------------------------------------

# Suppress tool diagnostic output unless --verbose
export _TOOL_STDERR=/dev/null
[ "${L3RSEQ_VERBOSE:-0}" = "1" ] && export _TOOL_STDERR=/dev/stderr

# Prepare output folders
if [ -d "$OUT" ]; then
  echo "Output folder exists. Exiting..."
  exit 0
fi
mkdir $OUT

# Bases of a FASTA file (every line that is not a header), into REPLY.
# Shell built-ins only: this runs once or twice per polishing round.
_fasta_bases () {
  local line
  REPLY=
  [ -f "$1" ] || return 0
  while IFS= read -r line || [ -n "$line" ]; do
    [[ $line == '>'* ]] || REPLY+=$line$'\n'
  done < "$1"
}

# Wrapper
seed_racon () {
  # Input
  local RB=$1
  local OUT=$2
  local ROUNDS=$3
  local PRESET=$4
  local RACON_ARG="${*:5}"  # all remaining words: multi-word racon args survive the shell

  # Name format
  local UMINO=${RB##*/}
  local UMINO=${UMINO%.*}
  local OUT=$OUT/$UMINO

  # Create dirs (seed_racon_batch has made it; this is for a direct call)
  [ -d "$OUT" ] || mkdir $OUT

  # Count binsize, and find seed read: pick median-length read (deterministic,
  # engine-independent). Median is preferred over longest because the longest
  # read is more likely to contain insertions from sequencing errors. Ties
  # broken by lexicographic sequence content for full reproducibility across
  # runs. One gawk call does both (two until v1.2.3): the seed goes to the
  # file named in SEED_FA, the number of reads to standard output.
  local BINSIZE=$(SEED_FA=$OUT/${UMINO}_sr.fa $GAWK '
    NR%4==1 { N++; name = $0; next }
    NR%4==2 { len[name] = length($0); seq[name] = $0; names[++n] = name; next }
    NR%4==3 { next }
    NR%4==0 { next }
    END {
      # Sort by length descending, then sequence lexicographic
      for (i = 1; i <= n; i++)
        for (j = i+1; j <= n; j++)
          if (len[names[i]] < len[names[j]] ||
              (len[names[i]] == len[names[j]] && seq[names[i]] > seq[names[j]])) {
            tmp = names[i]; names[i] = names[j]; names[j] = tmp
          }
      # Pick median
      mid = int((n + 1) / 2)
      seed = ENVIRON["SEED_FA"]
      print ">seed" > seed
      print seq[names[mid]] > seed
      print N
    }
  ' $RB)

  # Racon polishing: up to $ROUNDS rounds.
  #
  # A round maps the reads of the bin to the current sequence (minimap2) and
  # corrects the sequence with them (racon). Its result depends only on the
  # reads and on the sequence going in: neither tool uses random numbers, and
  # both run on one thread. So when a round returns the sequence it was
  # given, every later round would return it again, and they are left out.
  # The consensus is the same as with all rounds; a bin whose sequence keeps
  # changing still gets all of them. L3RSEQ_RACON_ALL_ROUNDS=1 runs all rounds
  # regardless (to check this on your own data).
  #
  # $PRESET is not quoted on purpose: it is the preset and any further
  # minimap2 options, e.g. "lr:hq -f 50". The index here is the one seed
  # sequence. With a preset alone minimap2 uses every seed that occurs up to
  # 500 times in it (lr:hq: -U50,500), so in a seed with a poly(A) tail of
  # 300-450 bases every position of the tail is paired with every other, for
  # every read: a bin of hundreds of reads then takes minutes to hours per
  # round. "-f 50" leaves out seeds that occur more than 50 times (a
  # single-base run of about 69 bases or more); the reads are still placed by
  # the seeds outside the run. Where no seed occurs that often, minimap2
  # works exactly as without the option (50 is the preset's lower limit).
  #
  # Placing the reads by the seeds outside the run needs such seeds. Reads
  # with many errors and little sequence outside the run can have too few of
  # them: in made-up bins of 4 reads with 6% errors and a tail of 150 A's,
  # 1 to 6 of 60 bins gave no consensus with "-f 50" and one with the preset
  # alone (never the other way round; not seen in 66 real Nanopore bins with
  # such a run, nor with HiFi reads). So when the setting holds options after
  # the preset and a bin gives no consensus with it, the bin is polished
  # again from its seed read with the preset alone, as it was until v1.2.9.
  # A marker file in the bin's folder notes it for the count below.
  local i ROUNDS_RUN=0 BASES_IN BASES_OUT
  local -a SETTINGS=("$PRESET")
  local FIRST_WORD=${PRESET%% *}
  [ -n "$FIRST_WORD" ] && [ "$FIRST_WORD" != "$PRESET" ] && SETTINGS+=("$FIRST_WORD")
  local SETTING ATTEMPT=0 SEED_BASES
  _fasta_bases $OUT/${UMINO}_sr.fa; SEED_BASES=$REPLY
  for SETTING in "${SETTINGS[@]}"; do
    ATTEMPT=$((ATTEMPT + 1))
    # second attempt: start from the seed read again
    [ "$ATTEMPT" -gt 1 ] && printf '>seed\n%s' "$SEED_BASES" > $OUT/${UMINO}_sr.fa
    for ((i = 1; i <= ROUNDS; i++)); do
      $MINIMAP2 \
        -t 1 \
        -x $SETTING \
        $OUT/${UMINO}_sr.fa \
        $RB > $OUT/ovlp.paf 2>"$_TOOL_STDERR"

      $RACON \
        -t 1 \
        -m 8 \
        -x -6 \
        -g -8 \
        -w 500 \
        $RACON_ARG \
        $RB \
        $OUT/ovlp.paf \
        $OUT/${UMINO}_sr.fa > $OUT/${UMINO}_tmp.fa 2>"$_TOOL_STDERR"
      ROUNDS_RUN=$i
      if [ "${L3RSEQ_RACON_ALL_ROUNDS:-0}" != "1" ]; then
        _fasta_bases $OUT/${UMINO}_sr.fa;  BASES_IN=$REPLY
        _fasta_bases $OUT/${UMINO}_tmp.fa; BASES_OUT=$REPLY
      else
        BASES_IN=in; BASES_OUT=out
      fi
      mv $OUT/${UMINO}_tmp.fa $OUT/${UMINO}_sr.fa
      [ "$BASES_OUT" = "$BASES_IN" ] && break
    done
    # a consensus sequence came out: no further attempt
    _fasta_bases $OUT/${UMINO}_sr.fa
    [ -n "$REPLY" ] && break
  done
  [ "$ATTEMPT" -gt 1 ] && [ -n "$REPLY" ] && : > $OUT/.preset_alone
  # For measurements: one line "<bin> <rounds run>" per bin (the rounds of the
  # last attempt; a third word when the preset alone gave the consensus).
  if [ -n "${L3RSEQ_RACON_ROUNDS_LOG:-}" ]; then
    if [ -e $OUT/.preset_alone ]; then echo "$UMINO $ROUNDS_RUN preset_alone" >> "$L3RSEQ_RACON_ROUNDS_LOG"
    else echo "$UMINO $ROUNDS_RUN" >> "$L3RSEQ_RACON_ROUNDS_LOG"; fi
  fi

  # Rename and add binsize. A header line and one sequence line (what racon
  # and the seed step write) are rewritten by the shell itself; anything else
  # goes through sed as before.
  local -a FA=()
  mapfile -t FA < $OUT/${UMINO}_sr.fa
  if [ ${#FA[@]} -eq 2 ] && [[ ${FA[0]} == '>'* && ${FA[1]} != '>'* ]]; then
    printf '>%s;ubs=%s\n%s\n' "$UMINO" "$BINSIZE" "${FA[1]}" > $OUT/${UMINO}_sr.fa
  else
    sed "s/^>.*/>$UMINO;ubs=$BINSIZE/" $OUT/${UMINO}_sr.fa > $OUT/${UMINO}_sr.fa.tmp && mv $OUT/${UMINO}_sr.fa.tmp $OUT/${UMINO}_sr.fa
  fi
}

# One shell works through several bins: seed_racon for each of "$@". The
# settings come from the CONS_* variables exported below.
seed_racon_batch () {
  local RB UMINO
  local -a DIRS=()
  for RB in "$@"; do
    UMINO=${RB##*/}
    DIRS+=("$CONS_OUT/${UMINO%.*}")
  done
  mkdir "${DIRS[@]}"
  for RB in "$@"; do
    seed_racon "$RB" "$CONS_OUT" "$CONS_ROUNDS" "$CONS_PRESET" $CONS_RACON_ARG
  done
  return 0
}

export -f _fasta_bases seed_racon seed_racon_batch
export CONS_OUT=$OUT CONS_ROUNDS=$ROUNDS CONS_PRESET=$PRESET CONS_RACON_ARG=$RACON_ARG

# Perform assembly in parallel.
#
# Until v1.2.3 every bin was a GNU parallel job. Starting a job took about as
# long as one polishing round of a small bin, and one process handed out all
# jobs. Now xargs starts $THREADS shells at a time and each takes several
# bins (at most 16; fewer when the sample has few bins, so that all threads
# have work).
BIN_LIST=$OUT/.bins.txt
find $IN -name 'umi*bins.fastq'  |\
  ( [[ -f "${SAMPLE}" ]] && grep -Ff $SAMPLE || cat ) > $BIN_LIST
N_BINS=$(wc -l < $BIN_LIST)
BATCH=$(( (N_BINS + THREADS * 4 - 1) / (THREADS * 4) ))
[ "$BATCH" -lt 1 ] && BATCH=1
[ "$BATCH" -gt 16 ] && BATCH=16
xargs -r -a $BIN_LIST -d '\n' -n $BATCH -P $THREADS bash -c 'seed_racon_batch "$@"' _
XARGS_RC=$?
if [ "$XARGS_RC" -ne 0 ]; then
  echo "[consensus_racon] ERROR: the consensus jobs did not all run (xargs exit status $XARGS_RC); bins may be missing from the result." >&2
fi
rm -f $BIN_LIST

# Bins that got their consensus with the preset alone (see seed_racon).
N_PRESET_ALONE=$(find $OUT/ -mindepth 2 -maxdepth 2 -name .preset_alone | wc -l)
if [ "$N_PRESET_ALONE" -gt 0 ]; then
  echo "[consensus_racon] $N_PRESET_ALONE of $N_BINS UMI bin(s) gave no consensus with minimap2 -x $PRESET and got theirs with -x ${PRESET%% *} alone."
fi

#Collect seed-racon consensus sequences, in the order of the bin numbers
# (umi1bins, umi2bins, ..., umi10bins, ...).
#
# Until v1.2.3 the order was that of the directory listing (find -exec cat).
# GNU find lists a folder of more than 10,000 entries by inode number, which
# follows the order in which the bin folders were made, so for a sample of
# more than 10,000 bins the order of the sequences (and with it the order of
# the rows in the later BAM and CSV files) differed from one run to the next.
OUT_NAME=${OUT##*/}
OUT_NAME=${OUT_NAME%.*}

find $OUT/ \
  -mindepth 2 \
  -maxdepth 2 \
  -name "*_sr*.fa" \
  -print0 |\
  LC_ALL=C sort -z -V |\
  xargs -0 -r cat \
  > $OUT/consensus_${OUT_NAME}.fa
