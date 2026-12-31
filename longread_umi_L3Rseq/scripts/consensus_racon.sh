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
#    - Auto mode sorts overlaps by read ID and uses one untrimmed window
#      up to 8000 bases. Numeric -w 500 keeps the v1.2.10 driver settings.
#    - The exit status of gawk, minimap2 and racon is read for every bin. A
#      bin whose tools ran and returned no sequence gives no consensus, as
#      before (now listed in bins_no_consensus.tsv). A bin for which a tool
#      failed is listed in bins_failed.tsv; the script then writes no
#      consensus file and ends with exit status 2, after the other bins are
#      done. Until v1.2.10 a failed tool looked like a bin without consensus.
#    - The seed reads of all bins of a batch are found by one gawk process,
#      and the bins are dealt to the batches by size. Same consensus
#      sequences.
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
    -w  racon window: 'auto' (default) or a number of bases. 'auto': the
        overlaps are extended to both ends of the seed and a bin is polished in
        one window up to 8000 bases, without trimming. A number: racon
        -w <number> in original read order as until v1.2.10.
    -r  Number of racon polishing rounds.
    -t  Number of threads to use.
    -n  Process n number of bins. If not defined all bins
        are processed.
"

### Terminal Arguments ---------------------------------------------------------

# Import user arguments
while getopts ':hzd:o:p:a:r:t:n:w:' OPTION; do
  case $OPTION in
    h) echo "$USAGE"; exit 1;;
    d) IN=$OPTARG;;
    o) OUT=$OPTARG;;
    p) PRESET=$OPTARG;;
    a) RACON_ARG=$OPTARG;;
    r) ROUNDS=$OPTARG;;
    t) THREADS=$OPTARG;;
    n) SAMPLE=$OPTARG;;
    w) WINDOW=$OPTARG;;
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
if [ -z ${WINDOW+x} ]; then WINDOW=auto; fi
case $WINDOW in
  auto) ;;
  ''|*[!0-9]*|0) echo "-w must be 'auto' or a number of bases above 0. Exiting." >&2; exit 1;;
esac

### Source commands and subscripts -------------------------------------
set -o pipefail
. "$LONGREAD_UMI_PATH/scripts/dependencies.sh" || exit 2
[[ $THREADS =~ ^[1-9][0-9]*$ && $ROUNDS =~ ^[1-9][0-9]*$ ]] || {
  echo "[consensus_racon] ERROR: positive thread and round counts required." >&2
  exit 2
}

### Usearch centroid and racon polishing --------------------------------------

# Suppress tool diagnostic output unless --verbose
export _TOOL_STDERR=/dev/null
[ "${L3RSEQ_VERBOSE:-0}" = "1" ] && export _TOOL_STDERR=/dev/stderr

# Prepare output folders
mkdir -p -- "$OUT" || exit 1
if [ -n "$(ls -A -- "$OUT")" ]; then
  # (exit status 0 until v1.2.10: nothing was done and nothing was said)
  echo "[consensus_racon] ERROR: the output folder is not empty: $OUT" >&2
  exit 1
fi

# Bases of a FASTA file (every line that is not a header), into REPLY.
# Shell built-ins only: this runs once or twice per polishing round.
_fasta_bases () {
  local line
  REPLY=
  [ -f "$1" ] || return 1
  while IFS= read -r line || [ -n "$line" ]; do
    [[ $line == '>'* ]] || REPLY+=$line$'\n'
  done < "$1"
}

# One line per bin in a file of the shell that worked on it:
# <bin> <reads> ok | none <reason> <attempts> <rounds> |
# failed <tool> <exit status> <attempt> <round> <last message of the tool>
_bin_status () {
  [ -n "${CONS_STATUS:-}" ] || return 0
  local IFS=$'\t'
  printf '%s\n' "$*" >> "$CONS_STATUS.$$"
}

# Seed reads of several bins with one gawk process (one process per bin until
# v1.2.10): for each bin file the read of median length is written to
# <out>/<bin>/<bin>_sr.fa, and one line is printed per file, in the order
# given: the number of reads of the bin, printed after closing the seed.
# Median is preferred over longest because the longest read is more likely to
# contain insertions from sequencing errors. Ties broken by lexicographic
# sequence content for full reproducibility across runs.
_seed_reads () {
  local OUT=$1; shift
  LC_ALL=C SEED_OUT=$OUT $GAWK '
    BEGINFILE {
      n = 0; delete seen; delete seq; delete lens; delete same
      if (ERRNO != "") { print 0; nextfile }
    }
    function malformed(reason) {
      print FILENAME ":" FNR ": " reason > "/dev/stderr"
      exit 2
    }
    FNR%4==1 {
      if ($1 !~ /^@./ || seen[$1]++) malformed("invalid or duplicate read ID")
      next
    }
    FNR%4==2 {
      if (!length($0)) malformed("empty read")
      seq[++n] = $0; lens[n] = length($0)
      next
    }
    FNR%4==3 { if ($0 !~ /^\+/) malformed("missing + line"); next }
    FNR%4==0 { if (length($0) != lens[n]) malformed("invalid quality length") }
    ENDFILE {
      if (FNR % 4) malformed("incomplete FASTQ record")
      if (n == 0) print 0; else seed_of_file()
    }
    function seed_of_file(    mid, i, want, longer, t, u, seed) {
      # The seed is read number int((n+1)/2) of the reads in order of length
      # (longest first) and, within a length, of sequence (byte order). Until
      # v1.2.10 two nested loops put all reads in that order: n(n-1)/2
      # comparisons, a minute for a bin of 10,000 reads. Now only the lengths
      # are sorted, and then the sequences of the reads that have the length
      # of that read. Reject duplicate names: minimap2 and Racon use the
      # first word as the read identity.
      mid = int((n + 1) / 2)
      if (n > 1) asort(lens)
      want = lens[n - mid + 1]
      longer = 0; t = 0
      for (i = 1; i <= n; i++) {
        if (length(seq[i]) > want) longer++
        else if (length(seq[i]) == want) same[++t] = seq[i]
      }
      if (t > 1) asort(same)
      # <out>/<bin>/<bin>_sr.fa, <bin> = the file name without its extension
      u = FILENAME; sub(/.*\//, "", u); sub(/\.[^.]*$/, "", u)
      seed = ENVIRON["SEED_OUT"] "/" u "/" u "_sr.fa"
      # racon refuses a target with the name of a read. No read of the bin
      # may have this one: a read can be called "seed".
      name = "seed"; while (("@" name) in seen) name = name "_"
      print ">" name > seed
      print same[mid - longer] > seed
      if (close(seed) != 0) exit 2
      print n
    }
  ' "$@"
}

# Wrapper
seed_racon () {
  # Input
  local RB=$1
  local OUT=$2
  local ROUNDS=$3
  local PRESET=$4
  local BINSIZE=$5          # empty unless the batch already wrote a seed
  local RACON_ARG="${*:6}"  # all remaining words: multi-word racon args survive the shell

  # Name format
  local UMINO=${RB##*/}
  local UMINO=${UMINO%.*}
  local OUT=$OUT/$UMINO

  # Create dirs (seed_racon_batch has made it; this is for a direct call)
  [ -d "$OUT" ] || mkdir -- "$OUT" || return 1

  # Number of reads in the bin. The seed read is in
  # $OUT/${UMINO}_sr.fa (seed_racon_batch has written it for all bins of the
  # batch at once; a direct call without the fifth word does it here).
  local SEED_RC=${CONS_SEED_RC:-0} SEED_ERR=${CONS_SEED_ERR:-}
  if [ -z "$BINSIZE" ]; then
    SEED_ERR=$OUT/gawk.err
    BINSIZE=$(_seed_reads "${OUT%/*}" "$RB" 2> "$SEED_ERR")
    SEED_RC=$?
    [ "$_TOOL_STDERR" = /dev/stderr ] && cat "$SEED_ERR" >&2
  fi
  case $BINSIZE in ''|*[!0-9]*) BINSIZE=0;; esac

  # Window plan (-w auto).
  #
  # racon cuts the sequence into windows of -w bases, gives each window the
  # piece of every read that is aligned inside it and takes the heaviest path
  # through the window's graph, from a node nothing leads into to a node
  # nothing leads out of. Two things followed with -w 500 (PacBio run of
  # Dec 2026: 28,634 extra bases at 541,294 window borders of bins of 10
  # reads or more):
  #  - A base that ONE read has in front of the first base of a window (most
  #    often one more base in a run that starts at or spans base 500, 1000,
  #    ...) is a new start node, and the path always begins there: the
  #    consensus got an extra base at the window border although every other
  #    read was against it. The more reads, the more often. Which reads came
  #    first in the bin decided it too: the consensus changed with the order
  #    of the reads.
  #  - minimap2 without -c reports an overlap from its first to its last
  #    shared minimizer, so the first and last 1-37 bases of the molecule
  #    were in no read piece: they were copied from the seed read, and when
  #    the pieces ended within 1% of a window length before a window end,
  #    racon aligned them to the whole window and dropped bases in front of
  #    the last base (the primer end of the molecule, then lost in step 06).
  # racon's own remedy is to trim the ends of every window consensus to where
  # half the reads are (its default; --no-trimming switches it off). It does
  # so only when the reads are longer than 1000 on average, it cannot act
  # with 2 or 3 reads (with 4 or 5 a base of the seed read stays), and it cut
  # the uncovered molecule ends off as well. The threshold uses the surviving
  # layers, which can be fewer than the reads in the bin.
  #
  # In auto mode use one untrimmed window up to the 8000-base memory
  # limit. Raw bin size is no guarantee of depth in each Racon window:
  # quality filtering can leave only a few layers at an internal boundary.
  # Longer sequences still require multiple windows (quadratic memory).
  # Numeric mode keeps the original Racon settings and read order.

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
  # Exit status of the tools. FAILED_TOOL is set when gawk, minimap2 or racon
  # did not run to its end; NONE_WHY says why a bin whose tools did run has
  # no sequence. The messages of the tools go to small files in the folder of
  # the bin (shown with --verbose; the last line of a failed tool goes to
  # bins_failed.tsv).
  local TOOL_RC FAILED_TOOL="" FAILED_RC=0 NONE_WHY=""
  # A round reads the sequence in $CUR and writes the next one to $NXT; then
  # the two names change roles (until v1.2.10 the new file was renamed with
  # `mv`: one more process per round).
  local SR_FA=$OUT/${UMINO}_sr.fa TMP_FA=$OUT/${UMINO}_tmp.fa
  local CUR=$SR_FA NXT=$TMP_FA SWAP
  local WLEN ARGS SEQLEN NWIN K
  local -r MAXW=8000
  _fasta_bases "$CUR" || REPLY=
  SEED_BASES=$REPLY
  local SEED_HEADER='>seed'
  [ -s "$CUR" ] && IFS= read -r SEED_HEADER < "$CUR"
  if [ "$SEED_RC" -ne 0 ] || [ "$BINSIZE" -lt 1 ] || [ -z "${SEED_BASES//$'\n'/}" ]; then
    FAILED_TOOL=gawk; FAILED_RC=$SEED_RC; SETTINGS=()
  fi
  for SETTING in "${SETTINGS[@]}"; do
    ATTEMPT=$((ATTEMPT + 1))
    # second attempt: start from the seed read again
    if [ "$ATTEMPT" -gt 1 ]; then
      CUR=$SR_FA; NXT=$TMP_FA
      printf '%s\n%s' "$SEED_HEADER" "$SEED_BASES" > "$CUR" || return 1
    fi
    for ((i = 1; i <= ROUNDS; i++)); do
      ROUNDS_RUN=$i
      $MINIMAP2 \
        -t 1 \
        -x $SETTING \
        "$CUR" \
        "$RB" > "$OUT/ovlp.paf" 2> "$OUT/minimap2.err"
      TOOL_RC=$?
      [ "$_TOOL_STDERR" = /dev/stderr ] && cat "$OUT/minimap2.err" >&2
      if [ "$TOOL_RC" -ne 0 ]; then
        FAILED_TOOL=minimap2; FAILED_RC=$TOOL_RC
        break 2
      fi

      WLEN=$CONS_WINDOW; ARGS=$RACON_ARG; SEQLEN=0
      if [ "$CONS_WINDOW" = auto ]; then
        # Extend every overlap to both ends of the seed. minimap2 (without
        # -c) reports it from the first to the last shared minimizer, and an
        # error of the seed read near one of its ends moves that point inwards
        # for ALL reads: one error can leave 50-90 bases that no read covers,
        # and there the seed read was copied whatever the other reads say (a
        # false T>C behind the primer against 6 of 6 PacBio reads).
        # Until v1.2.10 no end was extended.
        #
        # Which rests are the same piece of the molecule: both at most X, or
        # both at most FAR and of about the same length (10%, at least 5).
        # Judged on simulated bins with known sequence (reads with 0.3, 3 and
        # 6% errors, 2-25 reads, both strands, one read with extra, missing
        # or unrelated ends): with 3% errors 7% of the bins had an error in
        # the first 100 bases, 34% without the extension. A FAR of 100 to 200
        # gives the same result; at 400 and more, ends that do not belong
        # together (a read with 300-800 unrelated bases) are pressed onto each
        # other and make errors. The 10% matter little.
        #
        # At the target start the overlap is moved back by the shorter of the
        # two rests, not to both starts: a lone longer read cannot put bases
        # in front of the sequence, in one round or in several. (See also
        # below: bases that racon itself puts there are cut off.)
        #
        # Feed Racon the same order for any permutation of a bin. Preserve
        # minimap2 order among hits for one read (the first can win a tie).
        LC_ALL=C $GAWK 'BEGIN { FS = OFS = "\t"; X = 50; FAR = 200 }
          function same_end(q, t,    d, m) {
            if (q <= X && t <= X) return 1
            d = (q > t ? q - t : t - q); m = (q > t ? q : t)
            return (m <= FAR && d <= (m > 50 ? m / 10 : 5))
          }
          {
            t_start = $8 + 0; t_rest = $7 - $9
            if ($5 == "+") {
              if (same_end($2 - $4, t_rest)) { $4 = $2; $9 = $7 }
              if (same_end($3 + 0, t_start)) {
                k = ($3 + 0 < t_start ? $3 + 0 : t_start); $3 -= k; $8 -= k
              }
            } else {
              if (same_end($3 + 0, t_rest)) { $3 = 0; $9 = $7 }
              if (same_end($2 - $4, t_start)) {
                k = ($2 - $4 < t_start ? $2 - $4 : t_start); $4 += k; $8 -= k
              }
            }
            key = "id:" $1
            paf[key] = paf[key] $0 ORS
          }
          END {
            n = asorti(paf, ids)
            for (j = 1; j <= n; j++) printf "%s", paf[ids[j]]
          }' "$OUT/ovlp.paf" > "$OUT/ovlp_ends.paf" 2> "$OUT/gawk.err"
        TOOL_RC=$?
        if [ "$TOOL_RC" -ne 0 ]; then
          [ "$_TOOL_STDERR" = /dev/stderr ] && cat "$OUT/gawk.err" >&2
          SEED_ERR=$OUT/gawk.err
          FAILED_TOOL=gawk; FAILED_RC=$TOOL_RC
          break 2
        fi
        mv "$OUT/ovlp_ends.paf" "$OUT/ovlp.paf" 2> "$OUT/mv.err"
        TOOL_RC=$?
        if [ "$TOOL_RC" -ne 0 ]; then
          FAILED_TOOL=mv; FAILED_RC=$TOOL_RC
          break 2
        fi
        # Windows of equal length for the sequence as it is now
        _fasta_bases "$CUR" || return 1
        SEQLEN=$(( ${#REPLY} > 0 ? ${#REPLY} - 1 : 0 ))
        NWIN=$(( (SEQLEN + MAXW - 1) / MAXW ))
        [ "$NWIN" -lt 1 ] && NWIN=1
        WLEN=$(( (SEQLEN + NWIN - 1) / NWIN ))
        # a sequence below 500 bases is one window either way; keep -w 500
        # for it (racon leaves out read pieces shorter than 2% of -w)
        [ "$WLEN" -lt 500 ] && [ "$NWIN" = 1 ] && WLEN=500
        case " $ARGS " in *" --no-trimming "*) ;; *) ARGS="$ARGS --no-trimming";; esac
      fi

      $RACON \
        -t 1 \
        -m 8 \
        -x -6 \
        -g -8 \
        -w $WLEN \
        $ARGS \
        "$RB" \
        "$OUT/ovlp.paf" \
        "$CUR" > "$NXT" 2> "$OUT/racon.err"
      TOOL_RC=$?
      [ "$_TOOL_STDERR" = /dev/stderr ] && cat "$OUT/racon.err" >&2
      NONE_WHY="racon returned no sequence"
      if [ "$TOOL_RC" -ne 0 ]; then
        # racon ends with status 1 and this message when no read overlaps the
        # sequence (an empty PAF, or every overlap filtered out). That is a
        # result, not a failure: no consensus from this attempt.
        if [ "$TOOL_RC" -eq 1 ] && grep -q 'empty overlap set' "$OUT/racon.err"; then
          : > "$NXT" || return 1
          NONE_WHY="no read overlaps the seed read"
        else
          FAILED_TOOL=racon; FAILED_RC=$TOOL_RC
          break 2
        fi
      fi
      _fasta_bases "$NXT" || return 1; BASES_OUT=$REPLY
      if [ "$CONS_WINDOW" = auto ] && [ -n "$BASES_OUT" ]; then
        # Bases in front of the sequence can be real: the seed read lost its
        # first ones and the others have them. But a read with one more base at its start and one less
        # further on is aligned with that base in front of the graph, and the
        # path of racon begins there whatever the other reads have (1 read of
        # 186 in a PacBio bin; the next round could add another one). When
        # the first eight bases come back behind one to five new ones, the new
        # ones are cut off, unless more than half of the reads that have the
        # next 16 bases have them too (exact match, either strand).
        _fasta_bases "$CUR" || return 1; BASES_IN=$REPLY
        if [ "${BASES_OUT:0:8}" != "${BASES_IN:0:8}" ]; then
          for K in 1 2 3 4 5; do
            [ "${BASES_OUT:K:8}" = "${BASES_IN:0:8}" ] || continue
            $GAWK -v with="${BASES_OUT:0:K+16}" -v next16="${BASES_OUT:K:16}" '
              function rc(s,   i, r) {
                for (i = length(s); i; i--) r = r substr("TGCAN", index("ACGTN", substr(s, i, 1)), 1)
                return r
              }
              BEGIN { with_rc = rc(with); next_rc = rc(next16) }
              NR % 4 == 2 {
                s = toupper($0)
                if (index(s, next16) || index(s, next_rc)) n++
                if (index(s, with) || index(s, with_rc)) m++
              }
              END { exit !(2 * m > n) }' "$RB" && break
            BASES_OUT=${BASES_OUT:K}
            printf '%s\n%s' "$SEED_HEADER" "$BASES_OUT" > "$NXT" || return 1
            break
          done
        fi
      fi
      if [ -z "$BASES_OUT" ]; then
        # No sequence came back.
        # -w auto: a later round that returns nothing does not take away the
        # sequence of the round before (seen in a bin of two reads of 318 and
        # 1,149 bases: after round 1 minimap2 joined the two ends of the
        # short read into one overlap, which racon refuses).
        if [ "$CONS_WINDOW" = auto ] && [ "$i" -gt 1 ]; then
          break
        fi
        # Otherwise this attempt has no sequence. A later round has nothing
        # to polish: minimap2 would get an empty index and racon would end
        # with "empty target sequences set" (status 1). Until v1.2.10 those
        # rounds were run; they could only return nothing again.
        SWAP=$CUR; CUR=$NXT; NXT=$SWAP
        break
      fi
      if [ "${L3RSEQ_RACON_ALL_ROUNDS:-0}" != "1" ]; then
        _fasta_bases "$CUR" || return 1; BASES_IN=$REPLY
      else
        BASES_IN=
      fi
      SWAP=$CUR; CUR=$NXT; NXT=$SWAP
      [ "$BASES_OUT" = "$BASES_IN" ] && break
    done
    # a consensus sequence came out: no further attempt
    _fasta_bases "$CUR" || return 1
    [ -n "$REPLY" ] && break
  done

  # A tool failed: this bin has no result. No sequence is kept for it (what
  # is there may be cut short), and the line below ends up in bins_failed.tsv.
  if [ -n "$FAILED_TOOL" ]; then
    local MSG=""
    if [ "$FAILED_TOOL" = gawk ]; then
      [ -n "$SEED_ERR" ] && MSG=$(tail -n 1 "$SEED_ERR" 2> /dev/null | tr '\t' ' ')
      [ "$FAILED_RC" -eq 0 ] && MSG="no seed read from $RB"
    else
      MSG=$(tail -n 1 "$OUT/$FAILED_TOOL.err" 2> /dev/null | tr '\t' ' ')
    fi
    [ "$FAILED_RC" -gt 128 ] && MSG="ended by signal $((FAILED_RC - 128))${MSG:+; $MSG}"
    rm -f "${SR_FA:?}" "${TMP_FA:?}"
    _bin_status "$UMINO" "$BINSIZE" failed "$FAILED_TOOL" "$FAILED_RC" "$ATTEMPT" "$ROUNDS_RUN" "$MSG"
    return $?
  fi
  _fasta_bases "$CUR" || return 1
  [ "$ATTEMPT" -gt 1 ] && [ -n "$REPLY" ] && : > "$OUT/.preset_alone"
  # For measurements: one line "<bin> <rounds run>" per bin (the rounds of the
  # last attempt; a third word when the preset alone gave the consensus).
  if [ -n "${L3RSEQ_RACON_ROUNDS_LOG:-}" ]; then
    if [ -e "$OUT/.preset_alone" ]; then echo "$UMINO $ROUNDS_RUN preset_alone" >> "$L3RSEQ_RACON_ROUNDS_LOG"
    else echo "$UMINO $ROUNDS_RUN" >> "$L3RSEQ_RACON_ROUNDS_LOG"; fi
  fi

  # Rename and add binsize. A header line and one sequence line (what racon
  # and the seed step write) are rewritten by the shell itself; anything else
  # goes through sed as before. The result is always <bin>_sr.fa (empty when
  # the bin gave no consensus).
  local -a FA=()
  mapfile -t FA < "$CUR" || return 1
  if [ ${#FA[@]} -eq 2 ] && [[ ${FA[0]} == '>'* && ${FA[1]} != '>'* ]]; then
    printf '>%s;ubs=%s\n%s\n' "$UMINO" "$BINSIZE" "${FA[1]}" > "$SR_FA" || return 1
  else
    sed "s/^>.*/>$UMINO;ubs=$BINSIZE/" "$CUR" > "$SR_FA.new" && mv -- "$SR_FA.new" "$SR_FA" || return 1
  fi
  rm -f "${TMP_FA:?}" || return 1
  # Commit status only once the final file has been written.
  if [ -n "$REPLY" ]; then
    _bin_status "$UMINO" "$BINSIZE" ok
  else
    _bin_status "$UMINO" "$BINSIZE" none "$NONE_WHY" "$ATTEMPT" "$ROUNDS_RUN"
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
  mkdir -- "${DIRS[@]}" || return 1
  # the seed reads of all bins of the batch (one gawk; one per bin until v1.2.10)
  local -a SIZES=()
  local SIZE_FILE=$CONS_OUT/.seed_sizes.$$
  export CONS_SEED_ERR=$CONS_OUT/.seed_err.$$
  _seed_reads "$CONS_OUT" "$@" > "$SIZE_FILE" 2> "$CONS_SEED_ERR"
  export CONS_SEED_RC=$?
  [ "$_TOOL_STDERR" = /dev/stderr ] && cat "$CONS_SEED_ERR" >&2
  mapfile -t SIZES < "$SIZE_FILE" || return 1
  local K=0
  if [ "${#SIZES[@]}" -ne "$#" ] && [ "$CONS_SEED_RC" -eq 0 ]; then
    CONS_SEED_RC=2
    echo "unexpected number of seed sizes" >> "$CONS_SEED_ERR"
  fi
  for RB in "$@"; do
    if ! seed_racon "$RB" "$CONS_OUT" "$CONS_ROUNDS" "$CONS_PRESET" "${SIZES[K]:-0}" "$CONS_RACON_ARG"; then
      _bin_status "${DIRS[K]##*/}" "${SIZES[K]:-0}" failed io 1 "" "" "failed to read or publish a polishing file" || return 1
    fi
    K=$((K + 1))
  done
  rm -f "${SIZE_FILE:?}" "${CONS_SEED_ERR:?}"
  return 0
}

export -f _fasta_bases _bin_status _seed_reads seed_racon seed_racon_batch
export CONS_OUT=$OUT CONS_ROUNDS=$ROUNDS CONS_PRESET=$PRESET CONS_RACON_ARG=$RACON_ARG CONS_WINDOW=$WINDOW
export CONS_STATUS=$OUT/.status

# Perform assembly in parallel.
#
# Until v1.2.3 every bin was a GNU parallel job. Starting a job took about as
# long as one polishing round of a small bin, and one process handed out all
# jobs. Now xargs starts $THREADS shells at a time and each takes several
# bins (at most 16; fewer when the sample has few bins, so that all threads
# have work).
BIN_LIST=$OUT/.bins.txt
# The bins are dealt out so that every shell's batch starts with one of the
# largest bins and the batches started last hold only small ones: sorted by
# file size (largest first, then by name) and dealt to the batches in turn,
# like cards. (In `find` order a deep sample's last shells were often alone
# with the largest bins while the other threads had nothing left to do.)
# The order of the bins has no effect on the result.
filter_bins() {
  if [ -f "${SAMPLE:-}" ]; then
    grep -Ff "$SAMPLE" || [ "$?" -eq 1 ]
  else
    cat
  fi
}
if ! find -H "$IN" -name 'umi*bins.fastq' -printf '%s\t%p\n' |
     LC_ALL=C sort -t$'\t' -k1,1nr -k2,2 | cut -f2- | filter_bins > "$BIN_LIST.sorted"; then
  echo "[consensus_racon] ERROR: could not enumerate input bins." >&2
  exit 2
fi
N_BINS=$(wc -l < "$BIN_LIST.sorted") || exit 2
BATCH=$(( (N_BINS + THREADS * 4 - 1) / (THREADS * 4) ))
[ "$BATCH" -lt 1 ] && BATCH=1
[ "$BATCH" -gt 16 ] && BATCH=16
$GAWK -v batch=$BATCH '
  { bin[NR] = $0 }
  END {
    nb = int((NR + batch - 1) / batch)          # batches as xargs -n makes them
    last = NR - (nb - 1) * batch                # lines in the last batch
    i = 0
    for (k = 0; k < batch; k++)                 # deal: one bin to every batch in turn
      for (b = 0; b < nb; b++)
        if (b < nb - 1 || k < last) slot[b, k] = bin[++i]
    for (b = 0; b < nb; b++)
      for (k = 0; k < batch; k++)
        if ((b, k) in slot) print slot[b, k]
  }' "$BIN_LIST.sorted" > "$BIN_LIST"
DEAL_RC=$?
rm -f "${BIN_LIST:?}.sorted"
if [ "$DEAL_RC" -ne 0 ] || [ "$(wc -l < "$BIN_LIST")" -ne "$N_BINS" ]; then
  echo "[consensus_racon] ERROR: the list of UMI bins could not be written (gawk exit status $DEAL_RC)." >&2
  exit 2
fi
xargs -r -a "$BIN_LIST" -d '\n' -n $BATCH -P $THREADS bash -c 'seed_racon_batch "$@"' _
XARGS_RC=$?

# What became of each bin. Every shell wrote one line per bin it finished
# (see _bin_status); a bin without a line was in a shell that ended early.
#   bins_failed.tsv        a tool failed (or the bin was not reached)
#   bins_no_consensus.tsv  the tools ran and returned no sequence
# Each table is written only when it has a row.
# Supply an empty status stream even when there are no bins or workers.
: > "$OUT/.status.empty" || exit 2
LC_ALL=C sort -V "$OUT"/.status.* > "$OUT/.status_all" || exit 2
rm -f "${OUT:?}"/.status.* "${OUT:?}"/.seed_sizes.* "${OUT:?}"/.seed_err.*
COUNTS=$($GAWK -F'\t' -v OFS='\t' \
  -v failed="$OUT/bins_failed.tsv" -v none="$OUT/bins_no_consensus.tsv" '
  function failed_row(a, b, c, d, e, f, g) {
    if (!nf++) print "bin", "reads", "tool", "exit_status", "attempt", "round", "message" > failed
    print a, b, c, d, e, f, g > failed
  }
  ARGIND == 1 {
    if (seen[$1]++ || $3 !~ /^(failed|none|ok)$/) failed_row($1, $2, "", "", "", "", "duplicate or invalid worker status")
    if ($3 == "failed") failed_row($1, $2, $4, $5, $6, $7, $8)
    if ($3 == "none") {
      if (!nn++) print "bin", "reads", "reason", "attempts", "rounds_last_attempt" > none
      print $1, $2, $4, $5, $6 > none
    }
    next
  }
  {
    bin = $0; sub(/.*\//, "", bin); sub(/\.[^.]*$/, "", bin)
    if (!(bin in seen)) failed_row(bin, "", "", "", "", "", "not run: the shell that held this bin ended early")
    delete seen[bin]
  }
  END {
    for (bin in seen) failed_row(bin, "", "", "", "", "", "unexpected worker status")
    print nf + 0, nn + 0
  }
' "$OUT/.status_all" "$BIN_LIST") || exit 2
read -r N_FAILED N_NONE <<< "$COUNTS"
[[ $N_FAILED =~ ^[0-9]+$ && $N_NONE =~ ^[0-9]+$ ]] || exit 2
rm -f "${BIN_LIST:?}" "${OUT:?}"/.status_all
if [ "${N_FAILED:-1}" -gt 0 ] || [ "$XARGS_RC" -ne 0 ]; then
  echo "[consensus_racon] ERROR: a tool failed for ${N_FAILED:-?} of $N_BINS UMI bin(s) (xargs exit status $XARGS_RC):" >&2
  if [ -s "$OUT/bins_failed.tsv" ]; then
    $GAWK -F'\t' 'NR > 1 && NR <= 11 { printf "[consensus_racon]   %s: %s exit status %s: %s\n", $1, $3, $4, $7 }
                  NR == 12 { print "[consensus_racon]   ..." }' "$OUT/bins_failed.tsv" >&2
    echo "[consensus_racon]   All of them: $OUT/bins_failed.tsv" >&2
  fi
  echo "[consensus_racon]   No consensus file is written for this sample." >&2
  exit 2
fi

# Bins that got their consensus with the preset alone (see seed_racon).
N_PRESET_ALONE=$(find "$OUT/" -mindepth 2 -maxdepth 2 -name .preset_alone | wc -l)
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

final="$OUT/consensus_${OUT_NAME}.fa"
if ! find "$OUT/" -mindepth 2 -maxdepth 2 -name "*_sr.fa" -print0 |
     LC_ALL=C sort -z -V | xargs -0 -r cat > "$final.tmp" ||
   ! mv -- "$final.tmp" "$final"; then
  echo "[consensus_racon] ERROR: the consensus file could not be written." >&2
  exit 2
fi
exit 0
