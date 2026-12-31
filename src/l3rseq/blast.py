"""BLAST subprocess wrapper for L3Rseq step 09 chimera detection.

Replaces ``legacy/09b_blast_rightclip.sh@v1.2.1``. Runs ``blastn`` (via
``subprocess.run``) on batches of right-clipped sequences against two
reference databases:

1. **ChrM** database — detects translocations to the organellar reference.
   Hits set the ``TL`` tag to 1; the read is still walk-corrected.
2. **cDNA** database — detects PCR chimeras. Only queries that missed ChrM
   are searched. Hits mark the read as a chimera; it goes to the chimeric
   BAM instead of being walk-corrected.

Semantics match the bash exactly:

- If ``queries`` is empty → empty result, no FASTA written.
- Omitting both DBs disables BLAST. An explicitly named DB must be usable.
- Omitting just ``cdna_db`` requests a ChrM-only search.
- If both exist → ChrM first, then cDNA for reads that didn't hit ChrM.

A search that fails is an error (:class:`BlastError`), not "no hits": which
reads count as chimeric depends on the hits, so a run must not go on without
them. Until v1.2.10 the exit status of ``blastn`` was not looked at and its
messages were discarded (as the bash ``|| true`` did). "No hits" (exit status
0, empty table) stays a normal result.

All BLAST I/O is file-based; intermediate files are left in ``workdir`` and
their paths returned so the orchestrator can preserve them alongside the
corrected BAM (matches ``legacy/09_tail_correct.sh@v1.2.1:461-469`` which copies
the raw results into the sample output dir).
"""

from __future__ import annotations

import hashlib
import subprocess
from dataclasses import dataclass
from pathlib import Path

#: blastn tabular output columns for the ChrM search. Matches
#: ``legacy/09b_blast_rightclip.sh@v1.2.1:42``.
_CHRM_OUTFMT = (
    "6 qseqid sseqid pident length mismatch gapopen "
    "qstart qend sstart send evalue bitscore"
)

#: cDNA output adds one more column (``stitle``) for the subject title.
#: Matches ``legacy/09b_blast_rightclip.sh@v1.2.1:69``.
_CDNA_OUTFMT = _CHRM_OUTFMT + " stitle"


class BlastError(RuntimeError):
    """``blastn`` could not be started or ended with an error."""


@dataclass(frozen=True)
class BatchBlastResult:
    """Result of :func:`run_batch_blast`.

    Attributes:
        chrm_hits: Read indices (from the query tuples) that had ChrM hits.
            Empty frozenset when no ChrM search ran.
        cdna_hits: Read indices that had cDNA hits (among reads without
            ChrM hits). Empty frozenset when no cDNA search ran.
        query_fasta_path: Path to the built query FASTA, or ``None`` if no
            BLAST ran. The orchestrator should copy this to
            ``{sample}/blast_rightclip_queries.fa`` for inspection when not
            ``None``.
        chrm_raw_path: Path to the raw ChrM tabular output, or ``None``.
            Copied to ``{sample}/blast_chrm_results.txt``.
        cdna_raw_path: Path to the raw cDNA tabular output, or ``None``.
            Copied to ``{sample}/blast_cdna_results.txt``.
    """

    chrm_hits: frozenset[int]
    cdna_hits: frozenset[int]
    query_fasta_path: Path | None
    chrm_raw_path: Path | None
    cdna_raw_path: Path | None


def database_digest(name: str) -> str:
    """Checksum of all sequences that BLAST finds under this name, with their names.

    BLAST itself is asked: the name can stand for files here or in a folder of ``BLASTDB``, for
    several volumes, or for an alias that takes a part of other databases.

    Raises:
        BlastError: BLAST cannot open such a database.
    """
    h, end = hashlib.sha256(), b""
    try:
        run = subprocess.Popen(
            ["blastdbcmd", "-dbtype", "nucl", "-db", name, "-entry", "all", "-outfmt", "%a %t %s"],
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        )
    except OSError as exc:
        raise BlastError(f"blastdbcmd could not be started ({exc})") from None
    with run:
        while run.stdout and (block := run.stdout.read(1048576)):
            h.update(block)
            end = block[-500:]
    if run.returncode:
        said = " | ".join(end.decode(errors="replace").strip().splitlines()[-3:])
        raise BlastError(f"Cannot open BLAST database {name} ({run.returncode}): {said}")
    return h.hexdigest()


def _write_query_fasta(queries: list[tuple[int, str]], path: Path) -> None:
    """Write the query batch as FASTA with ``>Rightclip_<idx>`` headers.

    Format matches ``legacy/09b_blast_rightclip.sh@v1.2.1:22``::

        >Rightclip_<idx>
        <sequence>
    """
    with path.open("w") as fh:
        for read_idx, seq in queries:
            fh.write(f">Rightclip_{read_idx}\n{seq}\n")


def _parse_hits(tabular_path: Path) -> frozenset[int]:
    """Extract unique read indices from a blastn tabular output file.

    The first column (``qseqid``) has the form ``Rightclip_<idx>``. Returns
    a frozenset of the parsed integer indices, matching the bash pipeline
    ``cut -f1 | sort -u`` in ``legacy/09b_blast_rightclip.sh@v1.2.1:47,76``.
    """
    hits: set[int] = set()
    if not tabular_path.is_file():
        raise BlastError(f"blastn did not write its result table: {tabular_path}")
    with tabular_path.open() as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            qseqid = line.split("\t", 1)[0]
            if qseqid.startswith("Rightclip_"):
                try:
                    hits.add(int(qseqid[len("Rightclip_") :]))
                except ValueError:
                    continue
    return frozenset(hits)


def _run_blastn(
    blastn: str,
    db: Path,
    query: Path,
    out: Path,
    outfmt: str,
) -> None:
    """Run ``blastn`` once.

    Raises:
        BlastError: ``blastn`` is not installed, or it ended with an exit
            status other than 0 (1 = query or options, 2 = database, 3 =
            search, 4 = out of memory, negative = ended by a signal). The
            message holds the last lines blastn wrote. An exit status of 0
            with an empty table is "no hits" and raises nothing.

    Until v1.2.10 the exit status was ignored and the messages discarded
    (the bash ``|| true`` of ``legacy/09b_blast_rightclip.sh@v1.2.1:43,71``):
    after a failed search every read was treated as "no hit".
    """
    try:
        proc = subprocess.run(  # noqa: S603  (blastn is a trusted binary)
            [
                blastn, "-task", "megablast",
                "-db", str(db),
                "-query", str(query),
                "-outfmt", outfmt,
                "-out", str(out),
            ],
            check=False,
            stderr=subprocess.PIPE,
            text=True,
        )
    except OSError as exc:
        raise BlastError(f"blastn could not be started ({exc})") from None
    if proc.returncode != 0:
        tail = " | ".join((proc.stderr or "").strip().splitlines()[-3:])
        raise BlastError(
            f"blastn failed (exit status {proc.returncode}) on database {db}"
            + (f": {tail}" if tail else "")
        )


def _empty_result() -> BatchBlastResult:
    return BatchBlastResult(
        chrm_hits=frozenset(),
        cdna_hits=frozenset(),
        query_fasta_path=None,
        chrm_raw_path=None,
        cdna_raw_path=None,
    )


def run_batch_blast(
    queries: list[tuple[int, str]],
    chrm_db: Path | None,
    cdna_db: Path | None,
    workdir: Path,
    blastn: str = "blastn",
) -> BatchBlastResult:
    """Run batch BLAST against ChrM and cDNA DBs on a set of rightclip queries.

    Mirrors ``legacy/09b_blast_rightclip.sh@v1.2.1:25-80`` with the bash's
    ``init_blast_batch`` / ``collect_blast_query`` / ``lookup_*`` functions
    folded into a single call: the caller passes the full query list and
    gets back frozensets to use with ``in`` checks.

    Args:
        queries: List of ``(read_idx, rightclip_seq)`` tuples. ``read_idx``
            must be unique per query. Empty list short-circuits to an
            empty result.
        chrm_db: Path to the ChrM BLAST DB (no file extension). Omit both
            databases to disable BLAST.
        cdna_db: Path to the cDNA BLAST DB. Only searched for reads that
            had no ChrM hit. ``None`` disables cDNA search.
        workdir: Directory for intermediate files (query FASTA, raw outputs).
            Must already exist.
        blastn: blastn executable path. Defaults to ``"blastn"`` (must be on
            PATH — step 09's conda env NanoporeMap includes BLAST+).

    Returns:
        :class:`BatchBlastResult` with the two hit sets and paths to the
        preserved intermediate files (or ``None`` paths when no BLAST ran).
    """
    if not queries:
        return _empty_result()

    if chrm_db is None:
        if cdna_db is not None:
            raise BlastError("--blast-db2 requires --blast-db")
        return _empty_result()

    query_fasta = workdir / "blast_batch.fa"
    _write_query_fasta(queries, query_fasta)

    # ChrM search (primary)
    chrm_raw = workdir / "batch_blast_chrm_raw.txt"
    _run_blastn(blastn, chrm_db, query_fasta, chrm_raw, _CHRM_OUTFMT)
    chrm_hits = _parse_hits(chrm_raw)

    # cDNA search (optional, only for reads that missed ChrM)
    cdna_hits: frozenset[int] = frozenset()
    cdna_raw: Path | None = None
    if cdna_db is not None:
        missed_chrm = [q for q in queries if q[0] not in chrm_hits]
        if missed_chrm:
            no_chrm_fasta = workdir / "batch_no_chrm.fa"
            _write_query_fasta(missed_chrm, no_chrm_fasta)
            cdna_raw = workdir / "batch_blast_cdna.txt"
            _run_blastn(blastn, cdna_db, no_chrm_fasta, cdna_raw, _CDNA_OUTFMT)
            cdna_hits = _parse_hits(cdna_raw)

    return BatchBlastResult(
        chrm_hits=chrm_hits,
        cdna_hits=cdna_hits,
        query_fasta_path=query_fasta,
        chrm_raw_path=chrm_raw,
        cdna_raw_path=cdna_raw,
    )
