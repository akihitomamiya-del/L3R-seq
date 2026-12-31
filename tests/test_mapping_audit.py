"""Reference aliases, replaced FASTA, damaged insert headers and CSV identity."""
import csv
import os
import shutil
import subprocess
from pathlib import Path

import pytest

from l3rseq.export_csv import sam_line_to_csv
from l3rseq.map_second_pass import check_primaries

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "07_map.sh"


def prepare(ref: Path, out: Path, *, readonly: bool = False) -> subprocess.CompletedProcess:
    cmd = 'source "$1"; '
    if readonly:
        cmd += '_reference_writable() { return 1; }; '
    cmd += 'prepare_reference "$2" "$3"; printf "%s\\n" "$REF_RESOLVED"'
    return subprocess.run(
        ["bash", "-c", cmd, "_", str(SCRIPT), str(ref), str(out)],
        capture_output=True, text=True,
    )


@pytest.mark.skipif(not shutil.which("samtools"), reason="samtools is required")
@pytest.mark.parametrize("readonly", [True, False])
def test_fai_stale_after_timestamp_preserved(tmp_path: Path, readonly: bool) -> None:
    ref = tmp_path / "template.fa"
    ref.write_text(">a\nACGT\n")
    stamp = ref.stat().st_mtime_ns
    subprocess.run(["samtools", "faidx", str(ref)], check=True)
    ref.write_text(">a comment\nACGT\n")
    os.utime(ref, ns=(stamp, stamp))
    res = prepare(ref, tmp_path / "out", readonly=readonly)
    assert res.returncode == 0, res.stderr
    resolved = Path(res.stdout.splitlines()[-1])
    assert Path(f"{resolved}.fai").read_text().split("\t")[2] == "11"
    if readonly:
        assert Path(f"{ref}.fai").read_text().split("\t")[2] == "3"


def test_staging_will_not_delete_input(tmp_path: Path) -> None:
    ref = tmp_path / "reference" / "template.fa"
    ref.parent.mkdir()
    ref.write_text(">a\nACGT\n")
    res = prepare(ref, tmp_path, readonly=True)
    assert ref.exists() and ref.read_text() == ">a\nACGT\n"
    assert res.returncode != 0 and "alias" in res.stderr


def test_no_sequence_before_fasta_header() -> None:
    check_primaries([], [])
    with pytest.raises(ValueError, match="before.*header"):
        check_primaries(["ACGT\n"], [])


def test_export_csv_embedded_commas() -> None:
    fields = ['read,1"b', "0", "contig,1", "1", "60", "4M", "*", "0", "0", "AGCT", "*"]
    assert next(csv.reader([sam_line_to_csv("\t".join(fields))])) == fields


@pytest.mark.skipif(not shutil.which("samtools"), reason="samtools is required")
@pytest.mark.parametrize("alias", ["tmp", "fai", "same", "dir"])
def test_reference_writes_preserve_inputs(tmp_path: Path, alias: str) -> None:
    ref = tmp_path / "template.fa"
    ref.write_bytes(b">a\r\nACGT\r\n")
    other = tmp_path / "other"
    other.mkdir()
    marker = other / "template.fa"
    marker.write_text("marker\n")
    if alias == "same":
        ref.write_bytes(b">a\nACGT")
        Path(f"{ref}.fai").hardlink_to(ref)
    elif alias == "dir":
        (tmp_path / "reference").symlink_to(other, target_is_directory=True)
    else:
        Path(f"{ref}.{alias}").symlink_to(marker)
    command = 'source "$1"; '
    if alias == "dir":
        command += '_reference_writable() { return 1; }; '
    command += 'prepare_reference "$2" "$3"; sanitize_fasta "$REF_RESOLVED"'
    result = subprocess.run(
        ["bash", "-c", command, "_", str(SCRIPT), str(ref), str(tmp_path)],
        capture_output=True, text=True,
    )
    assert marker.read_text() == "marker\n"
    assert not ref.is_symlink()
    assert ref.read_text().rstrip() == ">a\nACGT"
    assert result.returncode == (1 if alias == "dir" else 0), result.stderr


@pytest.mark.skipif(not shutil.which("samtools"), reason="samtools is required")
def test_index_shared_with_another_library_is_not_changed(tmp_path: Path) -> None:
    """The .fai is a hard link: a new index must not be written into the other library."""
    library, ref = tmp_path / "library.fa", tmp_path / "updated.fa"
    library.write_text(">ref\nACGT\n")
    subprocess.run(["samtools", "faidx", str(library)], check=True)
    before = Path(f"{library}.fai").read_bytes()
    Path(f"{ref}.fai").hardlink_to(f"{library}.fai")
    ref.write_text(">ref comment\nACGT\n")
    shutil.copystat(library, ref)
    res = prepare(ref, tmp_path / "out")
    assert res.returncode == 0, res.stderr
    used = res.stdout.splitlines()[-1]
    assert Path(f"{library}.fai").read_bytes() == before
    for path in (str(library), used):
        got = subprocess.run(["samtools", "faidx", path, "ref"], capture_output=True, text=True)
        assert got.stdout.split() == [">ref", "ACGT"]


@pytest.mark.parametrize("kind", ["hard", "soft"])
def test_linked_reference_that_needs_cleaning_is_copied(tmp_path: Path, kind: str) -> None:
    library, ref = tmp_path / "library.fa", tmp_path / "ref.fa"
    library.write_bytes(b">ref\r\nACGT\r\n")
    ref.hardlink_to(library) if kind == "hard" else ref.symlink_to(library)
    res = prepare(ref, tmp_path / "out")
    assert res.returncode == 0, res.stderr
    assert library.read_bytes() == b">ref\r\nACGT\r\n"
    assert Path(res.stdout.splitlines()[-1]).read_bytes() == b">ref\nACGT\n"


def test_changed_staged_copy_is_made_again(tmp_path: Path) -> None:
    ref = tmp_path / "ref.fa"
    ref.write_text(">ref\nACGT\n")
    used = Path(prepare(ref, tmp_path / "out", readonly=True).stdout.splitlines()[-1])
    assert used != ref
    stat = used.stat()
    used.write_text(">ref\nTTTT\n")
    os.utime(used, ns=(stat.st_atime_ns, stat.st_mtime_ns))
    res = prepare(ref, tmp_path / "out", readonly=True)
    assert res.returncode == 0, res.stderr
    assert Path(res.stdout.splitlines()[-1]).read_text() == ">ref\nACGT\n"
