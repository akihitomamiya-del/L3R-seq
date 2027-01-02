"""Records of the results of a run (src/l3rseq/records.py).

A small run is made by hand: each "step" writes short files between ``begin`` and ``finish``, as
the real steps do. What the real steps and both launchers make of it: tests/test_run_folders.py.
"""

from __future__ import annotations

import ast
import json
import os
import shutil
from collections.abc import Callable
from pathlib import Path

import pytest

from l3rseq import records
from l3rseq.records import FRESH, ROOT, STEPS, RecordError

RPI = ("RPI_1", "RPI_2")
READS = "@r\nACGT\n+\nIIII\n" * 12


class Run:
    """A run folder, its raw reads, and the settings of all steps."""

    def __init__(self, root: Path, name: str = "run") -> None:
        self.root, self.out, self.raw = root, root / name, root / "raw"
        for barcode in ("barcode01", "barcode02"):
            (self.raw / barcode).mkdir(parents=True, exist_ok=True)
            (self.raw / barcode / "a.fastq.gz").write_text(barcode)
        for ref in ("ref.fa", "rpi.fasta"):
            (root / ref).write_text(">x\nACGT\n")
        self.settings = {step: dict.fromkeys(spec.settings, "") for step, spec in STEPS.items()}
        self.settings["03"]["rpi_fasta"] = str(root / "rpi.fasta")
        self.settings["filter"]["prefilter_ref"] = str(root / "ref.fa")
        for step in ("07", "08", "09"):
            self.settings[step]["reference"] = str(root / "ref.fa")

    def folder(self, step: str) -> Path:
        return self.raw if step == "raw" else self.out / STEPS[step].folder

    def begin(self, step: str, sources: dict[str, Path] | None = None) -> list[str]:
        before = {"filter": ("03",), "11": ("09",)}.get(step, [*STEPS[step].reads][:2])
        if step == "04":
            before = ("03",)
        chosen = sources or {name: self.folder(name) for name in before}
        return records.begin(step, self.out, chosen, self.settings[step])

    def write(self, step: str, unit: str, text: str = "") -> None:
        """The files of a step, for a barcode, a sample or all samples."""
        members = [unit]
        if unit == "all":
            members = [s for r in records.Stage(step, self.folder(step)).unfinished.values()
                       for s in r["samples"]]
        for member in members:
            barcode, _, sample = member.partition("/")
            for name in STEPS[step].writes:
                if name.endswith("?") and step != "04":
                    continue
                if step == "03":
                    for rpi in RPI:
                        (self.folder(step) / barcode / f"{barcode}_{rpi}.fastq").write_text(READS)
                    folder = self.folder(step) / barcode
                    (folder / f"{barcode}_RPI_9.fastq").write_text(READS[: len(READS) * 8 // 12])
                    (folder / f"{barcode}_unclassified.fastq").write_text(READS)
                    continue
                name = name.rstrip("?").replace("{b}", barcode).replace("{s}", sample)
                path = self.folder(step) / name.replace("*", "_x")
                if step == "04" and name.endswith("UMIclusterfull"):
                    path = path / "0" / "umi1bins.fastq"
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(f"{step} {member} {text}")

    def do(self, *steps: str, sources: dict[str, Path] | None = None) -> dict[str, list[str]]:
        """Make steps, and return what each of them had to do."""
        done = {}
        for step in steps:
            done[step] = self.begin(step, sources)
            for unit in done[step]:
                self.write(step, unit)
                records.finish(step, self.out, unit)
        return done


@pytest.fixture(autouse=True)
def no_waiting(monkeypatch: pytest.MonkeyPatch) -> None:
    """``finish`` waits for the next tick of the clock when a file is newer than that."""
    monkeypatch.setattr(records.time, "sleep", lambda seconds: None)


ALL = tuple(step for step in STEPS if step != "filter")
SAMPLES = [f"{b}/{b}_{r}" for b in ("barcode01", "barcode02") for r in RPI]


@pytest.fixture
def run(tmp_path: Path) -> Run:
    run = Run(tmp_path)
    run.do(*ALL)
    return run


def nothing(done: dict[str, list[str]]) -> bool:
    return not any(done.values())


class TestARunThatIsRepeated:
    def test_what_there_is_to_do(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        done = Run(tmp_path).do(*ALL)
        assert done["01"] == done["03"] == ["barcode01", "barcode02"]
        assert done["04"] == done["10"] == SAMPLES  # RPI_9 has fewer than 10 reads
        assert "Skipping barcode01/barcode01_RPI_9: 8 read(s)" in capsys.readouterr().err
        assert done["09"] == done["11"] == ["all"]

    def test_the_same_again(self, run: Run) -> None:
        assert nothing(run.do(*ALL))

    def test_another_setting(self, run: Run, monkeypatch: pytest.MonkeyPatch) -> None:
        monkeypatch.setenv(records.MAKES, " ".join(ALL))
        run.settings["06"]["target_fwd"] = "ACGT"
        done = run.do(*ALL)
        assert [step for step in ALL if done[step]] == ["06", "07", "08", "09", "10", "11", "12"]
        assert nothing(run.do(*ALL))

    @pytest.mark.parametrize("value", ["TRUE", "1", 1, True, "1.0"])
    def test_one_spelling_for_a_setting(self, run: Run, value: object) -> None:
        run.settings["09"]["keep_chimeric"] = "0"
        assert records.entry("09", run.settings["09"])["keep_chimeric"] == "0"
        run.settings["09"]["keep_chimeric"] = value
        assert records.entry("09", run.settings["09"])["keep_chimeric"] == "1"

    def test_a_result_that_was_changed_or_deleted_is_made_again(self, run: Run) -> None:
        sample = run.folder("06") / SAMPLES[1]
        (sample / f"{sample.name}_extracted_trimmed.fa").write_text("changed")
        assert run.do("06")["06"] == [SAMPLES[1]]
        shutil.rmtree(sample)
        assert run.do("06")["06"] == [SAMPLES[1]]
        assert nothing(run.do(*ALL))  # the same files came out again

    def test_a_copied_run(self, run: Run) -> None:
        shutil.copytree(run.out, run.root / "copy")
        run.out = run.root / "copy"
        assert nothing(run.do(*ALL))

    def test_a_run_that_was_stopped(self, tmp_path: Path) -> None:
        run = Run(tmp_path)
        run.do("01", "02", "03", "04")
        for unit in run.begin("05")[:2]:
            run.write("05", unit)
            records.finish("05", run.out, unit)
        run.write("05", SAMPLES[2], "half")
        with pytest.raises(RecordError, match="step 5 was not finished for barcode02/.*step 5"):
            run.begin("06")
        assert run.begin("05") == SAMPLES[2:]
        assert not list((run.folder("05") / SAMPLES[2]).iterdir())  # the half result is gone

    def test_everything_was_deleted(self, run: Run) -> None:
        """An empty run folder: other raw reads are no mistake there."""
        for step in ALL:
            shutil.rmtree(run.folder(step))
        (run.raw / "barcode01" / "a.fastq.gz").write_text("other")
        assert run.do("01")["01"] == ["barcode01", "barcode02"]


class TestReadsAndBinsAreDeleted:
    def test_later_steps_do_not_need_them(self, run: Run) -> None:
        for step in ("01", "02", "03"):
            shutil.rmtree(run.folder(step))
        for sample in SAMPLES:
            shutil.rmtree(run.folder("04") / sample / "UMIclusterfull")
        assert nothing(run.do("05", "06", "09", "12"))

    def test_the_umis_are_gone_when_the_flags_are_made_again(self, run: Run) -> None:
        """Step 12 goes on without the search for carry-over, and says so (test_flag_bins.py)."""
        shutil.rmtree(run.folder("04"))
        assert nothing(run.do("12"))
        run.settings["12"]["flag_low_reads"] = "1"
        assert run.do("12")["12"] == ["all"]
        record = records.Stage("12", run.folder("12")).records["all"]
        assert not [name for name in record["read"] if name.startswith("04_umi")]

    def test_the_columns_of_the_table_are_no_such_file(self, run: Run) -> None:
        """Step 10 takes them from step 09. Without this file it would write other ones."""
        (run.folder("09") / SAMPLES[0] / "barcode01_RPI_1_corrected.schema.json").unlink()
        assert nothing(run.do("10"))
        (run.folder("10") / "barcode01_barcode01_RPI_1.csv").unlink()
        with pytest.raises(RecordError, match="schema.json was deleted and is needed .* at step 9"):
            run.begin("10")

    def test_they_are_needed_again(self, run: Run, monkeypatch: pytest.MonkeyPatch) -> None:
        monkeypatch.setenv(records.MAKES, " ".join(ALL))
        shutil.rmtree(run.folder("04") / SAMPLES[0] / "UMIclusterfull")
        run.settings["05"]["consensus_rounds"] = 3
        with pytest.raises(RecordError, match="was deleted and is needed again. Start .*step 4"):
            run.begin("05")
        assert (run.folder("05") / SAMPLES[0] / "consensus_x.fa").exists()


class TestOnlyOneRun:
    def test_other_raw_reads(self, run: Run) -> None:
        (run.raw / "barcode02" / "a.fastq.gz").write_text("other")
        with pytest.raises(RecordError, match=f"other reads or results for barcode02. {FRESH}"):
            run.begin("01")
        with pytest.raises(RecordError, match="raw reads of barcode02"):
            records.check_raw(run.out, run.raw)

    def test_one_more_raw_file(self, run: Run) -> None:
        records.check_raw(run.out, run.raw)
        (run.raw / "barcode01" / "b.fastq.gz").write_text("more")
        with pytest.raises(RecordError, match="raw reads of barcode01"):
            records.check_raw(run.out, run.raw)
        shutil.rmtree(run.raw / "barcode01")  # moved away
        records.check_raw(run.out, run.raw)

    @pytest.mark.parametrize("step", ["04", "05", "07", "09"])
    def test_a_barcode_that_is_not_in_the_run_any_more(self, run: Run, step: str) -> None:
        shutil.rmtree(run.raw / "barcode02")
        for name in ALL:
            if name != step:
                shutil.rmtree(run.folder(name) / "barcode02", ignore_errors=True)
        (run.folder("01") / "barcode02.fastq.gz").unlink()
        for name in ("10", "11", "12"):
            shutil.rmtree(run.folder(name))
        with pytest.raises(RecordError, match="has barcode02/.* not in this run"):
            run.begin("01")

    def test_a_barcode_is_added(self, run: Run, monkeypatch: pytest.MonkeyPatch) -> None:
        (run.raw / "barcode03").mkdir()
        (run.raw / "barcode03" / "a.fastq.gz").write_text("3")
        assert run.do("01", "02", "03") == {n: ["barcode03"] for n in ("01", "02", "03")}
        with pytest.raises(RecordError, match="step 4 has not been run for barcode03/"):
            run.begin("06")
        monkeypatch.setenv(records.MAKES, " ".join(ALL))
        done = run.do(*ALL)
        assert done["05"] == [f"barcode03/barcode03_{r}" for r in RPI] and done["09"] == ["all"]

    def test_samples_of_two_runs(self, run: Run) -> None:
        """The folders of steps 01 to 03 are gone."""
        other = Run(run.root, "other")
        other.settings["05"]["consensus_rounds"] = 3
        other.do(*ALL)
        for r in (run, other):
            for step in ("01", "02", "03"):
                shutil.rmtree(r.folder(step))
        sample = Path("05_consensus") / SAMPLES[0]
        for place in (sample, Path(records.NAME) / sample.parent):
            shutil.rmtree(run.out / place)
            shutil.copytree(other.out / place, run.out / place)
        with pytest.raises(RecordError, match="consensus_rounds"):
            run.begin("06")

    def test_results_exchanged_between_samples(self, run: Run) -> None:
        """The records say which file belongs to which sample."""
        one, two = (run.folder("04") / s / "UMIclusterfull" for s in SAMPLES[:2])
        one.rename(run.root / "x")
        two.rename(one)
        (run.root / "x").rename(two)
        with pytest.raises(RecordError, match="UMIclusterfull was changed after step 4"):
            run.begin("05")

    def test_an_earlier_step_was_repeated(self, run: Run) -> None:
        run.settings["05"]["consensus_rounds"] = 3
        for name in ("10", "11", "12"):
            shutil.rmtree(run.folder(name))
        with pytest.raises(RecordError, match="06_extract .* made after step 5 with consensus_"):
            run.begin("05")
        os.environ[records.MAKES] = "05 06 07 08 09"
        try:
            run.do("05")
        finally:
            del os.environ[records.MAKES]
        with pytest.raises(RecordError, match="06_extract .*not made from the present.*step 6"):
            run.begin("10")

    def test_a_run_that_was_stopped_between_two_steps(
        self, run: Run, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setenv(records.MAKES, "07 08 09 10 11 12")
        run.settings["07"]["map_preset"] = "other"
        run.do("07")
        with pytest.raises(RecordError, match="08_variants .*step 7 with map_preset.*at step 8"):
            run.begin("09")

    def test_the_same_step_gave_another_file(
        self, run: Run, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Another version of a tool, with the same settings."""
        shutil.rmtree(run.folder("05"))
        for unit in run.begin("05"):
            run.write("05", unit, "other racon")
            records.finish("05", run.out, unit)
        with pytest.raises(RecordError, match="06_extract .* from the present 05_consensus"):
            run.begin("07")
        monkeypatch.setenv(records.MAKES, " ".join(ALL))
        assert run.begin("06") == SAMPLES

    def test_steps_that_are_not_made_again_must_fit(self, run: Run) -> None:
        run.settings["09"]["count_pattern"] = "TC"
        with pytest.raises(RecordError, match="10_csv .* made after step 9 with count_pattern"):
            run.begin("09")

    def test_two_references(self, run: Run) -> None:
        (run.root / "other.fa").write_text(">x\nACGA\n")
        run.settings["08"]["reference"] = str(run.root / "other.fa")
        with pytest.raises(RecordError, match="step 7 was given another reference than step 8"):
            run.begin("08")

    def test_the_cleaned_copy_of_a_reference_is_the_same(self, run: Run) -> None:
        (run.root / "copy.fa").write_bytes(b">x\r\nACGT")
        for step in ("07", "08", "09"):
            run.settings[step]["reference"] = str(run.root / "copy.fa")
        assert nothing(run.do("07", "08", "09"))


class TestResultsFromElsewhere:
    @pytest.mark.parametrize("step", ["04", "05", "09", "10", "11", "12"])
    def test_results_without_a_record_are_not_replaced(self, run: Run, step: str) -> None:
        shutil.rmtree(run.out / records.NAME / STEPS[step].folder)
        for first in ("01", step):
            with pytest.raises(RecordError, match=f"{STEPS[step].folder} has results without a"):
                run.begin(first)

    def test_other_files_beside_the_tables(self, run: Run) -> None:
        for name in ("10_csv/all_samples.csv", "11_count/notes.tsv", "12_flags/mine.tsv"):
            (run.out / name).write_text("mine")
        os.environ[records.MAKES] = " ".join(ALL)
        run.settings["09"]["count_pattern"] = "TC"
        try:
            run.do(*ALL)
        finally:
            del os.environ[records.MAKES]
        assert (run.out / "10_csv/all_samples.csv").exists()
        assert (run.out / "11_count/notes.tsv").exists()
        assert (run.out / "12_flags/mine.tsv").exists()

    def test_an_older_result_needs_the_switch(
        self, run: Run, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        new = Run(run.root, "new")
        old = {"05": run.folder("05")}
        shutil.rmtree(run.out / records.NAME)
        with pytest.raises(RecordError, match=f"without a record.*{records.UNCHECKED}=1"):
            new.begin("06", old)
        monkeypatch.setenv(records.UNCHECKED, "1")
        assert new.do("06", sources=old)["06"] == SAMPLES
        assert new.do("07")["07"] == SAMPLES
        path = next((run.folder("05") / SAMPLES[0]).glob("consensus*.fa"))
        path.write_text("changed")
        with pytest.raises(RecordError, match="other reads or results"):
            new.begin("06", old)

    def test_another_version_of_a_step(self, run: Run, monkeypatch: pytest.MonkeyPatch) -> None:
        now = records.code_id
        monkeypatch.setattr(records, "code_id", lambda s: "other" if s == "05" else now(s))
        with pytest.raises(RecordError, match="made with another version of step 5"):
            run.begin("06")
        monkeypatch.setenv(records.UNCHECKED, "1")
        assert nothing(run.do("06", "09"))

    def test_reads_that_were_demultiplexed_elsewhere(self, tmp_path: Path) -> None:
        run = Run(tmp_path)
        for barcode in ("barcode01", "barcode02"):
            (run.folder("03") / barcode).mkdir(parents=True)
            run.write("03", barcode)
        done = run.do(*ALL[3:])
        assert done["04"] == SAMPLES and done["12"] == ["all"]
        assert nothing(run.do(*ALL[3:]))
        (run.folder("03") / f"{SAMPLES[0]}.fastq").write_text(READS * 2)
        with pytest.raises(RecordError, match="other reads or results for barcode01/"):
            run.begin("04")

    def test_reads_of_the_user_beside_those_of_the_run(self, run: Run) -> None:
        """One name for all samples, because a rule of Snakemake can have only one."""
        (run.folder("03") / "barcode03").mkdir()
        run.write("03", "barcode03")
        assert "barcode03/barcode03_RPI_1" in run.do("04")["04"]
        assert len({r["key"] for r in records.Stage("04", run.folder("04")).records.values()}) == 1

    def test_the_folder_of_another_step(self, run: Run) -> None:
        with pytest.raises(RecordError, match="07_map is not the folder of step 6"):
            run.begin("07", {"06": run.folder("07")})

    def test_a_late_start_from_another_run(self, run: Run, monkeypatch: pytest.MonkeyPatch) -> None:
        new = Run(run.root, "new")
        monkeypatch.setenv(records.LINK, "1")
        assert new.do("08", sources={"07": run.folder("07")})["08"] == SAMPLES
        assert (new.out / "07_map").resolve() == run.folder("07").resolve()
        assert (new.out / "04_umi").resolve() == run.folder("04").resolve()
        assert not (new.out / "08_variants").is_symlink()
        assert new.do("09", "10", "12")["12"] == ["all"]
        with pytest.raises(RecordError, match="Refusing to write through the link"):
            new.begin("07")

    def test_a_late_start_leaves_no_link_when_it_is_refused(
        self, run: Run, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setenv(records.LINK, "1")
        new = Run(run.root, "new")
        (run.folder("07") / SAMPLES[0] / f"{SAMPLES[0].split('/')[1]}_primary.sort.bam").unlink()
        with pytest.raises(RecordError, match="deleted and is needed again"):
            new.begin("08", {"07": run.folder("07")})
        assert not list(new.out.glob("*"))

    def test_a_late_start_beside_results_of_another_run(
        self, run: Run, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setenv(records.LINK, "1")
        new = Run(run.root, "new")
        new.do("01", "02")
        with pytest.raises(RecordError, match="01_concat is there already and is not"):
            new.begin("08", {"07": run.folder("07")})
        assert not (new.out / "07_map").exists()


class TestWhileAStepIsAtWork:
    def test_a_source_is_replaced(self, tmp_path: Path) -> None:
        """The raw file, and the reference."""
        run = Run(tmp_path)
        unit = run.begin("01")[0]
        run.write("01", unit)
        (run.raw / unit / "a.fastq.gz").write_text("other")
        with pytest.raises(RecordError, match="a.fastq.gz was changed while step 1 was at work"):
            records.finish("01", run.out, unit)

    def test_the_reference_is_replaced(self, run: Run) -> None:
        shutil.rmtree(run.folder("07"))
        unit = run.begin("07")[0]
        run.write("07", unit)
        (run.root / "ref.fa").write_text(">x\nACGT\n\n")
        with pytest.raises(RecordError, match="reference was changed while step 7 was at work"):
            records.finish("07", run.out, unit)
        (run.root / "ref.fa").write_bytes(b">x\r\nACGT")  # the clean-up of step 07 is no change
        records.finish("07", run.out, unit)

    def test_a_result_is_missing(self, run: Run) -> None:
        shutil.rmtree(run.folder("07"))
        unit = run.begin("07")[0]
        with pytest.raises(RecordError, match="There is no .*_mapped_only.sam"):
            records.finish("07", run.out, unit)
        assert unit in records.Stage("07", run.folder("07")).unfinished

    def test_one_command_at_a_time(self, tmp_path: Path) -> None:
        first = records.lock(tmp_path)
        assert first is not None
        with pytest.raises(RecordError, match="another L3Rseq command is at work"):
            records.lock(tmp_path)
        os.close(first)


class TestLinksAndCopies:
    def test_no_writing_through_a_link(self, run: Run, tmp_path: Path) -> None:
        other = Run(tmp_path, "other")
        other.do("01", "02", "03", "04")
        (other.out / "05_consensus").symlink_to(run.folder("05"))
        with pytest.raises(RecordError, match="Refusing to write through the link .*05_consensus"):
            other.begin("05")
        (other.out / "05_consensus").unlink()
        (other.out / "05_consensus").mkdir()
        (other.out / "05_consensus" / "barcode01").symlink_to(run.folder("05") / "barcode01")
        with pytest.raises(RecordError, match="Refusing to write through the link .*barcode01"):
            other.begin("05")

    def test_hard_links_of_a_copied_run(self, run: Run) -> None:
        shutil.copytree(run.out, run.root / "copy", copy_function=os.link)
        before = {p: p.read_bytes() for p in run.out.rglob("*") if p.is_file()}
        copy = Run(run.root, "copy")
        os.environ[records.MAKES] = " ".join(ALL)
        for step in ALL[1:]:
            if name := next(iter(copy.settings[step]), ""):
                if name not in ("rpi_fasta", "reference", "umi_method", "regions"):
                    copy.settings[step][name] = "3"
        try:
            copy.do(*ALL)
        finally:
            del os.environ[records.MAKES]
        assert before == {p: p.read_bytes() for p in run.out.rglob("*") if p.is_file()}

    def test_a_broken_link_among_the_raw_reads(self, tmp_path: Path) -> None:
        run = Run(tmp_path)
        (run.raw / "barcode01" / "b.fastq.gz").symlink_to("/nowhere")
        with pytest.raises((RecordError, OSError)):
            run.begin("01")

    def test_an_empty_gzip_file(self, tmp_path: Path) -> None:
        run = Run(tmp_path)
        (run.raw / "barcode01" / "a.fastq.gz").write_text("")
        with pytest.raises(RecordError, match="Zero-byte gzip input"):
            run.begin("01")


def plan(run: Run, *steps: str) -> dict[str, object]:
    return {step: records.entry(step, run.settings[step]) for step in steps or ALL}


Change = Callable[[Run], object]


class TestThePlanOfSnakemake:
    @pytest.mark.parametrize(("step", "name"), [
        (step, name) for step in ALL for name in ("code", *STEPS[step].settings)])
    def test_the_names_hold_all_settings(self, run: Run, step: str, name: str) -> None:
        """Snakemake makes again what has no record of the name that it looks for."""
        now = plan(run)
        other = {**now, step: {**now[step], name: "other"}}
        from_here = ALL[ALL.index(step):] if step < "10" else (step,)
        assert from_here == tuple(s for s in ALL if records.key(s, other) != records.key(s, now))

    def test_a_finished_run(self, run: Run) -> None:
        records.check_plan(run.out, plan(run))
        for step in ALL:
            kind = STEPS[step].unit
            unit = {"all": "all", "{b}": "barcode01"}.get(kind, SAMPLES[0])
            assert Path(records.record_path(run.out, step, unit, plan(run))).is_file()

    @pytest.mark.parametrize("change", [
        lambda run: shutil.rmtree(run.folder("06")),
        lambda run: shutil.rmtree(run.folder("03")),
        lambda run: shutil.rmtree(run.folder("04") / SAMPLES[0] / "UMIclusterfull"),
        lambda run: shutil.rmtree(run.raw),
        lambda run: run.settings["05"].update(consensus_rounds=3),
        lambda run: run.settings["02"].update(adapter_fwd="A"),
        lambda run: (run.folder("10") / "barcode01_barcode01_RPI_1.csv").unlink(),
        lambda run: (run.folder("12") / "bin_flags.tsv").unlink(),
    ])
    def test_what_snakemake_settles_by_itself(self, run: Run, change: Change) -> None:
        change(run)
        records.check_plan(run.out, plan(run))
        records.check_raw(run.out, run.raw)

    @pytest.mark.parametrize(("change", "message"), [
        (lambda run: (run.folder("05") / SAMPLES[0] / "consensus_x.fa").write_text("x"),
         "consensus_x.fa was changed or deleted after step 5"),
        (lambda run: (run.folder("09") / SAMPLES[0] / "barcode01_RPI_1_corrected.sam").unlink(),
         "corrected.sam was changed or deleted after step 9.*Delete .*09_correct and"),
        (lambda run: (run.folder("12") / "library_check.tsv").unlink(),
         "Delete .*12_flags/bin_flags.tsv and start"),
        (lambda run: shutil.rmtree(run.out / records.NAME / "07_map"), "07_map has results with"),
    ])
    def test_what_it_would_not_notice(self, run: Run, change: Change, message: str) -> None:
        change(run)
        with pytest.raises(RecordError, match=message):
            records.check_plan(run.out, plan(run))

    def test_an_older_result_under_the_same_name(self, run: Run) -> None:
        """A step was made again in another way, and its old folder was put back."""
        old = next((run.out / records.NAME / "06_extract" / "barcode01").glob("barcode01_RPI_1.*"))
        text, when = old.read_text(), old.stat().st_mtime_ns
        shutil.rmtree(run.folder("05"))
        for unit in run.begin("05"):
            run.write("05", unit, "other")
            records.finish("05", run.out, unit)
        records.check_plan(run.out, plan(run))  # step 05 is newer: Snakemake makes 06 again
        for path in (run.out / records.NAME / "05_consensus").rglob("*.json"):
            os.utime(path, ns=(when - 1, when - 1))
        old.write_text(text)
        os.utime(old, ns=(when, when))
        with pytest.raises(RecordError, match="06_extract .* from the present 05_consensus"):
            records.check_plan(run.out, plan(run))

    def test_a_step_that_is_not_asked_for(self, run: Run) -> None:
        some = [step for step in ALL if step != "11"]
        records.check_plan(run.out, plan(run, *some))
        run.settings["09"]["count_pattern"] = "TC"
        with pytest.raises(RecordError, match="11_count .all. was made after step 9 with count_p"):
            records.check_plan(run.out, plan(run, *some))
        shutil.rmtree(run.folder("11"))
        records.check_plan(run.out, plan(run, *some))

    def test_a_link_to_another_run(self, run: Run) -> None:
        new = Run(run.root, "new")
        new.out.mkdir()
        (new.out / "07_map").symlink_to(run.folder("07"))
        with pytest.raises(RecordError, match="Refusing to write through the link"):
            records.check_plan(new.out, plan(new))

    def test_own_reads_were_changed(self, tmp_path: Path) -> None:
        run = Run(tmp_path)
        (run.folder("03") / "barcode01").mkdir(parents=True)
        run.write("03", "barcode01")
        run.do("04", "05")
        rest = plan(run, *ALL[3:])
        records.check_plan(run.out, rest)
        (run.folder("03") / f"{SAMPLES[0]}.fastq").write_text(READS * 3)
        with pytest.raises(RecordError, match="not made from the present .*RPI_1.fastq"):
            records.check_plan(run.out, rest)

    def test_other_settings_under_the_right_name(self, run: Run) -> None:
        path = Path(records.record_path(run.out, "05", SAMPLES[0], plan(run)))
        record = json.loads(path.read_text())
        record["chain"]["02"]["error_rate"] = "0.1"
        path.write_text(json.dumps(record))
        with pytest.raises(RecordError, match="step 2 with error_rate"):
            records.check_plan(run.out, plan(run))

    def test_a_job_looks_only_at_its_own_sample(
        self, run: Run, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        run.settings["05"]["consensus_rounds"] = 3
        monkeypatch.setenv(records.ONLY, SAMPLES[2])
        for step in ("05", "06", "07", "08"):
            assert run.do(step)[step] == [SAMPLES[2]]
        monkeypatch.setenv(records.ONLY, "all")
        with pytest.raises(RecordError, match="is not of the run of the others"):
            run.begin("09")


class TestALateStart:
    """check_run and check_said: what the launcher looks at before the first step of a call."""

    @pytest.mark.parametrize("where", ["03_demux/barcode01", "05_consensus/{s}"])
    def test_a_file_that_the_step_did_not_write(self, run: Run, where: str) -> None:
        name = "consensus_mine.fa" if where[1] == "5" else "barcode01_mine.fastq"
        extra = run.out / where.replace("{s}", SAMPLES[0]) / name
        extra.write_text(READS)
        for step in ("06", "10"):
            with pytest.raises(RecordError, match=f"{name} was not written by step .*Take it away"):
                run.begin(step)
        with pytest.raises(RecordError, match="Take it away"):
            records.check_plan(run.out, plan(run))

    def test_a_file_that_this_start_does_not_read(self, run: Run) -> None:
        (run.folder("03") / "barcode01/barcode01_RPI_9.fastq").write_text(READS)
        with pytest.raises(RecordError, match="RPI_9.fastq was changed after step 3 had"):
            run.begin("10")
        shutil.rmtree(run.folder("03"))
        assert nothing(run.do("10"))

    def test_reads_without_a_record_were_replaced(self, run: Run) -> None:
        """Step 10 does not read them, but what it reads was not made from them."""
        for step in ("01", "02", "03"):
            shutil.rmtree(run.out / records.NAME / STEPS[step].folder)
        shutil.rmtree(run.folder("01"))
        shutil.rmtree(run.folder("02"))
        assert nothing(run.do("10"))
        (run.folder("03") / "barcode02/barcode02_RPI_1.fastq").write_text(READS.swapcase())
        with pytest.raises(RecordError, match="was not made from the present 03_.*again at step 4"):
            run.begin("10")
        for check in (lambda: run.begin("04"), lambda: records.check_plan(run.out, plan(run))):
            with pytest.raises(RecordError, match="was made from other reads or results.*a fresh"):
                check()

    def test_two_origins(self, run: Run) -> None:
        """Raw reads of one sample, consensus sequences from elsewhere for the other."""
        path = next((run.out / records.NAME / "06_extract").rglob("barcode01_RPI_2.*.json"))
        record = json.loads(path.read_text())
        assert record["chain"]["barcode01 from"] == "raw"
        for name in ("01", "02", "03", "04", "05", "barcode01 from raw for 01"):
            del record["chain"][name]
        path.write_text(json.dumps(record | {"chain": record["chain"] | {"barcode01 from": "05"}}))
        for step in ("07", "12"):
            with pytest.raises(RecordError, match="other reads or results for barcode01"):
                run.begin(step)

    @pytest.mark.parametrize(("said", "message"), [
        ({"consensus_rounds": "3"}, "results of step 5 with consensus_rounds.*again at step 5"),
        ({"ref": "other.fa"}, "results of step 7 with another reference"),
        ({"rpi_fasta": "other.fa"}, "results of step 3 with another rpi_fasta"),
        ({"consensus_rounds": "", "ref": "ref.fa", "clip_thresh": "7", "umi_len": ""}, ""),
        ({"ref": "", "rpi_fasta": ""}, ""),
    ])
    def test_settings_of_the_steps_before(
        self, run: Run, monkeypatch: pytest.MonkeyPatch, said: dict[str, str], message: str
    ) -> None:
        monkeypatch.chdir(run.root)
        Path("other.fa").write_text(">y\nAC\n")
        if not message:
            records.check_said({"07": run.folder("07")}, said)
            return
        with pytest.raises(RecordError, match=message):
            records.check_said({"07": run.folder("07")}, said)

    def test_a_file_that_was_moved_away(
        self, run: Run, capsys: pytest.CaptureFixture[str]
    ) -> None:
        records.check_said({"07": run.folder("07")}, {"rpi_fasta": str(run.root / "gone.fa")})
        assert "NOTE: rpi_fasta is not compared" in capsys.readouterr().err

    def test_the_input_dir_of_the_config_file(self, run: Run) -> None:
        source, other = {"07": run.folder("07")}, Run(run.root / "x")
        records.check_said(source, {"input_dir": str(run.raw)})
        records.check_said(source, {"input_dir": str(run.folder("07"))})
        records.check_said(source, {"input_dir": str(other.root / "none")})
        (other.raw / "barcode01/a.fastq.gz").write_text("other")
        with pytest.raises(RecordError, match="raw reads of barcode01 in .* are not those of"):
            records.check_said(source, {"input_dir": str(other.raw)})
        other.do(*ALL)
        with pytest.raises(RecordError, match="Say with --input where to start from"):
            records.check_said(source, {"input_dir": str(other.out)})
        records.check_said(source, {"input_dir": str(other.out), "input": "x"})

    def test_words_of_the_command_line(self) -> None:
        line = "--start-at 9 --ref r.fa --method umic-seq --low-reads --no-target-fwd --var v"
        assert records.flags(line.split()) == {
            "start_at": "9", "ref": "r.fa", "umi_method": "umic-seq", "low_reads": "1",
            "no_target_fwd": "1", "target_fwd": "", "variants": "v",
        }


class TestCode:
    def test_every_imported_module_is_listed(self) -> None:
        """A module that a step imports decides what it writes."""
        for step, spec in STEPS.items():
            for name in spec.code:
                assert (ROOT / name).is_file(), name
                tree = ast.parse((ROOT / name).read_text()) if name.startswith("src/") else None
                for node in ast.walk(tree) if tree else ():
                    if not isinstance(node, ast.ImportFrom) or not node.module:
                        continue
                    package, _, module = node.module.partition(".")
                    if package == "l3rseq":
                        used = {module} if module else {a.name for a in node.names}
                        listed = {Path(n).stem for n in spec.code}
                        assert used - {"records", "config"} <= listed, (step, name, used)

    def test_comments_do_not_change_the_identity(self, tmp_path: Path) -> None:
        texts = ("x = 1\n", "# a comment\n\nx = 1  \n", "x = 2\n")
        for name, text in zip("abc", texts, strict=True):
            (tmp_path / name).write_text(text)
        a, b, c = (records._code_text(tmp_path / name) for name in "abc")
        assert a == b != c


class TestReplacing:
    def test_a_file_with_two_names(self, tmp_path: Path) -> None:
        """The file of another run, in a copy made with ``cp -al``."""
        (tmp_path / "other").write_text("kept")
        for name in ("table.tsv", "table.tsv.tmp"):
            os.link(tmp_path / "other", tmp_path / name)
        with records.replacing(tmp_path / "table.tsv") as out:
            out.write("new\n")
        assert (tmp_path / "table.tsv").read_text() == "new\n"
        assert (tmp_path / "other").read_text() == "kept"
        assert len(list(tmp_path.iterdir())) == 3

    def test_nothing_is_left_after_an_error(self, tmp_path: Path) -> None:
        (tmp_path / "table.tsv").write_text("old")
        with pytest.raises(ValueError), records.replacing(tmp_path / "table.tsv") as out:
            out.write("half")
            raise ValueError
        assert [(p.name, p.read_text()) for p in tmp_path.iterdir()] == [("table.tsv", "old")]


class TestNames:
    @pytest.mark.parametrize(("stem", "without"), [
        ("barcode01_unclassified", True), ("unclassified", True),
        ("barcode01_unclassified_ambiguous", True), ("barcode01_my_unclassified", False),
        ("barcode01_RPI_unclassified_X", False), ("barcode01_RPI_1", False),
    ])
    def test_reads_without_an_rpi(self, stem: str, without: bool) -> None:
        assert records.unassigned("barcode01", stem) is without

    def test_folders_that_are_no_samples(self, tmp_path: Path) -> None:
        for name in ("bc/b", "bc/a", "bc/.ipynb_checkpoints", ".ipynb_checkpoints/x", "ab/c"):
            (tmp_path / "07_map" / name).mkdir(parents=True)
        (tmp_path / "07_map/bc/file").touch()
        assert records.units_in("07", tmp_path / "07_map") == ["ab/c", "bc/a", "bc/b"]
        assert records.units_in("07", tmp_path / "none") == []

    def test_tables_of_the_samples_and_of_the_user(self, run: Run) -> None:
        for name in ("all_samples.csv", "barcode01_barcode01_RPI_1_filtered.csv"):
            (run.folder("10") / name).write_text("mine")
        assert records.units_in("10", run.folder("10")) == SAMPLES
        assert nothing(run.do("10"))

    def test_a_space_in_the_output_path(self, tmp_path: Path) -> None:
        run = Run(tmp_path, "my run")
        run.do("01", "02", "03")
        with pytest.raises(RecordError, match="must not have a space in its path"):
            run.begin("04")

    def test_a_file_system_without_locks(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        def no_locks(handle: int, how: int) -> None:
            raise OSError("not supported")

        monkeypatch.setattr(records.fcntl, "flock", no_locks)
        assert records.lock(tmp_path) is None

    def test_panel_of_a_barcode(self, tmp_path: Path) -> None:
        for name in ("p_B01.fasta", "p_B02.fasta"):
            (tmp_path / name).write_text(">x\nAC\n")
        first = str(tmp_path / "p_B01.fasta")
        assert records.panel(first, "barcode02") == str(tmp_path / "p_B02.fasta")
        with pytest.raises(RecordError, match="Cannot select barcode-specific RPI file"):
            records.panel(first, "library_2")
        assert records.panel("all.fasta", "barcode02") == "all.fasta"
        with pytest.raises(RecordError, match="Missing RPI panel"):
            records.panel(first, "barcode03")
        settings = dict.fromkeys(STEPS["03"].settings, "") | {"rpi_fasta": first}
        before = records.entry("03", settings)
        (tmp_path / "p_B02.fasta").write_text(">x\nAG\n")
        assert records.entry("03", settings) != before

    def test_a_record_that_another_job_replaces(
        self, run: Run, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Jobs of Snakemake work side by side: the record of another sample can go at any time."""
        store = run.out / records.NAME / "05_consensus"
        path = next(store.rglob("barcode01_RPI_2.*.json"))
        read_text = Path.read_text

        def gone_after_the_listing(self: Path) -> str:
            if self == path:
                path.unlink(missing_ok=True)
            return read_text(self)

        monkeypatch.setattr(Path, "read_text", gone_after_the_listing)
        monkeypatch.setenv(records.ONLY, "barcode01/barcode01_RPI_1")
        run.settings["05"]["consensus_rounds"] = "9"
        assert run.begin("05") == ["barcode01/barcode01_RPI_1"]
        assert not path.exists()

    def test_a_damaged_record(self, run: Run) -> None:
        path = next((run.out / records.NAME / "05_consensus").rglob("*.json"))
        record = json.loads(path.read_text())
        for text in (path.read_text()[:50], json.dumps(record | {"format": 0})):
            path.write_text(text)
            with pytest.raises(RecordError, match="cannot be read, or another version"):
                run.begin("06")
