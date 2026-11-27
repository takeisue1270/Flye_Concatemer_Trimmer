"""End-to-end tests of trim_concatemers.py on synthetic data."""

from __future__ import annotations

import csv

import pytest
from helpers import genbank_text, mutate, random_sequence, revcomp, rotate, write_fasta_file

import trim_concatemers
from flye_trim import fasta

REFERENCE = random_sequence(3000, seed=31)
FEATURES = [("CDS", "1000..1800", "Example-CDS"), ("promoter", "100..300", "Example promoter")]


@pytest.fixture
def workspace(tmp_path):
    (tmp_path / "flye_results").mkdir()
    (tmp_path / "references").mkdir()
    (tmp_path / "references" / "S1.example.gb").write_text(genbank_text(REFERENCE, FEATURES))
    (tmp_path / "samples.csv").write_text("sample,barcode\nS1,1\nS1,2\n")
    return tmp_path


def assembly(workspace, barcode: int, sequence: str) -> None:
    write_fasta_file(
        workspace / "flye_results" / f"assembly.barcode{barcode:02d}.fasta", "contig_1", sequence
    )


def run(workspace, *extra) -> int:
    return trim_concatemers.main(
        [
            "--samples", str(workspace / "samples.csv"),
            "--flye-dir", str(workspace / "flye_results"),
            "--reference-dir", str(workspace / "references"),
            "--out-dir", str(workspace / "trimmed"),
            *extra,
        ]
    )  # fmt: skip


def output(workspace, name: str) -> str:
    return fasta.read_fasta(workspace / "trimmed" / name)[0].sequence


def report_rows(workspace):
    with (workspace / "trimmed" / "trim_report.csv").open(encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def test_a_two_turn_contig_is_trimmed_to_one_copy_in_the_reference_frame(workspace, capsys):
    one_turn = revcomp(rotate(REFERENCE, 1234))
    assembly(workspace, 1, one_turn + one_turn)
    assembly(workspace, 2, REFERENCE)
    assert run(workspace) == 0
    assert output(workspace, "S1.barcode01.fasta") == REFERENCE
    rows = {row["barcode"]: row for row in report_rows(workspace)}
    assert rows["1"]["status"] == "trimmed"
    assert float(rows["1"]["copies"]) == pytest.approx(2.0)
    assert rows["1"]["strand"] == "-"
    assert rows["1"]["output_length"] == "3000"
    assert rows["2"]["status"] == "single"
    assert "Flye concatemer" in rows["1"]["detail"]


def test_the_difference_is_kept_and_called_out_in_a_feature(workspace, capsys):
    changed = mutate(REFERENCE, 1500)
    assembly(workspace, 1, rotate(changed, 500) * 2)
    assembly(workspace, 2, REFERENCE)
    run(workspace)
    assert output(workspace, "S1.barcode01.fasta") == changed
    shown = capsys.readouterr().out
    assert "[!] differs inside 1 annotated feature: CDS Example-CDS (1000-1800)" in shown
    assert "at 1501" in shown
    rows = {row["barcode"]: row for row in report_rows(workspace)}
    assert rows["1"]["feature_changes"] == "1"
    assert rows["2"]["feature_changes"] == "0"


def test_a_difference_in_the_backbone_is_not_flagged(workspace, capsys):
    assembly(workspace, 1, mutate(REFERENCE, 2500) * 2)
    assembly(workspace, 2, REFERENCE)
    run(workspace)
    assert "[!]" not in capsys.readouterr().out


def test_as_assembled_keeps_the_contigs_own_frame(workspace):
    one_turn = revcomp(rotate(REFERENCE, 1234))
    assembly(workspace, 1, one_turn + one_turn)
    assembly(workspace, 2, REFERENCE)
    run(workspace, "--as-assembled")
    assert output(workspace, "S1.barcode01.fasta") == one_turn


def test_a_dry_run_writes_nothing(workspace, capsys):
    assembly(workspace, 1, REFERENCE * 2)
    assembly(workspace, 2, REFERENCE)
    assert run(workspace, "--dry-run") == 0
    assert not (workspace / "trimmed").exists()
    assert "dry run: no file was written" in capsys.readouterr().out


def test_an_existing_output_is_skipped_until_overwrite(workspace):
    assembly(workspace, 1, REFERENCE * 2)
    assembly(workspace, 2, REFERENCE)
    run(workspace)
    target = workspace / "trimmed" / "S1.barcode01.fasta"
    target.write_text(">old\nACGT\n")
    run(workspace)
    assert target.read_text().startswith(">old")
    assert {row["status"] for row in report_rows(workspace)} == {"skipped"}
    run(workspace, "--overwrite")
    assert output(workspace, "S1.barcode01.fasta") == REFERENCE


def test_a_missing_assembly_or_reference_is_reported_with_exit_code_1(workspace, capsys):
    assembly(workspace, 1, REFERENCE)
    (workspace / "samples.csv").write_text("sample,barcode\nS1,1\nS1,2\nS9,1\n")
    assert run(workspace) == 1
    rows = {(row["sample"], row["barcode"]): row["status"] for row in report_rows(workspace)}
    assert rows[("S1", "2")] == "no-assembly"
    assert rows[("S9", "1")] == "no-reference"


def test_a_fasta_reference_works_and_says_features_cannot_be_checked(workspace, capsys):
    (workspace / "references" / "S1.example.gb").unlink()
    write_fasta_file(workspace / "references" / "S1.example.fasta", "S1", REFERENCE)
    assembly(workspace, 1, mutate(REFERENCE, 1500) * 2)
    assembly(workspace, 2, REFERENCE)
    assert run(workspace) == 0
    shown = capsys.readouterr().out
    assert "is not a GenBank file" in shown
    assert "[!]" not in shown


def test_a_reference_without_the_watched_types_is_flagged(workspace, capsys):
    (workspace / "references" / "S1.example.gb").write_text(
        genbank_text(REFERENCE, [("rep_origin", "1..100", "ori")])
    )
    assembly(workspace, 1, REFERENCE)
    assembly(workspace, 2, REFERENCE)
    run(workspace)
    assert "has no CDS/promoter feature" in capsys.readouterr().out


def test_the_feature_check_can_be_turned_off_or_widened(workspace, capsys):
    changed = mutate(REFERENCE, 1500)
    assembly(workspace, 1, changed)
    assembly(workspace, 2, REFERENCE)
    run(workspace, "--no-feature-check")
    assert "[!]" not in capsys.readouterr().out
    run(workspace, "--overwrite", "--feature-types", "promoter")
    assert "[!]" not in capsys.readouterr().out


def test_a_table_that_is_shifted_gets_a_hint_and_is_not_applied(workspace, capsys):
    assembly(workspace, 5, REFERENCE)
    assembly(workspace, 6, REFERENCE)
    assert run(workspace) == 0
    assert "--barcode-offset 4" in capsys.readouterr().out
    assert {row["status"] for row in report_rows(workspace)} == {"no-assembly"}
    run(workspace, "--barcode-offset", "4")
    assert output(workspace, "S1.barcode05.fasta") == REFERENCE


def test_a_sample_listed_twice_is_an_error_not_an_overwrite(workspace):
    (workspace / "samples.csv").write_text("sample,barcode\nS1,1\nS1,1\n")
    assembly(workspace, 1, REFERENCE)
    assert run(workspace) == 1
    statuses = sorted(row["status"] for row in report_rows(workspace))
    assert statuses == ["error", "single"]


def test_the_longest_contig_is_used_unless_all_are_asked_for(workspace):
    (workspace / "flye_results" / "assembly.barcode01.fasta").write_text(
        f">small\n{REFERENCE[:400]}\n>big\n{REFERENCE}\n"
    )
    assembly(workspace, 2, REFERENCE)
    run(workspace)
    assert (workspace / "trimmed" / "S1.barcode01.fasta").exists()
    assert not list((workspace / "trimmed").glob("S1.barcode01.*.fasta"))
    run(workspace, "--overwrite", "--all-contigs")
    assert (workspace / "trimmed" / "S1.barcode01.big.fasta").exists()


def test_min_identity_refuses_a_poor_alignment(workspace):
    assembly(workspace, 1, random_sequence(3000, seed=99))
    assembly(workspace, 2, REFERENCE)
    run(workspace, "--min-identity", "0.9")
    rows = {row["barcode"]: row["status"] for row in report_rows(workspace)}
    assert rows["1"] == "rejected"
    assert not (workspace / "trimmed" / "S1.barcode01.fasta").exists()


def test_required_arguments_are_enforced(workspace):
    with pytest.raises(SystemExit):
        trim_concatemers.main(["--samples", str(workspace / "samples.csv")])


def test_a_bad_table_stops_with_a_message(workspace):
    (workspace / "samples.csv").write_text("sample,barcode\nS1,\n")
    assembly(workspace, 1, REFERENCE)
    with pytest.raises(SystemExit, match="line 2"):
        run(workspace)
