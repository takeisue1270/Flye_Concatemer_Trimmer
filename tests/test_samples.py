"""Tests for the CSV sample table and the FASTA helpers."""

from __future__ import annotations

import pytest

from flye_trim import fasta, samples


def write(tmp_path, text, name="samples.csv", encoding="utf-8"):
    path = tmp_path / name
    path.write_text(text, encoding=encoding)
    return str(path)


def test_rows_are_read(tmp_path):
    rows = samples.load_csv(write(tmp_path, "sample,barcode\nP001-01,1\nP001-01,2\nP002-01,3\n"))
    assert [(row.sample, row.barcode) for row in rows] == [
        ("P001-01", 1),
        ("P001-01", 2),
        ("P002-01", 3),
    ]


def test_bom_case_and_blank_lines_are_tolerated(tmp_path):
    path = write(tmp_path, "﻿Sample,BARCODE\n\nP001-01,1\n,\n")
    assert [(r.sample, r.barcode) for r in samples.load_csv(path)] == [("P001-01", 1)]


def test_a_run_column_filters_rows(tmp_path):
    path = write(tmp_path, "run,sample,barcode\nRUN1,A1,1\nRUN2,B1,1\n")
    assert [r.sample for r in samples.load_csv(path, "run2")] == ["B1"]
    assert len(samples.load_csv(path)) == 2


def test_an_unknown_run_names_the_ones_that_exist(tmp_path):
    path = write(tmp_path, "run,sample,barcode\nRUN1,A1,1\n")
    with pytest.raises(samples.SamplesError, match="RUN1"):
        samples.load_csv(path, "RUN9")


def test_a_blank_sample_or_barcode_stops_with_the_line(tmp_path):
    with pytest.raises(samples.SamplesError, match="line 3"):
        samples.load_csv(write(tmp_path, "sample,barcode\nA1,1\n,2\n"))
    with pytest.raises(samples.SamplesError, match="line 2"):
        samples.load_csv(write(tmp_path, "sample,barcode\nA1,x\n"))


def test_missing_columns_and_empty_files_are_refused(tmp_path):
    with pytest.raises(samples.SamplesError, match="barcode"):
        samples.load_csv(write(tmp_path, "sample,well\nA1,3\n"))
    with pytest.raises(samples.SamplesError, match="no sample rows"):
        samples.load_csv(write(tmp_path, "sample,barcode\n"))


@pytest.mark.parametrize("name", ["../x", "a/b", "a b", ".hidden", "a:b"])
def test_a_sample_name_that_cannot_be_a_file_name_is_refused(tmp_path, name):
    with pytest.raises(samples.SamplesError, match="file name"):
        samples.load_csv(write(tmp_path, f'sample,barcode\n"{name}",1\n'))


def test_assembly_names_accept_both_spellings_and_prefer_the_plain_one(tmp_path):
    for name in (
        "assembly.ebarcode01.fasta",
        "assembly.barcode01.fasta",
        "assembly.ebarcode02.fasta",
    ):
        (tmp_path / name).write_text(">c\nACGT\n")
    found = fasta.assemblies_by_barcode(tmp_path)
    assert found[1].name == "assembly.barcode01.fasta"
    assert found[2].name == "assembly.ebarcode02.fasta"


def test_write_fasta_wraps_and_round_trips(tmp_path):
    sequence = "ACGT" * 50
    fasta.write_fasta(tmp_path / "o.fasta", "name desc", sequence)
    lines = (tmp_path / "o.fasta").read_text().splitlines()
    assert lines[0] == ">name desc"
    assert max(len(line) for line in lines[1:]) == 70
    assert fasta.read_fasta(tmp_path / "o.fasta")[0].sequence == sequence
    assert not list(tmp_path.glob("*.tmp"))
