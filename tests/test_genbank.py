"""Tests for the GenBank reader and the reference lookup."""

from __future__ import annotations

import pytest
from helpers import genbank_text, random_sequence, write_fasta_file

from flye_trim import genbank, references


def test_location_spans_are_zero_based_half_open():
    assert genbank.location_spans("1410..5510", 6000) == [(1409, 5510)]
    assert genbank.location_spans("complement(32..280)", 6000) == [(31, 280)]
    assert genbank.location_spans("<1..>100", 6000) == [(0, 100)]
    assert genbank.location_spans("77", 6000) == [(76, 77)]


def test_a_join_gives_every_piece_and_a_wrapped_feature_two():
    assert genbank.location_spans("join(10..20,40..50)", 100) == [(9, 20), (39, 50)]
    assert genbank.location_spans("join(4900..5000,1..120)", 5000) == [(0, 120), (4899, 5000)]
    assert genbank.location_spans("complement(join(1..10,20..30))", 100) == [(0, 10), (19, 30)]


def test_remote_and_between_base_locations_are_ignored():
    assert genbank.location_spans("J00194.1:100..202", 5000) == []
    assert genbank.location_spans("12^13", 5000) == []


def test_a_range_is_clipped_to_the_sequence():
    assert genbank.location_spans("90..200", 100) == [(89, 100)]


def test_the_record_is_read():
    sequence = random_sequence(500, seed=1)
    text = genbank_text(
        sequence,
        [("CDS", "101..400", "Example-CDS"), ("promoter", "complement(10..90)", "U6 promoter")],
    )
    record = genbank.parse(text)
    assert record.sequence == sequence
    assert record.circular is True
    assert [(f.type, f.name, f.segments) for f in record.features] == [
        ("CDS", "Example-CDS", ((100, 400),)),
        ("promoter", "U6 promoter", ((9, 90),)),
    ]


def test_a_linear_record_is_not_circular():
    record = genbank.parse(genbank_text(random_sequence(200, seed=2), [], circular=False))
    assert record.circular is False


def test_a_multi_line_location_and_qualifier_are_joined():
    text = (
        "LOCUS       T 100 bp DNA circular SYN 01-JAN-2026\n"
        "FEATURES             Location/Qualifiers\n"
        "     CDS             join(1..10,\n"
        "                     20..30)\n"
        '                     /note="first line\n'
        '                     second line"\n'
        '                     /gene="abc"\n'
        "ORIGIN\n"
        f"        1 {'a' * 100}\n"
        "//\n"
    )
    (feature,) = genbank.parse(text).features
    assert feature.segments == ((0, 10), (19, 30))
    assert feature.name == "abc"  # gene is preferred to note


def test_a_file_without_a_sequence_is_refused():
    with pytest.raises(genbank.GenBankError):
        genbank.parse("LOCUS       T 0 bp DNA circular SYN 01-JAN-2026\n//\n")
    with pytest.raises(genbank.GenBankError):
        genbank.parse("not genbank")


def test_find_reference_uses_the_sample_name_as_a_prefix(tmp_path):
    (tmp_path / "P01-1.plasmid.fasta").write_text(">a\nACGT\n")
    (tmp_path / "P01-18.other.gb").write_text("x")
    assert references.find_reference(tmp_path, "P01-1").name == "P01-1.plasmid.fasta"
    assert references.find_reference(tmp_path, "P01-18").name == "P01-18.other.gb"


def test_find_reference_refuses_nothing_and_ambiguity(tmp_path):
    (tmp_path / "P02-1.a.fasta").write_text(">a\nACGT\n")
    (tmp_path / "P02-1.b.gb").write_text("x")
    (tmp_path / "P03-1.notes.txt").write_text("x")
    with pytest.raises(references.ReferenceFileError, match="more than one"):
        references.find_reference(tmp_path, "P02-1")
    with pytest.raises(references.ReferenceFileError, match="no FASTA or GenBank"):
        references.find_reference(tmp_path, "P03-1")


def test_load_reference_reads_both_kinds(tmp_path):
    sequence = random_sequence(300, seed=3)
    write_fasta_file(tmp_path / "S1.fasta", "s1", sequence)
    (tmp_path / "S2.gb").write_text(genbank_text(sequence, [("CDS", "1..90", "x")]))
    plain = references.load_reference(tmp_path / "S1.fasta")
    annotated = references.load_reference(tmp_path / "S2.gb")
    assert plain.sequence == annotated.sequence == sequence
    assert plain.has_annotation is False and annotated.has_annotation is True
    assert len(annotated.features) == 1


def test_a_fasta_reference_with_two_sequences_is_refused(tmp_path):
    (tmp_path / "S3.fasta").write_text(">a\nACGT\n>b\nACGT\n")
    with pytest.raises(references.ReferenceFileError, match="2 sequences"):
        references.load_reference(tmp_path / "S3.fasta")
