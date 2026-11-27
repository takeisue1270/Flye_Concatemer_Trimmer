"""Tests for the circular global aligner."""

from __future__ import annotations

import random

import pytest

from flye_trim import aligner


def random_sequence(length: int, seed: int = 0) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def rotate(sequence: str, offset: int) -> str:
    return sequence[offset:] + sequence[:offset]


def spans(alignment, reference: str) -> tuple[int, int]:
    reference_span = sum(n for n, op in alignment.cigar if op in "MDN=X")
    query_span = sum(n for n, op in alignment.cigar if op in "MIS=X")
    return reference_span, query_span


def test_identical_sequence():
    reference = random_sequence(3000, seed=1)
    alignment = aligner.align(reference, reference, circular=True)
    assert alignment.reverse is False
    assert alignment.ref_start == 0
    assert alignment.cigar == [(3000, "M")]
    assert alignment.identity == 1.0


def test_rotated_query_recovers_the_offset():
    reference = random_sequence(4000, seed=2)
    alignment = aligner.align(reference, rotate(reference, 1234), circular=True)
    assert alignment.reverse is False
    assert alignment.ref_start == 1234
    assert alignment.cigar == [(4000, "M")]


def test_reverse_complement_query():
    reference = random_sequence(4000, seed=3)
    query = aligner.reverse_complement(rotate(reference, 777))
    alignment = aligner.align(reference, query, circular=True)
    assert alignment.reverse is True
    assert alignment.ref_start == 777
    assert alignment.cigar == [(4000, "M")]
    assert alignment.oriented_query == rotate(reference, 777)


def test_consumes_the_whole_reference_and_query():
    reference = random_sequence(5000, seed=4)
    query = rotate(reference, 2500)
    query = query[:1000] + "ACGTACGTAC" + query[1000:3000] + query[3050:]
    alignment = aligner.align(reference, query, circular=True)
    reference_span, query_span = spans(alignment, reference)
    assert reference_span == len(reference)
    assert query_span == len(query)


def test_insertion_and_deletion_are_found():
    reference = random_sequence(4000, seed=5)
    query = reference[:1500] + "GGGGGGGGGG" + reference[1500:2500] + reference[2520:]
    alignment = aligner.align(reference, query, circular=True)
    assert alignment.inserted == 10
    assert alignment.deleted == 20
    assert alignment.mismatches == 0
    assert alignment.identity > 0.99


def test_substitutions_are_counted():
    reference = random_sequence(3000, seed=6)
    query = list(reference)
    for position in (100, 900, 2500):
        query[position] = "A" if reference[position] != "A" else "C"
    alignment = aligner.align(reference, "".join(query), circular=True)
    assert alignment.cigar == [(3000, "M")]
    assert alignment.mismatches == 3


def test_linear_reference_is_not_rotated():
    reference = random_sequence(2000, seed=7)
    alignment = aligner.align(reference, rotate(reference, 500), circular=False)
    assert alignment.ref_start == 0
    reference_span, query_span = spans(alignment, reference)
    assert reference_span == len(reference)
    assert query_span == 2000


def test_empty_input_is_rejected():
    with pytest.raises(aligner.AlignmentError):
        aligner.align("", "ACGT")


def test_concatemer_detection():
    reference = random_sequence(6000, seed=8)
    doubled = reference + reference[:5800]
    assert aligner.detect_repeat_unit(doubled, 6000) == 6000


def test_concatemer_detection_ignores_a_single_copy():
    reference = random_sequence(6000, seed=9)
    assert aligner.detect_repeat_unit(reference, 6000) is None


def test_concatemer_detection_ignores_a_distant_period():
    reference = random_sequence(6000, seed=10)
    # The head of the contig only comes back at 8000, well outside the +-10%
    # window around the length of the map.
    query = reference + random_sequence(2000, seed=11) + reference[:500]
    assert aligner.detect_repeat_unit(query, 6000) is None


def test_concatemer_detection_ignores_an_unrelated_tail():
    reference = random_sequence(6000, seed=12)
    query = reference + random_sequence(3000, seed=13)
    assert aligner.detect_repeat_unit(query, 6000) is None


def test_short_overlap_is_trimmed():
    # Flye often leaves a few hundred bases of the start repeated at the end.
    reference = random_sequence(7447, seed=14)
    query = reference + reference[:613]
    assert aligner.detect_repeat_unit(query, 7447) == 7447


def test_overlap_survives_a_few_sequencing_errors():
    reference = random_sequence(7000, seed=15)
    tail = list(reference[:800])
    for position in (10, 300, 700):
        tail[position] = "A" if tail[position] != "A" else "C"
    query = reference + "".join(tail)
    assert aligner.detect_repeat_unit(query, 7000) == 7000


def test_trimmed_concatemer_aligns_cleanly():
    reference = random_sequence(5000, seed=11)
    doubled = reference + reference[:4800]
    unit = aligner.detect_repeat_unit(doubled, 5000)
    alignment = aligner.align(reference, doubled[:unit], circular=True)
    assert alignment.cigar == [(5000, "M")]


def test_concatemer_with_an_error_near_the_start_is_still_found():
    # An indel close to the head of the contig shifts the period seen by the
    # first probe but not the ones after it; the vote still carries.
    reference = random_sequence(8000, seed=16)
    second = reference[:40] + reference[41:] + reference[:3000]
    query = reference + second
    unit = aligner.detect_repeat_unit(query, 8000)
    assert unit is not None
    assert abs(unit - 8000) <= 2


def test_failed_assembly_slightly_longer_than_the_map_is_kept():
    # 1.2x the map but with no duplicated end: nothing to trim.
    reference = random_sequence(7000, seed=17)
    query = reference + random_sequence(1400, seed=18)
    assert aligner.detect_repeat_unit(query, 7000) is None
