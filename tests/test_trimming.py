"""Tests for putting an aligned assembly into the reference's frame."""

from __future__ import annotations

import pytest
from helpers import mutate, random_sequence, revcomp, rotate

from flye_trim import aligner, trimming


@pytest.mark.parametrize("offset", [0, 1, 777, 2999])
@pytest.mark.parametrize("flip", [False, True])
def test_a_rotated_and_flipped_copy_comes_back_to_the_reference(offset, flip):
    reference = random_sequence(3000, seed=21)
    query = rotate(reference, offset)
    if flip:
        query = revcomp(query)
    alignment = aligner.align(reference, query, circular=True)
    assert trimming.in_reference_frame(alignment, len(reference)) == reference


def test_a_substitution_stays_where_it_was():
    reference = random_sequence(3000, seed=22)
    changed = mutate(reference, 2000)
    alignment = aligner.align(reference, revcomp(rotate(changed, 1200)), circular=True)
    assert trimming.in_reference_frame(alignment, len(reference)) == changed


def test_an_insertion_and_a_deletion_keep_the_frame():
    reference = random_sequence(4000, seed=23)
    edited = reference[:1500] + "ACGTACGTACGT" + reference[1500:3000] + reference[3040:]
    alignment = aligner.align(reference, rotate(edited, 2500), circular=True)
    assert trimming.in_reference_frame(alignment, len(reference)) == edited


def test_the_first_base_missing_from_the_assembly_is_handled():
    reference = random_sequence(3000, seed=24)
    missing_first = reference[30:]
    alignment = aligner.align(reference, rotate(missing_first, 900), circular=True)
    framed = trimming.in_reference_frame(alignment, len(reference))
    assert sorted(framed) == sorted(missing_first)  # nothing lost, only rotated
    assert framed.startswith(reference[30:60])
