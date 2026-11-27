"""Tests for mapping alignment differences onto annotated features."""

from __future__ import annotations

from helpers import mutate, random_sequence, revcomp, rotate

from flye_trim import aligner, features
from flye_trim.features import Feature


def make(name: str, kind: str, *segments: tuple[int, int]) -> Feature:
    return Feature(name, kind, tuple(segments))


def diffs_for(reference: str, query: str):
    alignment = aligner.align(reference, query, circular=True)
    return aligner.differences(reference, alignment)


def test_the_label_lists_every_piece_in_one_based_coordinates():
    assert make("x", "CDS", (1409, 5510)).label() == "CDS x (1410-5510)"
    assert make("y", "CDS", (0, 120), (4899, 5000)).label() == "CDS y (1-120,4900-5000)"


def test_only_the_watched_types_are_kept():
    items = [
        make("a", "CDS", (0, 5)),
        make("b", "promoter", (6, 9)),
        make("c", "rep_origin", (9, 12)),
    ]
    assert [f.name for f in features.watched(items)] == ["a", "b"]
    assert [f.name for f in features.watched(items, ("REP_ORIGIN",))] == ["c"]
    assert features.watched(items, ()) == []


def test_parse_types():
    assert features.parse_types("CDS, promoter,,") == ("CDS", "promoter")


def test_mismatches_are_reported_in_reference_coordinates():
    reference = random_sequence(2000, seed=11)
    query = mutate(reference, 1500)
    (change,) = features.changes([make("g", "CDS", (1000, 1800))], diffs_for(reference, query))
    assert change.mismatched == 1
    assert change.positions == [("mismatch", 1501, 1)]


def test_differences_survive_rotation_and_the_reverse_strand():
    reference = random_sequence(3000, seed=12)
    query = revcomp(rotate(mutate(reference, 2200), 1234))
    (change,) = features.changes([make("g", "CDS", (2000, 2500))], diffs_for(reference, query))
    assert change.positions == [("mismatch", 2201, 1)]


def test_a_difference_outside_every_feature_is_silent():
    reference = random_sequence(2000, seed=13)
    query = mutate(reference, 100)
    assert features.changes([make("g", "CDS", (1000, 1800))], diffs_for(reference, query)) == []


def test_an_insertion_inside_a_feature_counts_and_one_at_its_edge_does_not():
    reference = random_sequence(2000, seed=14)
    inside = reference[:1500] + "ACGTACGTAC" + reference[1500:]
    at_edge = reference[:1000] + "ACGTACGTAC" + reference[1000:]
    feature = make("g", "CDS", (1000, 1800))
    (change,) = features.changes([feature], diffs_for(reference, inside))
    assert change.inserted == 10
    assert features.changes([feature], diffs_for(reference, at_edge)) == []


def test_a_deletion_can_hit_two_features():
    reference = random_sequence(3000, seed=15)
    query = reference[:900] + reference[1100:]
    hits = features.changes(
        [make("a", "promoter", (800, 1000)), make("b", "CDS", (1000, 1300))],
        diffs_for(reference, query),
    )
    assert [hit.feature.name for hit in hits] == ["a", "b"]
    # a gap can slide by a base within a repeat, so the split is only about even
    assert sum(hit.deleted for hit in hits) == 200
    assert all(95 <= hit.deleted <= 105 for hit in hits)


def test_a_feature_across_the_origin_is_checked_on_both_sides():
    reference = random_sequence(2000, seed=16)
    wrapped = make("w", "CDS", (0, 100), (1900, 2000))
    for position in (50, 1950):
        (change,) = features.changes([wrapped], diffs_for(reference, mutate(reference, position)))
        assert change.mismatched == 1


def test_the_summary_caps_the_list_of_positions():
    reference = random_sequence(4000, seed=17)
    query = reference
    for position in range(500, 3500, 300):
        query = mutate(query, position)
    (change,) = features.changes([make("g", "CDS", (0, 4000))], diffs_for(reference, query))
    summary = change.summary()
    assert "10 mismatches" in summary
    assert ", +4 more" in summary
