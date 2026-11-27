"""Say which annotated features an alignment changes.

A feature is a list of spans in the reference's own coordinates (0-based,
half-open).  This module reports the differences of an alignment that fall
inside the feature types worth watching -- by default the coding sequences and
the promoters, where a single base matters.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .aligner import Difference

DEFAULT_WATCHED_TYPES = ("CDS", "promoter")

# How many individual positions a one-line summary names before it gives up.
MAX_POSITIONS = 6


@dataclass(frozen=True)
class Feature:
    """One annotated feature, as spans of the reference's own coordinates."""

    name: str
    type: str
    segments: tuple[tuple[int, int], ...]  # 0-based, half-open

    @property
    def start(self) -> int:
        return min(start for start, _ in self.segments)

    @property
    def end(self) -> int:
        return max(end for _, end in self.segments)

    def covers(self, position: int) -> bool:
        """Is this 0-based reference base inside the feature?"""
        return any(start <= position < end for start, end in self.segments)

    def contains_junction(self, position: int) -> bool:
        """Is this 0-based gap (before base ``position``) inside the feature?"""
        return any(start < position < end for start, end in self.segments)

    def label(self) -> str:
        """``CDS name (1410-5510)``; a split feature lists every piece."""
        spans = ",".join(f"{start + 1}-{end}" for start, end in sorted(self.segments))
        return f"{self.type} {self.name} ({spans})"


@dataclass
class FeatureChange:
    """What an alignment does to one feature."""

    feature: Feature
    mismatched: int = 0
    inserted: int = 0
    deleted: int = 0
    positions: list[tuple[str, int, int]] = field(default_factory=list)

    @property
    def total(self) -> int:
        return self.mismatched + self.inserted + self.deleted

    def counts(self) -> str:
        parts = []
        if self.mismatched:
            parts.append(
                f"{self.mismatched} mismatch" + ("es" if self.mismatched > 1 else "")
            )
        if self.deleted:
            parts.append(f"{self.deleted} bp missing")
        if self.inserted:
            parts.append(f"{self.inserted} bp inserted")
        return ", ".join(parts)

    def summary(self) -> str:
        shown = self.positions[:MAX_POSITIONS]
        where = ", ".join(str(position) for _kind, position, _length in shown)
        if len(self.positions) > len(shown):
            where += f", +{len(self.positions) - len(shown)} more"
        return f"{self.feature.label()}: {self.counts()}; at {where}"


def parse_types(value: str) -> tuple[str, ...]:
    """``"CDS,promoter"`` -> the types whose differences are called out."""
    return tuple(name.strip() for name in value.split(",") if name.strip())


def watched(features: list[Feature], types=DEFAULT_WATCHED_TYPES) -> list[Feature]:
    """The features whose type is one of ``types`` (case-insensitively)."""
    wanted = {name.strip().lower() for name in types if name.strip()}
    if not wanted:
        return []
    return [feature for feature in features if feature.type.lower() in wanted]


def changes(features: list[Feature], diffs: list[Difference]) -> list[FeatureChange]:
    """Which of ``features`` the differences touch, in reference order.

    A mismatch or a deletion is attributed to every feature covering the
    reference bases it replaces or removes, and only the bases inside the
    feature are counted.  An insertion sits *between* two
    reference bases, so it counts only when both of them are inside the same
    feature -- an insertion right at a feature's edge belongs to neither.
    """
    found: dict[int, FeatureChange] = {}
    for index, feature in enumerate(features):
        for diff in diffs:
            if diff.kind == "insertion":
                inside = feature.contains_junction(diff.ref_start)
            else:
                inside = any(
                    start < diff.ref_end and diff.ref_start < end
                    for start, end in feature.segments
                )
            if not inside:
                continue
            change = found.setdefault(index, FeatureChange(feature))
            if diff.kind == "insertion":
                change.inserted += diff.length
            else:
                inside_bases = sum(
                    max(0, min(end, diff.ref_end) - max(start, diff.ref_start))
                    for start, end in feature.segments
                )
                if diff.kind == "mismatch":
                    change.mismatched += inside_bases
                else:
                    change.deleted += inside_bases
            change.positions.append((diff.kind, diff.ref_start + 1, diff.length))
    for change in found.values():
        change.positions.sort(key=lambda item: item[1])
    return [found[index] for index in sorted(found)]
