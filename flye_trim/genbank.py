"""A small GenBank flat-file reader: the sequence, the topology and the features.

Only what the tool needs is read.  A location such as ``complement(join(1..10,
20..30))`` becomes spans of 0-based, half-open coordinates; the strand is not
kept, because a difference is a difference whichever strand the feature is on.
A feature that crosses the origin of a circular reference is written by
GenBank as ``join(4900..5000,1..120)`` and so arrives as two spans.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from .features import Feature

RANGE = re.compile(r"[<>]?(\d+)\.\.[<>]?(\d+)")
SINGLE = re.compile(r"(?<![\d.])[<>]?(\d+)(?![\d.])")
NAME_QUALIFIERS = ("label", "gene", "product", "standard_name", "note")


class GenBankError(ValueError):
    pass


@dataclass
class GenBankRecord:
    name: str
    sequence: str
    circular: bool
    features: list[Feature] = field(default_factory=list)


def location_spans(location: str, length: int) -> list[tuple[int, int]]:
    """``"join(1..10,20..30)"`` -> ``[(0, 10), (19, 30)]``; remote ones give ``[]``."""
    if ":" in location or "^" in location:
        return []  # another record's coordinates, or a site between two bases
    spans = [(int(first) - 1, int(last)) for first, last in RANGE.findall(location)]
    rest = RANGE.sub(" ", location)
    spans.extend((int(number) - 1, int(number)) for number in SINGLE.findall(rest))
    clipped = []
    for start, end in spans:
        end = min(end, length) if length else end
        if 0 <= start < end:
            clipped.append((start, end))
    return sorted(clipped)


def _feature_name(qualifiers: dict[str, str], kind: str) -> str:
    for key in NAME_QUALIFIERS:
        if qualifiers.get(key):
            return qualifiers[key].replace("\n", " ")
    return kind


def _read_features(lines: list[str], length: int) -> list[Feature]:
    features: list[Feature] = []
    kind = ""
    location = ""
    qualifiers: dict[str, str] = {}
    current_qualifier: str | None = None
    open_quote = False

    def close() -> None:
        if not kind:
            return
        spans = location_spans(location.replace(" ", ""), length)
        if spans:
            features.append(Feature(_feature_name(qualifiers, kind), kind, tuple(spans)))

    for line in lines:
        if not line.strip():
            continue
        if line[:5].strip() == "" and len(line) > 5 and line[5] != " ":
            close()
            kind = line[5:21].strip()
            location = line[21:].strip()
            qualifiers = {}
            current_qualifier = None
            open_quote = False
            continue
        body = line[21:].strip() if len(line) > 21 else line.strip()
        if open_quote and current_qualifier:
            qualifiers[current_qualifier] += "\n" + body
            if body.count('"') % 2 == 1:
                open_quote = False
            continue
        if body.startswith("/"):
            key, _, value = body[1:].partition("=")
            current_qualifier = key.strip()
            qualifiers[current_qualifier] = value.strip().strip('"')
            open_quote = value.count('"') % 2 == 1
            continue
        if kind and current_qualifier is None:
            location += body  # a location that wraps onto the next line
    close()
    return features


def parse(text: str, source: str = "GenBank file") -> GenBankRecord:
    """Read the first record of a GenBank flat file."""
    lines = text.splitlines()
    locus = next((line for line in lines if line.startswith("LOCUS")), None)
    if locus is None:
        raise GenBankError(f"{source} has no LOCUS line")
    fields = locus.split()
    name = fields[1] if len(fields) > 1 else "unnamed"
    circular = "circular" in locus.lower()

    feature_lines: list[str] = []
    sequence: list[str] = []
    section = ""
    for line in lines:
        if line.startswith("//"):
            break
        if line.startswith("FEATURES"):
            section = "features"
            continue
        if line.startswith("ORIGIN"):
            section = "origin"
            continue
        if line.startswith(("BASE COUNT", "CONTIG")):
            section = ""
            continue
        if section == "features":
            feature_lines.append(line)
        elif section == "origin":
            sequence.append(re.sub(r"[^A-Za-z]", "", line))
    bases = "".join(sequence).upper()
    if not bases:
        raise GenBankError(f"{source} has no ORIGIN sequence")
    return GenBankRecord(
        name=name,
        sequence=bases,
        circular=circular,
        features=_read_features(feature_lines, len(bases)),
    )
