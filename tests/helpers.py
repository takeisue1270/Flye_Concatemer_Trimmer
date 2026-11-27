"""Shared builders for the tests: synthetic sequences, references and runs."""

from __future__ import annotations

import random
from pathlib import Path

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def random_sequence(length: int, seed: int = 0) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def rotate(sequence: str, offset: int) -> str:
    return sequence[offset:] + sequence[:offset]


def revcomp(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def mutate(sequence: str, position: int) -> str:
    """Change the base at 0-based ``position`` to a different one."""
    other = {"A": "C", "C": "G", "G": "T", "T": "A"}[sequence[position]]
    return sequence[:position] + other + sequence[position + 1 :]


def genbank_text(sequence: str, features: list[tuple[str, str, str]], circular=True) -> str:
    """A GenBank record; ``features`` are (type, location, label)."""
    topology = "circular" if circular else "linear"
    lines = [
        f"LOCUS       TEST {len(sequence)} bp    DNA     {topology} SYN 01-JAN-2026",
        "DEFINITION  synthetic test plasmid.",
        "FEATURES             Location/Qualifiers",
    ]
    for kind, location, label in features:
        lines.append(f"     {kind:<16}{location}")
        lines.append(f'                     /label="{label}"')
    lines.append("ORIGIN")
    for start in range(0, len(sequence), 60):
        chunk = sequence[start : start + 60].lower()
        groups = " ".join(chunk[i : i + 10] for i in range(0, len(chunk), 10))
        lines.append(f"{start + 1:>9} {groups}")
    lines.append("//")
    return "\n".join(lines) + "\n"


def write_fasta_file(path: Path, name: str, sequence: str) -> None:
    path.write_text(f">{name}\n{sequence}\n", encoding="utf-8")
