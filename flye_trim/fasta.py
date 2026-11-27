"""FASTA reading and writing, plus the file-name conventions of a Flye run directory."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

ASSEMBLY_PATTERN = re.compile(r"^assembly\.(e?)barcode(\d+)$", re.IGNORECASE)
VALID_BASES = set("ACGTURYKMSWBDHVN")
LINE_WIDTH = 70


class FastaError(ValueError):
    pass


@dataclass
class FastaRecord:
    name: str
    sequence: str


def read_fasta(path: Path) -> list[FastaRecord]:
    records: list[FastaRecord] = []
    name: str | None = None
    chunks: list[str] = []
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append(FastaRecord(name, "".join(chunks)))
                name = line[1:].split()[0] if len(line) > 1 else "unnamed"
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        records.append(FastaRecord(name, "".join(chunks)))

    for record in records:
        record.sequence = record.sequence.upper().replace("-", "")
        unknown = set(record.sequence) - VALID_BASES
        if unknown:
            raise FastaError(
                f"{path.name}: record {record.name} has non-nucleotide "
                f"characters {''.join(sorted(unknown))}"
            )
    if not records:
        raise FastaError(f"{path.name} contains no sequence")
    return records


def write_fasta(path: Path, header: str, sequence: str) -> None:
    """Write one record, wrapped at 70 columns, through a temporary file."""
    lines = [f">{header}"]
    lines.extend(
        sequence[start : start + LINE_WIDTH] for start in range(0, len(sequence), LINE_WIDTH)
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    temporary.replace(path)


def assemblies_by_barcode(directory: Path) -> dict[int, Path]:
    """Map barcode number to ``assembly.barcodeNN.fasta`` in ``directory``.

    ``assembly.ebarcodeNN.fasta`` is accepted too.  When both exist for one
    barcode, the plain ``barcode`` file is used.
    """
    found: dict[int, Path] = {}
    if not directory.is_dir():
        return found
    for path in sorted(directory.glob("*.fasta")):
        match = ASSEMBLY_PATTERN.match(path.stem)
        if not match:
            continue
        barcode = int(match.group(2))
        if match.group(1):  # the "e" form never replaces the plain one
            found.setdefault(barcode, path)
        else:
            found[barcode] = path
    return found
