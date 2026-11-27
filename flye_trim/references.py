"""Find and read the reference sequence that belongs to a sample name.

A reference is a FASTA or a GenBank file named ``<sample>.<anything>.<ext>``
(``P001-01.my-plasmid.gb``) or ``<sample>.<ext>``.  The sample name plus a dot
is an unambiguous prefix: it keeps ``P01-1`` from matching ``P01-18``.  A
GenBank file also supplies the annotated features; a FASTA file does not.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from . import fasta, genbank
from .features import Feature

GENBANK_SUFFIXES = {".gb", ".gbk", ".gbff", ".genbank"}
FASTA_SUFFIXES = {".fa", ".fasta", ".fna"}


class ReferenceFileError(ValueError):
    pass


@dataclass
class Reference:
    path: Path
    sequence: str
    circular: bool = True
    features: list[Feature] = field(default_factory=list)
    has_annotation: bool = False


def find_reference(directory: Path, sample: str) -> Path:
    prefix = f"{sample}.".lower()
    matches = sorted(
        path
        for path in directory.iterdir()
        if path.is_file()
        and path.name.lower().startswith(prefix)
        and path.suffix.lower() in GENBANK_SUFFIXES | FASTA_SUFFIXES
    )
    if not matches:
        raise ReferenceFileError(f"no FASTA or GenBank file named {sample}.* in {directory}")
    if len(matches) > 1:
        names = ", ".join(path.name for path in matches)
        raise ReferenceFileError(f"{sample} matches more than one reference: {names}")
    return matches[0]


def load_reference(path: Path) -> Reference:
    suffix = path.suffix.lower()
    if suffix in GENBANK_SUFFIXES:
        try:
            record = genbank.parse(path.read_text(encoding="utf-8", errors="replace"), path.name)
        except genbank.GenBankError as error:
            raise ReferenceFileError(str(error)) from error
        return Reference(
            path=path,
            sequence=record.sequence,
            circular=record.circular,
            features=record.features,
            has_annotation=True,
        )
    try:
        records = fasta.read_fasta(path)
    except fasta.FastaError as error:
        raise ReferenceFileError(str(error)) from error
    if len(records) > 1:
        raise ReferenceFileError(f"{path.name} holds {len(records)} sequences; one is expected")
    return Reference(path=path, sequence=records[0].sequence)
