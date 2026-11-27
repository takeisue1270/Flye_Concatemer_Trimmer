"""Say which sample sits on which barcode, from a CSV file.

One row per barcode::

    sample,barcode
    P001-01,1
    P001-01,2
    P002-01,3

``sample`` and ``barcode`` are required.  A ``run`` column is optional: when it
is there and a run name is given, only the rows of that run are used.  Column
names are not case sensitive.
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass

# A sample name becomes part of a file name, so it must not be able to leave
# the output folder or name something the file system treats specially.
UNSAFE_SAMPLE = re.compile(r'[\\/:*?"<>|\s]')


class SamplesError(ValueError):
    pass


@dataclass
class SampleRow:
    line: int
    barcode: int
    sample: str


def _text(value) -> str | None:
    if value is None:
        return None
    text = str(value).strip()
    return text or None


def _integer(value) -> int | None:
    text = _text(value)
    if text is None:
        return None
    try:
        number = float(text)
    except ValueError:
        return None
    return int(number) if number == int(number) else None


def load_csv(path: str, run_name: str | None = None) -> list[SampleRow]:
    """Read ``sample,barcode`` rows.

    Every row needs a sample name and an integer barcode; a missing value is an
    error, because guessing which sample a barcode belongs to is how a
    reference ends up with another plasmid's assembly.
    """
    rows: list[SampleRow] = []
    runs_seen: set[str] = set()
    with open(path, newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        fields = {(name or "").strip().lower(): name for name in reader.fieldnames or []}
        missing = [name for name in ("sample", "barcode") if name not in fields]
        if missing:
            raise SamplesError(
                f"{path} needs the column(s): {', '.join(missing)} "
                f"(found: {', '.join(fields) or 'none'})"
            )

        def cell(record: dict, name: str) -> str | None:
            return _text(record.get(fields[name])) if name in fields else None

        for number, record in enumerate(reader, start=2):
            if not any(_text(value) for value in record.values() if value is not None):
                continue  # a blank line
            run_value = cell(record, "run")
            if run_value:
                runs_seen.add(run_value.upper())
                if run_name is not None and run_value.upper() != run_name.upper():
                    continue
            sample = cell(record, "sample")
            barcode = _integer(cell(record, "barcode"))
            if sample is None or barcode is None:
                raise SamplesError(
                    f"{path} line {number}: both sample and barcode are needed"
                )
            if UNSAFE_SAMPLE.search(sample) or sample.startswith("."):
                raise SamplesError(
                    f"{path} line {number}: sample name {sample!r} has a character "
                    f"that cannot go in a file name"
                )
            rows.append(SampleRow(line=number, barcode=barcode, sample=sample))

    if not rows:
        if run_name is not None and runs_seen:
            known = ", ".join(sorted(runs_seen))
            raise SamplesError(
                f"{run_name} is not in the run column of {path}. Found: {known}"
            )
        raise SamplesError(f"{path} has no sample rows")
    return rows
