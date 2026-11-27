#!/usr/bin/env python3
"""Trim Flye plasmid assemblies that hold two turns of the plasmid to one turn.

Flye often closes a small circular plasmid as a contig holding two copies of it
end to end.  Aligned as it is, such a contig reads as one clean copy plus a
plasmid-sized insertion.  For each barcode of a sequencing run this tool

  1. finds the repeat period of the contig and keeps one copy,
  2. aligns that copy to the plasmid's reference over one full turn,
  3. writes it as a FASTA file on the reference's strand, starting at the
     reference's first base, and
  4. reports the identity and, with a GenBank reference, which annotated
     features the differences fall in.

The sample table is a CSV with ``sample`` and ``barcode`` columns.  A reference
is a FASTA or GenBank file named ``<sample>.<anything>.<ext>``.

Examples::

    python trim_concatemers.py --samples samples.csv --flye-dir flye_results \\
        --reference-dir references --out-dir trimmed --dry-run
    python trim_concatemers.py --samples samples.csv --flye-dir flye_results \\
        --reference-dir references --out-dir trimmed
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

from flye_trim import aligner, fasta, references, samples, trimming
from flye_trim import features as feature_check

REPORT_NAME = "trim_report.csv"
LOW_IDENTITY = 0.9


@dataclass
class Task:
    sample: str
    barcode: int
    assembly: Path | None


@dataclass
class Outcome:
    sample: str
    barcode: int
    status: str
    detail: str = ""
    output: str = ""
    reference: str = ""
    contig: str = ""
    assembly_length: int = 0
    copies: float = 0.0
    output_length: int = 0
    strand: str = ""
    identity: float = 0.0
    matches: int = 0
    mismatches: int = 0
    inserted: int = 0
    deleted: int = 0
    cigar: str = ""
    feature_changes: int = 0
    feature_detail: str = ""
    feature_lines: list[str] = field(default_factory=list)
    feature_labels: list[str] = field(default_factory=list)


@dataclass
class Pending:
    path: Path
    header: str
    sequence: str


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--samples",
        required=True,
        type=Path,
        metavar="CSV",
        help="CSV with sample and barcode columns (a run column is optional)",
    )
    parser.add_argument(
        "--flye-dir",
        required=True,
        type=Path,
        help="folder with assembly.barcodeNN.fasta",
    )
    parser.add_argument(
        "--reference-dir",
        required=True,
        type=Path,
        help="folder with the references, named <sample>.<anything>.fasta or .gb",
    )
    parser.add_argument(
        "--out-dir",
        required=True,
        type=Path,
        help="where the trimmed FASTA files and the report are written",
    )
    parser.add_argument(
        "--run",
        help="with a run column in the table, use only the rows of this run",
    )
    parser.add_argument(
        "--only",
        action="append",
        default=[],
        metavar="SAMPLE",
        help="restrict to this sample (repeatable)",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="align and report, write nothing",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="replace an output file that already exists",
    )
    parser.add_argument(
        "--as-assembled",
        action="store_true",
        help="keep the contig's own strand and starting point instead of putting "
        "it in the reference's frame",
    )
    parser.add_argument(
        "--all-contigs",
        action="store_true",
        help="process every contig, not just the longest",
    )
    parser.add_argument(
        "--min-identity",
        type=float,
        default=0.0,
        help="refuse an alignment below this identity (default: accept any)",
    )
    parser.add_argument(
        "--feature-types",
        default=",".join(feature_check.DEFAULT_WATCHED_TYPES),
        help="comma-separated GenBank feature types whose differences are called "
        "out (default: %(default)s)",
    )
    parser.add_argument(
        "--no-feature-check",
        action="store_true",
        help="do not say which features the differences fall in",
    )
    parser.add_argument(
        "--barcode-offset",
        type=int,
        default=0,
        help="add this number to every barcode in the table",
    )
    parser.add_argument(
        "--report",
        type=Path,
        help=f"write the CSV report here (default: <out-dir>/{REPORT_NAME})",
    )
    return parser.parse_args(argv)


def build_tasks(
    rows: list[samples.SampleRow],
    available: dict[int, Path],
    args: argparse.Namespace,
) -> list[Task]:
    wanted = {name.upper() for name in args.only}
    tasks = []
    for row in rows:
        if wanted and row.sample.upper() not in wanted:
            continue
        barcode = row.barcode + args.barcode_offset
        tasks.append(Task(row.sample, barcode, available.get(barcode)))
    return tasks


def suggest_offset(rows: list[samples.SampleRow], available: dict[int, Path]) -> str | None:
    """Explain a table whose barcodes do not line up with the assemblies."""
    if not available or not rows:
        return None
    values = [row.barcode for row in rows]
    offset = min(available) - min(values)
    if offset and all(value + offset in available for value in values):
        return (
            f"every row lines up with the assemblies when shifted by {offset}; "
            f"re-run with --barcode-offset {offset} if the barcode column of the "
            f"table is out of date"
        )
    return None


def choose_records(
    records: list[fasta.FastaRecord], all_contigs: bool
) -> list[fasta.FastaRecord]:
    if all_contigs or len(records) == 1:
        return records
    return [max(records, key=lambda record: len(record.sequence))]


def safe(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]", "_", text)


def run(args: argparse.Namespace) -> tuple[list[Outcome], list[str], list[Pending]]:
    try:
        rows = samples.load_csv(str(args.samples), args.run)
    except (samples.SamplesError, OSError) as error:
        raise SystemExit(str(error)) from error
    available = fasta.assemblies_by_barcode(args.flye_dir)
    if not available:
        raise SystemExit(f"no assembly.barcodeNN.fasta files in {args.flye_dir}")
    if not args.reference_dir.is_dir():
        raise SystemExit(f"{args.reference_dir} is not a folder")

    tasks = build_tasks(rows, available, args)
    if not tasks:
        raise SystemExit("no sample rows to process")
    warnings: list[str] = []
    if not any(task.assembly for task in tasks):
        hint = suggest_offset(rows, available)
        if hint:
            warnings.append(hint)

    watched_types = () if args.no_feature_check else feature_check.parse_types(args.feature_types)
    by_sample: dict[str, list[Task]] = defaultdict(list)
    for task in tasks:
        by_sample[task.sample].append(task)

    outcomes: list[Outcome] = []
    pending: list[Pending] = []
    used: set[Path] = set()
    for sample in sorted(by_sample):
        try:
            path = references.find_reference(args.reference_dir, sample)
            reference = references.load_reference(path)
        except references.ReferenceFileError as error:
            for task in by_sample[sample]:
                outcomes.append(Outcome(sample, task.barcode, "no-reference", str(error)))
            continue
        watched = feature_check.watched(reference.features, watched_types)
        if watched_types and not watched:
            if reference.has_annotation:
                warnings.append(
                    f"{path.name} has no {'/'.join(watched_types)} feature: differences "
                    f"in it cannot be checked against the annotation"
                )
            else:
                warnings.append(
                    f"{path.name} is not a GenBank file, so differences cannot be "
                    f"checked against features"
                )
        for task in sorted(by_sample[sample], key=lambda item: item.barcode):
            outcomes.extend(process(task, reference, watched, args, used, pending))
    return outcomes, warnings, pending


def process(
    task: Task,
    reference: references.Reference,
    watched: list[feature_check.Feature],
    args: argparse.Namespace,
    used: set[Path],
    pending: list[Pending],
) -> list[Outcome]:
    base = Outcome(task.sample, task.barcode, "", reference=reference.path.name)
    if task.assembly is None:
        base.status = "no-assembly"
        base.detail = f"barcode{task.barcode:02d} has no assembly yet"
        return [base]
    try:
        records = choose_records(fasta.read_fasta(task.assembly), args.all_contigs)
    except fasta.FastaError as error:
        base.status, base.detail = "error", str(error)
        return [base]

    results: list[Outcome] = []
    multi = len(records) > 1
    for record in records:
        outcome = Outcome(
            task.sample,
            task.barcode,
            "",
            reference=reference.path.name,
            contig=record.name,
            assembly_length=len(record.sequence),
        )
        name = f"{task.sample}.barcode{task.barcode:02d}"
        if multi:
            name = f"{name}.{safe(record.name)}"
        target = args.out_dir / f"{name}.fasta"
        outcome.output = target.name

        if target in used:
            outcome.status, outcome.detail = "error", "listed twice in the table"
            results.append(outcome)
            continue
        used.add(target)
        if target.exists() and not args.overwrite:
            outcome.status = "skipped"
            outcome.detail = "output exists; use --overwrite to replace it"
            results.append(outcome)
            continue

        sequence = record.sequence
        unit = aligner.detect_repeat_unit(sequence, len(reference.sequence))
        outcome.copies = len(sequence) / len(reference.sequence)
        if unit:
            sequence = sequence[:unit]
        try:
            alignment = aligner.align(reference.sequence, sequence, reference.circular)
        except aligner.AlignmentError as error:
            outcome.status, outcome.detail = "error", str(error)
            results.append(outcome)
            continue

        outcome.strand = "-" if alignment.reverse else "+"
        outcome.identity = alignment.identity
        outcome.matches = alignment.matches
        outcome.mismatches = alignment.mismatches
        outcome.inserted = alignment.inserted
        outcome.deleted = alignment.deleted
        outcome.cigar = aligner.format_cigar(alignment.cigar)
        if alignment.identity < args.min_identity:
            outcome.status = "rejected"
            outcome.detail = (
                f"identity {alignment.identity:.4f} below --min-identity {args.min_identity}"
            )
            results.append(outcome)
            continue

        if args.as_assembled:
            written = sequence
        elif reference.circular:
            written = trimming.in_reference_frame(alignment, len(reference.sequence))
        else:
            written = alignment.oriented_query
        outcome.output_length = len(written)
        if unit:
            outcome.status = "trimmed"
            outcome.detail = (
                f"Flye concatemer ({outcome.copies:.2f}x the reference); kept the "
                f"first {unit} bp"
            )
        else:
            outcome.status = "single"
            outcome.detail = "no concatemer found; nothing to trim"
            if alignment.identity < LOW_IDENTITY:
                outcome.detail += (
                    "; identity is low, so suspect the assembly (see circ. in "
                    "assembly_info.txt) before the plasmid"
                )

        if watched and (alignment.mismatches or alignment.inserted or alignment.deleted):
            hits = feature_check.changes(
                watched, aligner.differences(reference.sequence, alignment)
            )
            outcome.feature_changes = len(hits)
            outcome.feature_lines = [hit.summary() for hit in hits]
            outcome.feature_labels = [hit.feature.label() for hit in hits]
            outcome.feature_detail = "; ".join(outcome.feature_lines)

        header = (
            f"{name} {record.name} {len(written)} bp, one copy of {reference.path.stem}, "
            f"strand {outcome.strand}, identity {alignment.identity * 100:.2f}%"
        )
        pending.append(Pending(target, header, written))
        results.append(outcome)
    return results


def write_report(path: Path, outcomes: list[Outcome]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    columns = [
        "sample", "barcode", "status", "output", "reference", "contig",
        "assembly_length", "copies", "output_length", "strand", "identity",
        "matches", "mismatches", "inserted", "deleted", "cigar", "detail",
        "feature_changes", "feature_detail",
    ]
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.writer(handle)
        writer.writerow(columns)
        for outcome in outcomes:
            writer.writerow([getattr(outcome, column) for column in columns])


def report_to_stdout(
    outcomes: list[Outcome], warnings: list[str], written: int, dry: bool
) -> None:
    for warning in warnings:
        print(f"[warn] {warning}")
    print()
    header = (
        f"{'sample':<12} {'bc':>4} {'status':<12} {'ident':>7} "
        f"{'mm':>5} {'ins':>5} {'del':>5}  output"
    )
    print(header)
    print("-" * len(header))
    for outcome in sorted(outcomes, key=lambda item: (item.sample, item.barcode)):
        identity = f"{outcome.identity * 100:6.2f}%" if outcome.identity else "      -"
        print(
            f"{outcome.sample:<12} {outcome.barcode:>4} {outcome.status:<12} "
            f"{identity:>7} {outcome.mismatches:>5} {outcome.inserted:>5} "
            f"{outcome.deleted:>5}  {outcome.output or outcome.detail}"
        )
        if outcome.detail and outcome.output:
            print(f"{'':>52}{outcome.detail}")
        if outcome.feature_changes:
            labels = ", ".join(outcome.feature_labels[:3])
            if outcome.feature_changes > 3:
                labels += f", +{outcome.feature_changes - 3} more"
            print(
                f"{'':>52}[!] differs inside {outcome.feature_changes} annotated "
                f"feature{'s' if outcome.feature_changes > 1 else ''}: {labels}"
            )

    flagged = [outcome for outcome in outcomes if outcome.feature_changes]
    if flagged:
        total = sum(1 for o in outcomes if o.status in ("trimmed", "single"))
        print()
        print(f"[!] {len(flagged)} of {total} sequences differ inside an annotated feature:")
        for outcome in sorted(flagged, key=lambda item: (item.sample, item.barcode)):
            print(f"  {outcome.sample} barcode{outcome.barcode:02d} ({outcome.output})")
            for line in outcome.feature_lines:
                print(f"      {line}")
        print(
            "    Check these against the reads before using the clone; "
            "an unclosed contig or a short read can look the same."
        )

    counts: dict[str, int] = defaultdict(int)
    for outcome in outcomes:
        counts[outcome.status] += 1
    print()
    print("  ".join(f"{status}: {count}" for status, count in sorted(counts.items())))
    print("dry run: no file was written" if dry else f"files written: {written}")


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    outcomes, warnings, pending = run(args)
    written = 0
    if not args.dry_run:
        for item in pending:
            fasta.write_fasta(item.path, item.header, item.sequence)
            written += 1
    report_to_stdout(outcomes, warnings, written, args.dry_run)
    report = args.report or (None if args.dry_run else args.out_dir / REPORT_NAME)
    if report:
        write_report(report, outcomes)
        print(f"report: {report}")
    return 1 if any(o.status in ("error", "no-reference") for o in outcomes) else 0


if __name__ == "__main__":
    sys.exit(main())
