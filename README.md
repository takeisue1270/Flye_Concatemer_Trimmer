# Flye_Concatemer_Trimmer

Cut [Flye](https://github.com/mikolmogorov/Flye) whole-plasmid assemblies that
hold **two turns of the plasmid** down to **one turn**, so that the assembly can
be aligned to its reference and read.

Flye often closes a small circular plasmid as a contig in which the plasmid
appears twice, end to end. Aligned as it is, such a contig looks like one clean
copy plus a plasmid-sized insertion, and reads as about 50% identity even when
the plasmid is exactly right. For each barcode of a sequencing run this tool

1. finds the repeat period of the contig and keeps one copy;
2. aligns that copy to the plasmid's reference over one full turn;
3. writes it as a FASTA file, on the reference's strand and starting at the
   reference's first base, so that any aligner or sequence viewer lines it up
   directly; and
4. reports the identity and, if the reference is a GenBank file, which annotated
   features (CDS and promoters by default) the differences fall in.

```
python trim_concatemers.py --samples samples.csv --flye-dir flye_results \
    --reference-dir references --out-dir trimmed --dry-run     # look first
python trim_concatemers.py --samples samples.csv --flye-dir flye_results \
    --reference-dir references --out-dir trimmed
```

## Where this fits

This repository is the second half of a pair. The first half is
[In-house-whole-plasmid-sequencing](https://github.com/takeisue1270/In-house-whole-plasmid-sequencing),
which covers the wet-lab library preparation on Oxford Nanopore Technologies
(ONT) flow cells and `flye.sh`, a script that assembles each barcode with Flye.

| | In-house-whole-plasmid-sequencing | Flye_Concatemer_Trimmer (this repository) |
| --- | --- | --- |
| Starts from | purified plasmid DNA | one FASTA assembly per barcode |
| Ends with | `flye_results/assembly.barcodeNN.fasta` | one-turn FASTA files and an identity report |
| Kind | wet-lab protocol and shell script | Python tool |

The hand-over is a folder of files named `assembly.barcodeNN.fasta`, which is
what `flye.sh` writes into `flye_results/`. Nothing else is shared: this tool
does not call `flye.sh`, and `flye.sh` does not need this tool. Assemblies from
any other pipeline work as well, provided they are one FASTA file per barcode
with that name. The barcode number in the file name is the number in the
`barcode` column of your sample table.

## Requirements

Python 3.10 or later and `numpy`:

```
pip install -r requirements.txt
```

## Quick start

Lay the files out like this:

```
flye_results/
  assembly.barcode01.fasta
  assembly.barcode02.fasta
  ...
references/
  P001-01.my-plasmid.gb
  P002-01.another-plasmid.fasta
samples.csv
```

`samples.csv` has one row per barcode:

```
sample,barcode
P001-01,1
P001-01,2
P002-01,3
```

Then run:

```
python trim_concatemers.py --samples samples.csv --flye-dir flye_results \
    --reference-dir references --out-dir trimmed --dry-run
```

`--dry-run` aligns and reports without writing anything. Read the table, and
when it looks right, run it again without `--dry-run`. The output folder then
holds one `<sample>.barcodeNN.fasta` per barcode and `trim_report.csv`.

## The sample table

| Column | Required | Meaning |
| --- | --- | --- |
| `sample` | yes | the sample name; the reference is the file whose name starts with `<sample>.` |
| `barcode` | yes | the barcode number, as in `assembly.barcodeNN.fasta` |
| `run` | no | if present, `--run NAME` keeps only the rows whose `run` equals `NAME` |

Column names are not case sensitive. Every row needs both a sample and a
barcode: a blank cell stops the run with the line number, because guessing
which sample a barcode belongs to is how a reference ends up with another
plasmid's assembly. A sample name becomes part of a file name, so one with a
space, a slash or another character that file names cannot hold is refused.

Several barcodes may name the same sample. They are independent clones, so
judge each one on its own reads, not together.

## The reference

A reference is a FASTA or GenBank file (`.fasta`, `.fa`, `.fna`, `.gb`, `.gbk`,
`.gbff`) named `<sample>.<anything>.<ext>` or `<sample>.<ext>`. The sample name
plus a dot is used as the prefix, so `P01-1` never matches `P01-18`. A sample
that matches two files is reported as `no-reference` rather than picking one.

A FASTA reference gives the sequence only. A GenBank reference also gives the
annotated features and whether the plasmid is circular. Most sequence editors
can export a map as GenBank.

## What is written

For each assembly the tool writes `<sample>.barcodeNN.fasta` with one record: the
first copy of the contig, put in the reference's frame. That means it is
reverse-complemented if it was assembled on the other strand, and rotated so that
it begins at the reference's first base. Differences from the reference are kept,
not corrected: the file is the assembly, cut and turned, not a copy of the
reference. `--as-assembled` keeps the contig's own strand and starting point
instead.

An existing output file is never replaced unless `--overwrite` is given.

### Status of each barcode

| Status | Meaning |
| --- | --- |
| `trimmed` | a concatemer was found and one copy was written |
| `single` | no concatemer was found; the contig was written as it is (in the reference's frame) |
| `skipped` | the output file already exists |
| `rejected` | below `--min-identity` |
| `no-assembly` | there is no FASTA for that barcode |
| `no-reference` | no FASTA or GenBank file, or more than one, matches the sample |
| `error` | an input could not be read or aligned, or a barcode is listed twice |

The exit code is 1 if any barcode is `error` or `no-reference`.

## Concatemers

Short probes taken from the head of the contig are looked for again further
along; the distance between the two is the repeat period. Sequencing errors shift
it by a base or two from probe to probe, so what marks a real concatemer is that
nearly all the probes agree closely: a tandem contig gets 30 to 32 votes out of
32 spanning at most 3 bases, while a contig that merely failed to assemble gets
none at all. The period must also be within 10% of the length of the reference.
These thresholds were set on a small number of runs, so look at the report before
trusting a flagged result.

The report records how many copies the contig held (`copies`) and how long the
written sequence is (`output_length`). A contig of 1.25 times the reference,
which Flye also produces when it closes a plasmid with a long overlap, is
trimmed the same way.

## Alignment

The alignment is global: it consumes the whole sequence and exactly one full turn
of the reference, starting at an arbitrary offset, so on a circular plasmid it
wraps around the origin.

1. k-mer seeding picks the strand and a few candidate rotations;
2. each candidate gets a banded affine-gap (Gotoh) global alignment;
3. the best-scoring one is kept.

An identical assembly therefore comes out as a single `NNNNM` CIGAR, which the
report carries in the `cigar` column.

### Reading the identity

| Identity | Reading |
| --- | --- |
| 99.9% or more | as designed |
| 90–99% | there is a difference somewhere; insertions and deletions matter more than the number of mismatches |
| below 90% | suspect the assembly, not the plasmid; check the reads before concluding that the sequence differs |

An assembly that did not close into a circle, or that is a partial tandem, drops
identity sharply without any difference in the plasmid. Check `circ.` in Flye's
`assembly_info.txt`, and count how many reads cover each part of the reference
(for example by cutting it into 30-base tiles and counting the reads that contain
each one on either strand). A plasmid that is as designed has no tile far below
the median.

## CDS and promoter differences

Identity alone does not say *where* an assembly differs from the reference, and
the places that matter are not spread evenly: a single base inside a coding
sequence or a promoter can break the construct, while the same base in the
backbone usually cannot.

With a GenBank reference, the tool walks the differences of each alignment,
converts them back to the reference's coordinates — undoing the rotation, the
strand and the wrap around the origin — and says which features they land in:

```
P003-01         1 trimmed      99.94%     2     0     5  P003-01.barcode01.fasta
                                                    Flye concatemer (2.00x the reference); kept the first 5510 bp
                                                    [!] differs inside 2 annotated features: promoter U6 promoter (32-280), CDS Example-CDS (1410-5510)

[!] 1 of 1 sequences differ inside an annotated feature:
  P003-01 barcode01 (P003-01.barcode01.fasta)
      promoter U6 promoter (32-280): 5 bp missing; at 62
      CDS Example-CDS (1410-5510): 2 mismatches; at 1510, 2910
```

Positions are 1-based coordinates of the reference. A feature split in pieces,
or one that crosses the origin, lists every piece (`CDS x (1-120,4900-5000)`).
The CSV report carries the same thing in the `feature_changes` and
`feature_detail` columns.

Only `CDS` and `promoter` are watched by default; `--feature-types` takes any
comma-separated list of GenBank feature types (`CDS,promoter,terminator`), and
`--no-feature-check` turns the whole thing off. If a reference cannot be checked
— it is a FASTA file, or it has none of the watched types — the tool says so, so
that silence is not read as a clean result.

A mismatch or a deletion is counted against every feature it overlaps, and only
the bases inside the feature are counted. An insertion sits *between* two
reference bases, so it is attributed only when both of them are in the same
feature; an insertion exactly at a feature's edge belongs to neither.

The message says what the alignment shows, not what the clone is. An unclosed
contig drops its missing bases somewhere, and that somewhere is often inside a
feature, which reads as `639 bp missing` in `CDS AmpR`. Before concluding that a
clone is wrong, check the depth of the reads over that part of the reference.

## Options

| Option | Meaning |
| --- | --- |
| `--samples CSV` | the sample table (required) |
| `--flye-dir DIR` | the folder with `assembly.barcodeNN.fasta` (required) |
| `--reference-dir DIR` | the folder with the references (required) |
| `--out-dir DIR` | where the FASTA files and the report go (required) |
| `--run NAME` | with a `run` column, use only that run's rows |
| `--only SAMPLE` | restrict to these samples (repeatable) |
| `--dry-run` | align and report, write nothing |
| `--overwrite` | replace an output file that already exists |
| `--as-assembled` | keep the contig's own strand and starting point |
| `--all-contigs` | process every contig, not just the longest |
| `--min-identity 0.9` | refuse an alignment below this identity (default: accept any) |
| `--feature-types CDS,promoter` | feature types whose differences are called out |
| `--no-feature-check` | do not say which features the differences fall in |
| `--barcode-offset N` | add `N` to every barcode in the table |
| `--report PATH` | write the CSV report here (default: `<out-dir>/trim_report.csv`) |

### When the barcode column does not match

If no barcode in the table has an assembly, the tool checks whether a constant
shift would line them all up and prints the flag to use, for example:

```
[warn] every row lines up with the assemblies when shifted by 48;
       re-run with --barcode-offset 48 if the barcode column of the table is out of date
```

It never applies such a shift on its own.

## Using the result

The output is plain FASTA, so any aligner or sequence viewer can take it, for
example SnapGene's *Import Aligned Sequence…*. It is already on the reference's
strand and begins at the reference's first base, which is what such a command
needs to line it up. Aligned sequences made from this tool's output were
checked by eye in SnapGene on real whole-plasmid runs; other viewers were not
tried. The tool does not read or write any editor's own file format.

## Limitations

* The alignment is a global alignment of one assembly against one reference. It
  does not call variants, and a difference it reports is a statement about the
  assembly, not about the clone (see the notes on identity above).
* The tool reads FASTA and a small part of GenBank (the sequence, the topology
  and the feature locations). It does not run Flye and does not look at reads.
* Concatemer detection assumes a tandem repeat whose period is within 10% of the
  reference length. A contig that repeats in another way is aligned whole.

## Tests

```
pip install -r requirements-dev.txt
python -m pytest
```

The suite covers the aligner (rotation, strand, indels), the frame of the output,
the GenBank reader and the reference lookup, the sample table, the feature
report, and end-to-end runs on synthetic plasmids. It uses no real plasmid or
sequencing data.

## Disclaimer

This is a research tool, provided as is and without warranty of any kind, as the
[licence](LICENSE) states. It is not intended for diagnostic, therapeutic or
clinical use. What it reports is an alignment of an assembly to a reference, not
a verdict on a clone: check any construct yourself before you rely on it.

SnapGene and Dotmatics, and Oxford Nanopore Technologies, belong to the
companies that make them. This project is independent of both: not affiliated
with, endorsed by, or supported by either, and it names them only to say which
sequencer's data it expects and which program can open its output.

## Citation

Citation metadata is in [`CITATION.cff`](CITATION.cff), which GitHub renders
under "Cite this repository".

Cite the tools this one works with as well:

- Takesue H. In-house Whole Plasmid Sequencing. Zenodo.
  doi:[10.5281/zenodo.21930531](https://doi.org/10.5281/zenodo.21930531)
  (the library preparation and `flye.sh`; the DOI stands for all versions)
- Kolmogorov M, Yuan J, Lin Y, Pevzner PA. Assembly of long, error-prone reads
  using repeat graphs. *Nat Biotechnol*. 2019;37:540–546.
  doi:[10.1038/s41587-019-0072-8](https://doi.org/10.1038/s41587-019-0072-8)

## Licence

MIT. See [LICENSE](LICENSE).
