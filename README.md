# NanoFetch

Extract gene regions from BAM and CRAM files, offline.

[![Tests](https://github.com/AlexanderM-M/Nanofetch/actions/workflows/tests.yml/badge.svg)](https://github.com/AlexanderM-M/Nanofetch/actions/workflows/tests.yml)
[![GitHub release](https://img.shields.io/github/v/release/AlexanderM-M/Nanofetch)](https://github.com/AlexanderM-M/Nanofetch/releases/latest)
[![PyPI](https://img.shields.io/pypi/v/nanofetch)](https://pypi.org/project/nanofetch/)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/AlexanderM-M/Nanofetch/blob/main/LICENSE)

NanoFetch turns gene symbols into genomic intervals and extracts overlapping
alignments, with configurable padding. It bundles versioned annotations for
**GRCh37, GRCh38, and T2T-CHM13v2.0** and detects the assembly from chromosome
lengths. No annotation downloads are needed at runtime.

## Extract two genes and check their coverage

![NanoFetch maps EGFR and MET on chromosome 7 and plots coverage for the two extracted BAMs](https://raw.githubusercontent.com/AlexanderM-M/Nanofetch/main/docs/demo.gif)

```console
$ nanofetch demo.bam EGFR MET --index --report genes.html
Genome: GRCh38
Annotation: GENCODE 50 (GRCh38.p14)
Wrote EGFR.bam (600 alignments) + EGFR.bam.bai
Wrote MET.bam (160 alignments) + MET.bam.bai
Wrote genes.html
```

The [example report](https://raw.githubusercontent.com/AlexanderM-M/Nanofetch/v0.4.0/docs/example-report.html)
uses synthetic alignments. Save it as HTML and open it offline. Each row shows
coverage across the gene itself, excluding flanking sequence.

To reproduce the demo from a checkout of this repository, run
`python -m pip install .`, then `python examples/demo.py demo.bam` and the
command above. The `--report` option requires NanoFetch 0.4.0 or later.

## Install

Requires Python 3.9 or newer.

```bash
python -m pip install nanofetch
```

For an isolated command-line installation, use `pipx install nanofetch`.
`pysam` is the only runtime dependency; a separate `samtools` installation is
not required. For development, see [Contributing](https://github.com/AlexanderM-M/Nanofetch/blob/main/CONTRIBUTING.md).

## Quick start

Use your own **coordinate-sorted, indexed** BAM or CRAM file:

```bash
nanofetch tumor.bam EGFR --index
```

This writes `EGFR.bam` and `EGFR.bam.bai` in the current directory and reports
the detected assembly, annotation version, and number of extracted alignments.
Preview the region and check output conflicts with `nanofetch tumor.bam EGFR --dry-run`.

| Default | Behavior |
|---|---|
| Region | Gene interval plus **1 Mb on each side**. Use `--padding 0` for the gene alone. |
| Records | Overlapping alignments; secondary and supplementary records excluded |
| Output | One BAM per gene in the current directory |
| Indexing | Opt in with `--index` |
| Existing files | Protected unless `--force` is supplied |

## Common workflows

**One gene**, with output in a sample directory:

```bash
nanofetch tumor.bam EGFR --output-dir results/tumor --index
```

**A panel**, with one BAM per gene:

```bash
nanofetch tumor.bam --panel cns --output-dir results/tumor-cns --index
```

**One combined BAM**, with overlapping regions deduplicated:

```bash
nanofetch tumor.bam EGFR CDK4 PDGFRA --combined results/tumor-panel.bam --index
```

`--output-dir` applies only to per-gene BAMs and their indexes. For a combined
BAM or reports, provide the full desired path, such as
`--manifest results/tumor/regions.tsv`. Relative paths start in your current
working directory. See [output locations](https://github.com/AlexanderM-M/Nanofetch/blob/main/docs/usage.md#where-outputs-go).

## Coverage across the extracted region

Extract a gene and create a self-contained SVG plot:

```bash
nanofetch tumor.bam EGFR --output-dir results/egfr-qc --index \
  --plot results/egfr-qc/coverage.svg
```

![Example NanoFetch coverage plot](https://raw.githubusercontent.com/AlexanderM-M/Nanofetch/v0.4.0/docs/example-coverage.svg)

The plot marks the gene body and shows the bin size. Mean depth includes the
padded region. Maximum depth is a bin average.

## Choosing a tool

| Tool | Starting point | Typical task |
|---|---|---|
| **NanoFetch** | Human gene symbols and an indexed BAM or CRAM | Extract a gene or panel and check gene coverage offline. |
| [samtools view](https://www.htslib.org/doc/samtools-view.html) | Genomic coordinates or a BED file | Select alignments by region and filter by flags or mapping quality. |
| [bedtools intersect](https://bedtools.readthedocs.io/en/latest/content/tools/intersect.html) | Alignments and genomic features | Find overlaps with custom intervals and control how much overlap is required. |
| [mosdepth](https://github.com/brentp/mosdepth) | BAM or CRAM, optionally with BED intervals | Measure depth across a genome, windows or a set of targets. |

## Documentation and support

- [Usage guide](https://github.com/AlexanderM-M/Nanofetch/blob/main/docs/usage.md): custom panels, CRAM references, BED export,
  coverage summaries, manifests, and alignment selection.
- [Troubleshooting](https://github.com/AlexanderM-M/Nanofetch/blob/main/docs/troubleshooting.md): installation, indexes, assembly
  detection, gene names, and empty outputs.
- [Annotation provenance](https://github.com/AlexanderM-M/Nanofetch/blob/main/docs/annotations.md): pinned sources and checksums.
- [Changelog](https://github.com/AlexanderM-M/Nanofetch/blob/main/CHANGELOG.md) and [contribution guide](https://github.com/AlexanderM-M/Nanofetch/blob/main/CONTRIBUTING.md).
- [Report a bug or request a feature](https://github.com/AlexanderM-M/Nanofetch/issues/new/choose).

Run `nanofetch --help` for all options or `nanofetch --list-panels` for installed
panel names and descriptions. The built-in CNS panel is a convenience set, not
a validated clinical assay.

NanoFetch extracts overlapping alignments. It does not retrieve distant mates
or every segment of a read, accept custom GTF annotations, or write CRAM output.

## License

[MIT](https://github.com/AlexanderM-M/Nanofetch/blob/main/LICENSE). T2T consortium data are released under CC0; see the upstream
[CHM13 data reuse policy](https://github.com/marbl/CHM13#data-reuse-and-license).
