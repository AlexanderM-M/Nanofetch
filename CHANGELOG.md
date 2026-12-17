# Changelog

## 0.4.0 - 2026-12-17

- Add `--report genes.html` for offline gene coverage plots and per-gene statistics.
- Share coverage calculations between HTML and TSV output.
- Fix coverage at uneven SVG bin boundaries and simplify the plot header.
- Add a reproducible two-gene demo with synthetic alignments.
- Check the GitHub release tag, wheel version and CLI version before publishing.

## 0.3.1 - 2026-11-11

- Refresh SVG plots with a gene-first heading, compact metrics, and a teal palette.
- Check extraction output conflicts during dry-run.
- Clarify coverage plot depth and bin size, and wrap long plot headings.
- Group CLI options by task, explain defaults and output paths, and add examples
  to help and missing-input errors.
- Simplify the README and add usage, troubleshooting, and annotation guides.
- Add GitHub bug-report, feature-request, and pull-request templates.
- Pin the test runner to Ubuntu 24.04 to retain Python 3.9 coverage.

## 0.3.0 - 2026-09-03

- Add deduplicated combined BAM output for multiple genes.
- Accept indexed CRAM input with an optional reference FASTA.
- Add custom gene files, BED export, and per-gene coverage QC summaries.

## 0.2.0 - 2026-09-01

- Adopt NanoFetch as the distribution, Python package, and command name.
- Add dependency-free SVG coverage plots with `--plot FILE.svg`.
- Prevent BAM, index, plot, and manifest output paths from conflicting with the
  input or with each other.
- Protect existing manifests and write them atomically.

## 0.1.0

- Extract one indexed BAM per gene with configurable padding.
- Support GRCh37, GRCh38, and T2T-CHM13v2.0.
- Bundle versioned GENCODE 50, GENCODE 50lift37, and T2T RefSeq/Liftoff v5.3
  gene intervals.
- Add assembly auto-detection, contig aliases, compact gene notation, the CNS
  panel, alignment flag controls, output indexing, dry-run, and manifests.
