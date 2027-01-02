# Changelog

## Unreleased

- The log says how many reads were left out because they or their mates are shorter than `--min-read-length`. They were dropped without a
  count, and if most were, the log asked whether the index is of the right genome.

## 0.1.0

The first release.

- `bloodmap index` builds the index of a genome from FASTA.
- `bloodmap map` maps bulk and single-cell ATAC-seq reads to fragments. It trims adapters, corrects barcodes and removes duplicates. In the
  same run it can call peaks and write signal, matrices of cells by peaks, tiles and genes, quality figures and a report.
- `bloodmap peaks` makes the same outputs from fragment files, also for groups of cells, several samples and replicates.
- `bloodmap skill` prints or installs instructions for coding agents.
