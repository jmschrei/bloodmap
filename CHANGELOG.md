# Changelog

## Unreleased

- `--help` and the documentation say which quality figures `--exclude` does not change. They said that excluded fragments are used for
  none, but NRF, PBC1, PBC2, the library size, and the lengths and nucleosome figures are of all fragments.

## 0.1.0

The first release.

- `bloodmap index` builds the index of a genome from FASTA.
- `bloodmap map` maps bulk and single-cell ATAC-seq reads to fragments. It trims adapters, corrects barcodes and removes duplicates. In the
  same run it can call peaks and write signal, matrices of cells by peaks, tiles and genes, quality figures and a report.
- `bloodmap peaks` makes the same outputs from fragment files, also for groups of cells, several samples and replicates.
- `bloodmap skill` prints or installs instructions for coding agents.
