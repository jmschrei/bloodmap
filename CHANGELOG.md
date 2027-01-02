# Changelog

## Unreleased

- A note names the chloroplast if it counts for peaks and quality figures, and says how to leave it out. Its reads hid half of the nuclear
  peaks of an Arabidopsis library of which they were 51%, without a word in the log.

## 0.1.0

The first release.

- `bloodmap index` builds the index of a genome from FASTA.
- `bloodmap map` maps bulk and single-cell ATAC-seq reads to fragments. It trims adapters, corrects barcodes and removes duplicates. In the
  same run it can call peaks and write signal, matrices of cells by peaks, tiles and genes, quality figures and a report.
- `bloodmap peaks` makes the same outputs from fragment files, also for groups of cells, several samples and replicates.
- `bloodmap skill` prints or installs instructions for coding agents.
