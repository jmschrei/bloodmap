# Changelog

## Unreleased

- The accuracy tables give bwa-mem2, bwa-mem3, strobealign and minimap2 pairs without adapters. They had been run on raw reads, which the
  documentation did not say: bwa-mem3 placed 59.9% of the pairs of 250 bases right, and places 94.1% of them when trimmed.

## 0.1.0

The first release.

- `bloodmap index` builds the index of a genome from FASTA.
- `bloodmap map` maps bulk and single-cell ATAC-seq reads to fragments. It trims adapters, corrects barcodes and removes duplicates. In the
  same run it can call peaks and write signal, matrices of cells by peaks, tiles and genes, quality figures and a report.
- `bloodmap peaks` makes the same outputs from fragment files, also for groups of cells, several samples and replicates.
- `bloodmap skill` prints or installs instructions for coding agents.
