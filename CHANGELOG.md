# Changelog

## Unreleased

- `bloodmap index` and `bloodmap peaks` print a note if a BGZF file has no end marker, as `bloodmap map` does for reads. A reference or
  fragment file that was cut between two blocks was taken as complete.
- The documentation no longer takes a multiplet score above 2 for a doublet, which held for 24% of the cells of a PBMC library where under 1%
  are expected, and gives the difference between `tss_enrichment_encode` and ENCODE's own figure, which had the wrong direction.
- If fewer than ten barcodes stand out as cells, the cells are looked for among the others. A few clumps of nuclei could hold more fragments than all cells together, and then only
  they were called: 3 or 4 cells instead of some 200 in random halves of a PBMC library. A library of fewer than ten cells
  may now need `--min-cell-fragments`.

## 0.1.0

The first release.

- `bloodmap index` builds the index of a genome from FASTA.
- `bloodmap map` maps bulk and single-cell ATAC-seq reads to fragments. It trims adapters, corrects barcodes and removes duplicates. In the
  same run it can call peaks and write signal, matrices of cells by peaks, tiles and genes, quality figures and a report.
- `bloodmap peaks` makes the same outputs from fragment files, also for groups of cells, several samples and replicates.
- `bloodmap skill` prints or installs instructions for coding agents.
