# Changelog

## Unreleased

- `bloodmap index` and `bloodmap peaks` print a note if a BGZF file has no end marker, as `bloodmap map` does for reads. A reference or
  fragment file that was cut between two blocks was taken as complete.
- The documentation no longer takes a multiplet score above 2 for a doublet, which held for 24% of the cells of a PBMC library where under 1%
  are expected, and gives the difference between `tss_enrichment_encode` and ENCODE's own figure, which had the wrong direction.
- `--help` and the documentation say which quality figures `--exclude` does not change. They said that excluded fragments are used for
  none, but the numbers and shares of fragments, duplicates and chrM, NRF, PBC1, PBC2, the library size, and the lengths and nucleosome
  figures of `--qc` count them too.
- The documentation has a page of limitations: for which reads and questions another tool is better, and what to check in the results.
- The accuracy tables give bwa-mem2, bwa-mem3, strobealign and minimap2 pairs without adapters. They had been run on raw reads, which the
  documentation did not say: bwa-mem3 placed 59.9% of the pairs of 250 bases right, and places 94.1% of them when trimmed.
- Peaks are counted right with `--chr-order`. With an order other than that of the reference, peaks on the chromosomes out of place got no
  cuts in peak matrices, `--group-counts` and `--replicated-peaks`, or the run stopped with exit code 101, and figwig
  could not read a `.fw` matrix of peaks. Runs with sequence names of very different
  lengths could stop in the same way.
- Reads in the order of the genome can be mapped with barcodes of more than 16 bases or with barcodes and a large `-l`, such as 3000.
  Such runs could stop with an assertion and exit code 101, as one of 188,000 pairs did.
- `bloodmap index` also notes the haplotype sequences of UCSC's hg19, such as `chr6_apd_hap1`. With them nearly all fragments in
  the MHC are lost, and nothing said so. The note on regions that chrX and chrY share also appears for hg19, where a gap hid them.
- A note names the chloroplast if it counts for peaks and quality figures, and says how to leave it out. Its reads hid over 40% of the nuclear
  peaks of an Arabidopsis library of which they were 51%, without a word in the log.
- The log says how many reads were left out because they or their mates are shorter than `--min-read-length`. They were dropped without a
  count, and if most were, the log asked whether the index is of the right genome.
- The log has a note if the threshold that is found gives more than 25,000 cells. In samples with much free DNA the background can be called as cells, such as
  67,768 in a library of psoas muscle, and nothing pointed to it.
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
