# Limitations

## When to use another tool

- **Reads under 32 bases.** Reads under 30 bases are dropped by default. `--min-read-length 24` maps them, but many fragments are lost: of simulated
  pairs of 25 bases bloodmap placed 50% right and chromap 82%. Such reads are common in CUT&Tag and CUT&RUN. Use chromap or Bowtie 2.
- **Another species or a distant strain.** Where reads differ from the reference by 2% or more, chromap and bwa-mem2 keep more of them. Of simulated pairs
  of 100 bases from a fly genome that differs by 3%, bloodmap placed 78% right and chromap 83%; at 1% bloodmap placed more. Single reads with many errors are lost in the same way.
- **Alleles.** Reads with an allele that the reference lacks are lost more often than others, and more often than with bwa-mem2: [benchmarks](benchmarks.md#alleles-and-peaks).
- **Copies of a gene.** Do not compare copies such as SMN1 and SMN2 with `-q 0`. Reads that fit both equally well then nearly all go to one of them.
- **RNA, bisulfite, Hi-C, long reads and variant calling**, or anything that needs a BAM file.
- **Two species in one index**, to tell apart mixed human and mouse cells, is not possible.

## What to check

- **Cells.** If the number of cells in the log is not plausible, set `--min-cell-tss 4` or `--min-cell-fragments`. In samples with much free DNA the background can be called as cells.
- **Chloroplast.** Leave it out with `--exclude`, as its reads hide nuclear peaks, and name the mitochondrion with `--mito` if it has an unusual name.
- **Reference.** Use one without ALT or haplotype sequences. UCSC's `hg38.fa` and `hg19.fa` have them.
- **Signal of several samples.** The tracks are not scaled, and include chrM. Scale by the cuts in a common set of peaks, not by all cuts, which change with the share of
  chrM and of background. If accessibility may have changed everywhere, use a spike-in and `--keep-duplicates`.
- **Differential accessibility** needs biological replicates, each as a sample of its own. Parts of one sample are not replicates. Map all samples with the same program.
- **Quality figures** such as the fraction in peaks, NRF and the library size change with depth. Compare libraries at the same number of fragments.
- **Mapping quality** has few levels, mainly 0, 30 to 40, and 60, and is not an error rate.
