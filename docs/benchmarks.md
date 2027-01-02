# Benchmarks

All numbers on this page and in the README are of the released program, bloodmap 0.1.0, on a server with two AMD EPYC 9575F (128 cores, 256 threads) and 1 TB of memory.
The other programs are chromap 0.3.3, Bowtie 2 2.5.5, bwa-mem2 2.3, bwa-mem3 0.18.0, strobealign 0.20.0 and minimap2 2.31, with fastp 1.3.7.

## Time and memory

A time is that of the whole command, from reads to deduplicated fragments with a mapping quality of at least 30. This includes loading the index, which is much of the time of small libraries.

- bloodmap and chromap ran one after another. The server is shared, and other jobs used some 15% of its CPUs.
- Times of bloodmap are medians of three runs, and those of chromap means of two, except on the deepest library, which chromap mapped once. The other mappers ran once, on earlier days on the same machine; for most of these runs other jobs of the benchmark used up to 64 of its 256 CPUs.
- Read files and indexes were in memory before the runs (the page cache), on a local disk.
- Reads were compressed as BGZF, which bloodmap decompresses with all threads. One library was also measured as plain gzip, where decompression is what bloodmap waits for.
- Memory is the highest that was seen for all processes of a command together, including the pages of an index that they map.
- The general mappers do not write fragments, so their output went through samtools (fixmate, sort, markdup and view) and awk while they ran, with up to 26 more
  threads. Here only Bowtie 2 got reads trimmed by fastp, and its time includes that. This is a common way to run them, but not the fastest one possible.

**Against chromap**

<!-- chromap -->

| Library | Threads | bloodmap | chromap | Ratio | bloodmap, memory | chromap, memory |
|---|---|---|---|---|---|---|
| bulk ATAC-seq, HCT116, 4M pairs of 101 | 32 | 0.32 s | 13 s | 41.7x | 5.8 GB | 20.1 GB |
| DNase-seq, K562, 20M pairs of 36 | 32 | 0.74 s | 21 s | 27.8x | 5.8 GB | 20.4 GB |
| bulk ATAC-seq, dendritic cells, 32M pairs of 50 | 32 | 1.29 s | 33 s | 25.3x | 6.0 GB | 21.5 GB |
| bulk ATAC-seq, HCT116, 47M pairs of 101 | 32 | 2.20 s | 58 s | 26.2x | 6.2 GB | 22.9 GB |
| bulk ATAC-seq, HCT116, 47M pairs of 101 | 8 | 7.66 s | 152 s | 19.9x | 6.1 GB | 22.6 GB |
| the same, as plain gzip | 32 | 10 s | 57 s | 5.7x | 6.8 GB | 22.7 GB |
| STARR-seq input, K562, 20M pairs of 150 | 32 | 1.58 s | 66 s | 41.7x | 6.0 GB | 22.8 GB |
| bulk ATAC-seq, A549, 72M single reads of 51 | 32 | 4.71 s | 58 s | 12.2x | 6.5 GB | 20.0 GB |
| bulk ATAC-seq, heart, 483M pairs of 101 | 32 | 18 s | 454 s | 25.2x | 9.7 GB | 23.6 GB |
| 10x multiome, PBMC, 4M pairs | 32 | 0.30 s | 11 s | 38.8x | 5.9 GB | 20.4 GB |
| 10x scATAC-seq, PBMC, 60M pairs | 32 | 2.00 s | 56 s | 27.8x | 6.4 GB | 22.8 GB |
| 10x scATAC-seq, PBMC, 60M pairs | 8 | 6.67 s | 124 s | 18.6x | 6.2 GB | 22.7 GB |

<!-- end -->

**All mappers, 32 threads**

<!-- mappers -->

| Mapper | bulk ATAC-seq, HCT116, 4M pairs of 101 | DNase-seq, K562, 20M pairs of 36 | bulk ATAC-seq, dendritic cells, 32M pairs of 50 | bulk ATAC-seq, HCT116, 47M pairs of 101 | STARR-seq input, K562, 20M pairs of 150 | bulk ATAC-seq, A549, 72M single reads of 51 |
|---|---|---|---|---|---|---|
| bloodmap | 0.32 s, 6 GB | 0.74 s, 6 GB | 1.29 s, 6 GB | 2.20 s, 6 GB | 1.58 s, 6 GB | 4.71 s, 6 GB |
| chromap | 13 s, 20 GB | 21 s, 20 GB | 33 s, 22 GB | 58 s, 23 GB | 66 s, 23 GB | 58 s, 20 GB |
| bwa-mem3 | 9.52 s, 23 GB | 43 s, 45 GB | 64 s, 38 GB | 128 s, 31 GB | 79 s, 30 GB | 76 s, 36 GB |
| strobealign | 25 s, 16 GB | 84 s, 24 GB | 106 s, 28 GB | 181 s, 27 GB | 99 s, 29 GB | 138 s, 26 GB |
| minimap2 | 29 s, 15 GB | 56 s, 24 GB | 115 s, 23 GB | 253 s, 23 GB | 158 s, 22 GB | 108 s, 24 GB |
| bwa-mem2 | 44 s, 28 GB | 130 s, 57 GB | 187 s, 48 GB | 367 s, 36 GB | 270 s, 36 GB | 184 s, 45 GB |
| Bowtie 2 | 52 s, 8 GB | 145 s, 15 GB | 242 s, 15 GB | 605 s, 16 GB | 751 s, 16 GB | 221 s, 15 GB |

<!-- end -->

**The deepest libraries of ENCODE**

These have the most reads of all released bulk and single-nucleus ATAC-seq libraries on the ENCODE portal on 2026-12-31. Except for the bulk library with 32 threads,
runs went beside others on the same machine. That matters most for writing the 49 GB of single-nucleus fragments: with five such runs at once, 8 threads took 5.2 minutes. The barcodes were used without a list of known ones.

<!-- deep -->

| Library | Pairs | Threads | Runs | Time | Memory |
|---|---|---|---|---|---|
| bulk ATAC-seq, ENCLB758OFF, 2x101 | 483M | 8 | 5 | 61 s | 9.4 GB |
| bulk ATAC-seq, ENCLB758OFF, 2x101 | 483M | 32 | 3 | 18 s | 9.7 GB |
| single-nucleus ATAC-seq, ENCLB815ROW, 2x50 | 1,854M | 1 | 3 | 30.9 min | 19.7 GB |
| single-nucleus ATAC-seq, ENCLB815ROW, 2x50 | 1,854M | 8 | 3 | 4.3 min | 20.1 GB |
| single-nucleus ATAC-seq, ENCLB815ROW, 2x50 | 1,854M | 32 | 5 | 80 s | 21.8 GB |

<!-- end -->

**With peaks, signal, quality figures and, for cells, the matrix of peaks, 32 threads**

<!-- everything -->

| Library | Fragments alone | All outputs |
|---|---|---|
| bulk ATAC-seq, HCT116, 47M pairs of 101 | 2.20 s, 6.2 GB | 2.73 s, 6.2 GB |
| 10x scATAC-seq, PBMC, 60M pairs | 2.00 s, 6.4 GB | 3.22 s, 7.2 GB |

<!-- end -->

**CPU time**

The CPU time of all threads together, from the same runs with 32 threads. [How it works](how_it_works.md) explains the difference.

<!-- work -->

| Library | bloodmap | chromap | Ratio |
|---|---|---|---|
| bulk ATAC-seq, HCT116, 4M pairs of 101 | 8 s | 102 s | 13x |
| DNase-seq, K562, 20M pairs of 36 | 22 s | 214 s | 10x |
| bulk ATAC-seq, dendritic cells, 32M pairs of 50 | 40 s | 529 s | 13x |
| bulk ATAC-seq, HCT116, 47M pairs of 101 | 68 s | 1,095 s | 16x |
| the same, as plain gzip | 78 s | 1,104 s | 14x |
| STARR-seq input, K562, 20M pairs of 150 | 48 s | 1,385 s | 29x |
| bulk ATAC-seq, A549, 72M single reads of 51 | 157 s | 579 s | 4x |
| bulk ATAC-seq, heart, 483M pairs of 101 | 571 s | 10,054 s | 18x |
| 10x multiome, PBMC, 4M pairs | 7 s | 65 s | 10x |
| 10x scATAC-seq, PBMC, 60M pairs | 66 s | 935 s | 14x |

<!-- end -->

## Accuracy on simulated reads

Each cell is the percentage of all simulated pairs that were written at the right place, and the percentage written at a wrong place. A place is right if both ends are within
10 bases of the truth. Pairs with a mapping quality under 30 are not written and count as neither. Mapping qualities do not mean the same in each program, so another threshold would give other numbers.

Inputs have 0.5 or 2 million pairs with 0.2% substitutions unless said otherwise.

Where a fragment is shorter than its reads, they run into the adapter. bloodmap and chromap trim pairs themselves. For the other mappers fastp trimmed the pairs
(`-Q -l 20`, with `-g` for the two inputs with poly-G tails). Without it, bwa-mem3 places 59.9% of the pairs of 250 bases right,
and 94.1% with it. In the tables of single reads, of inputs without a right place, and of alleles and peaks, only Bowtie 2
of these mappers got trimmed reads. Where a fragment is shorter than the longer of two unequal mates, fastp cuts that mate to the length of the shorter one, not to that of the fragment.
This costs bwa-mem2, bwa-mem3 and minimap2 accuracy in the inputs with mates of 28 and 91 and of 36 and 101 bases:
without trimming, bwa-mem3 places 91.1% and 92.0% right there.
strobealign ran the trimmed pairs of 200 bases with its index for reads of 150.

**Summary**

<!-- top -->

|  | bloodmap | chromap | Bowtie 2 | bwa-mem2 | bwa-mem3 | strobealign | minimap2 |
|---|---|---|---|---|---|---|---|
| 50-base pairs | 91.5 / 0.02 | 90.6 / 0.01 | 90.4 / 0.03 | 91.4 / 0.00 | 91.4 / 0.00 | 87.5 / 0.07 | 64.1 / 0.02 |
| 100-base pairs | 93.0 / 0.01 | 90.0 / 0.00 | 88.6 / 0.01 | 93.6 / 0.00 | 93.6 / 0.00 | 92.0 / 0.10 | 78.5 / 0.07 |
| qualities of real reads | 89.2 / 0.02 | 84.1 / 0.02 | 87.1 / 0.04 | 90.9 / 0.05 | 90.9 / 0.05 | 87.3 / 0.09 | 54.4 / 0.04 |
| repeats | 82.2 / 0.04 | 79.6 / 0.02 | 78.3 / 0.04 | 80.3 / 0.01 | 80.3 / 0.01 | 75.7 / 0.23 | 56.0 / 0.08 |
| gaps of 1 to 8 bases | 93.0 / 0.09 | 83.6 / 0.24 | 82.8 / 1.44 | 94.8 / 0.61 | 94.8 / 0.61 | 94.1 / 0.19 | 94.3 / 0.11 |
| 5% errors | 52.2 / 0.06 | 51.5 / 0.22 | 60.6 / 0.13 | 83.7 / 1.43 | 83.7 / 1.43 | 72.1 / 0.71 | 5.5 / 0.03 |
| mean of 47 inputs | 82.9 / 0.15 | 77.7 / 0.13 | 78.8 / 0.31 | 84.5 / 0.39 | 84.5 / 0.39 | 78.9 / 0.36 | 53.0 / 0.20 |

<!-- end -->

**All inputs**

<!-- accuracy -->

**Pairs drawn evenly from hg38**

|  | bloodmap | chromap | Bowtie 2 | bwa-mem2 | bwa-mem3 | strobealign | minimap2 |
|---|---|---|---|---|---|---|---|
| 28 bases | 80.4 / 0.31 | 83.8 / 0.04 | 89.4 / 0.35 | 86.2 / 0.04 | 86.2 / 0.04 | 78.8 / 0.09 | 0.0 / 0.00 |
| 30 bases | 86.5 / 0.19 | 84.8 / 0.04 | 90.1 / 0.28 | 87.1 / 0.03 | 87.1 / 0.03 | 80.5 / 0.06 | 0.0 / 0.00 |
| 32 bases | 88.6 / 0.02 | 85.7 / 0.04 | 90.6 / 0.23 | 87.8 / 0.02 | 87.8 / 0.02 | 81.9 / 0.06 | 0.0 / 0.00 |
| 36 bases, half of them from repeats | 69.8 / 0.05 | 68.4 / 0.10 | 74.2 / 0.41 | 68.4 / 0.03 | 68.4 / 0.03 | 54.2 / 0.14 | 0.7 / 0.00 |
| 40 bases | 90.5 / 0.03 | 89.1 / 0.03 | 91.1 / 0.10 | 90.0 / 0.01 | 90.0 / 0.01 | 82.3 / 0.05 | 12.4 / 0.00 |
| 50 bases | 91.5 / 0.02 | 90.6 / 0.01 | 90.4 / 0.03 | 91.4 / 0.00 | 91.4 / 0.00 | 87.5 / 0.07 | 64.1 / 0.02 |
| 75 bases | 92.4 / 0.01 | 90.8 / 0.00 | 89.4 / 0.01 | 92.9 / 0.00 | 92.9 / 0.00 | 91.1 / 0.10 | 78.0 / 0.05 |
| 100 bases | 93.0 / 0.01 | 90.0 / 0.00 | 88.6 / 0.01 | 93.6 / 0.00 | 93.6 / 0.00 | 92.0 / 0.10 | 78.5 / 0.07 |
| 200 bases | 92.6 / 0.02 | 86.7 / 0.00 | 86.8 / 0.01 | 94.1 / 0.00 | 94.1 / 0.00 | 91.7 / 0.14 | 77.9 / 0.11 |
| 250 bases | 92.1 / 0.03 | 82.9 / 0.00 | 86.3 / 0.01 | 94.1 / 0.00 | 94.1 / 0.00 | 91.5 / 0.15 | 77.6 / 0.13 |
| mates of 28 and 91 bases | 90.4 / 0.11 | 87.6 / 0.01 | 90.2 / 0.16 | 89.7 / 0.02 | 89.7 / 0.02 | 83.7 / 0.08 | 46.8 / 0.03 |
| mates of 36 and 101 bases | 91.8 / 0.01 | 89.1 / 0.01 | 90.5 / 0.08 | 91.1 / 0.01 | 91.1 / 0.01 | 86.4 / 0.06 | 49.3 / 0.03 |
| cut to 36 to 101 bases | 94.0 / 0.01 | 92.2 / 0.01 | 91.3 / 0.01 | 93.9 / 0.01 | 93.9 / 0.01 | 90.6 / 0.05 | 86.4 / 0.02 |
| 50 bases, fragments of 40 to 2,000 | 92.6 / 0.01 | 91.8 / 0.01 | 91.5 / 0.03 | 92.3 / 0.01 | 92.3 / 0.01 | 86.6 / 0.05 | 37.5 / 0.04 |
| 100 bases, fragments of 40 to 2,000 | 94.3 / 0.01 | 92.0 / 0.00 | 89.9 / 0.01 | 94.3 / 0.00 | 94.3 / 0.00 | 92.4 / 0.05 | 47.1 / 0.10 |
| fragments shorter than their reads | 88.2 / 0.04 | 85.6 / 0.01 | 84.4 / 0.02 | 89.7 / 0.00 | 89.7 / 0.00 | 86.6 / 0.22 | 44.4 / 0.09 |

**Real qualities and mixtures**

|  | bloodmap | chromap | Bowtie 2 | bwa-mem2 | bwa-mem3 | strobealign | minimap2 |
|---|---|---|---|---|---|---|---|
| errors and lengths of four real libraries | 89.2 / 0.02 | 84.1 / 0.02 | 87.1 / 0.04 | 90.9 / 0.05 | 90.9 / 0.05 | 87.3 / 0.09 | 54.4 / 0.04 |
| all faults at once | 86.0 / 0.16 | 75.2 / 0.19 | 73.9 / 0.12 | 87.3 / 0.80 | 87.3 / 0.80 | 84.3 / 0.55 | 67.9 / 0.17 |
| bad 3' ends and poly-G tails | 92.9 / 0.02 | 52.3 / 0.00 | 83.2 / 0.25 | 94.6 / 0.33 | 94.6 / 0.33 | 90.9 / 2.23 | 91.9 / 0.02 |
| after duplicate removal | 91.4 / 0.08 | 90.5 / 0.07 | 88.2 / 0.06 | 91.4 / 0.02 | 91.4 / 0.02 | 86.5 / 0.10 | 59.2 / 0.03 |
| after duplicate removal, in cells | 91.3 / 0.07 | 90.5 / 0.08 | 88.1 / 0.07 | 91.4 / 0.01 | 91.4 / 0.01 | 86.4 / 0.11 | 59.0 / 0.05 |

**Repeats**

|  | bloodmap | chromap | Bowtie 2 | bwa-mem2 | bwa-mem3 | strobealign | minimap2 |
|---|---|---|---|---|---|---|---|
| unique seeds | 99.8 / 0.00 | 99.7 / 0.00 | 99.0 / 0.00 | 99.8 / 0.00 | 99.8 / 0.00 | 98.1 / 0.00 | 73.4 / 0.01 |
| near copies elsewhere | 80.8 / 0.05 | 77.6 / 0.02 | 82.3 / 0.01 | 88.1 / 0.00 | 88.1 / 0.00 | 76.8 / 0.06 | 32.7 / 0.06 |
| one mate repeats | 78.6 / 0.05 | 68.2 / 0.02 | 70.9 / 0.01 | 74.0 / 0.02 | 74.0 / 0.02 | 42.7 / 0.09 | 24.6 / 0.12 |
| both mates repeat | 5.4 / 0.20 | 3.0 / 0.12 | 7.0 / 0.31 | 4.9 / 0.01 | 4.9 / 0.01 | 1.4 / 0.84 | 0.2 / 0.02 |
| 150 bases, half of them from repeats | 83.7 / 0.05 | 73.2 / 0.00 | 65.9 / 0.01 | 84.6 / 0.00 | 84.6 / 0.00 | 81.3 / 0.19 | 79.7 / 0.07 |
| classes of repeats, 50 bases | 82.2 / 0.04 | 79.6 / 0.02 | 78.3 / 0.04 | 80.3 / 0.01 | 80.3 / 0.01 | 75.7 / 0.23 | 56.0 / 0.08 |
| classes of repeats, 100 bases | 86.4 / 0.03 | 82.8 / 0.00 | 75.4 / 0.01 | 85.8 / 0.00 | 85.8 / 0.00 | 83.2 / 0.24 | 81.1 / 0.25 |
| microsatellites and satellites | 61.9 / 0.20 | 46.2 / 0.00 | 41.1 / 0.05 | 61.9 / 0.23 | 61.9 / 0.23 | 58.3 / 1.21 | 54.4 / 0.48 |
| chrM and its nuclear copies | 89.1 / 0.06 | 78.6 / 0.02 | 58.6 / 0.01 | 78.2 / 0.03 | 78.2 / 0.03 | 65.2 / 0.04 | 53.7 / 0.02 |

**Differences from the reference**

|  | bloodmap | chromap | Bowtie 2 | bwa-mem2 | bwa-mem3 | strobealign | minimap2 |
|---|---|---|---|---|---|---|---|
| 5% errors | 52.2 / 0.06 | 51.5 / 0.22 | 60.6 / 0.13 | 83.7 / 1.43 | 83.7 / 1.43 | 72.1 / 0.71 | 5.5 / 0.03 |
| 0 to 10% errors, 50 bases | 64.4 / 0.04 | 64.4 / 0.13 | 66.4 / 0.06 | 81.5 / 1.33 | 81.5 / 1.33 | 73.0 / 0.69 | 28.4 / 0.02 |
| 0 to 10% errors, 100 bases | 67.5 / 0.03 | 55.8 / 0.00 | 67.2 / 0.17 | 87.9 / 2.42 | 87.9 / 2.42 | 78.8 / 1.07 | 51.3 / 0.20 |
| gaps of 1 to 8 bases | 93.0 / 0.09 | 83.6 / 0.24 | 82.8 / 1.44 | 94.8 / 0.61 | 94.8 / 0.61 | 94.1 / 0.19 | 94.3 / 0.11 |
| gaps of 1 to 40 bases | 72.5 / 1.25 | 45.8 / 1.54 | 72.2 / 8.31 | 88.5 / 6.71 | 88.5 / 6.71 | 90.9 / 3.21 | 89.8 / 4.53 |
| 3 to 8 substitutions close together | 90.0 / 0.02 | 82.6 / 0.00 | 83.3 / 0.09 | 94.6 / 0.50 | 94.6 / 0.50 | 93.0 / 0.32 | 89.1 / 0.45 |
| 1 to 6% N | 87.5 / 0.02 | 82.0 / 0.01 | 79.6 / 0.01 | 95.0 / 0.01 | 95.0 / 0.01 | 91.5 / 0.62 | 56.6 / 0.02 |
| another human genome, 50 bases | 84.1 / 1.42 | 83.5 / 1.22 | 83.1 / 0.64 | 84.8 / 1.37 | 84.8 / 1.37 | 81.0 / 0.96 | 62.2 / 0.47 |
| another human genome, 100 bases | 86.9 / 1.88 | 84.5 / 1.31 | 82.1 / 0.36 | 87.4 / 2.18 | 87.4 / 2.18 | 86.6 / 1.53 | 86.1 / 1.33 |

**Other genomes, 50 bases**

|  | bloodmap | chromap | Bowtie 2 | bwa-mem2 | bwa-mem3 | strobealign | minimap2 |
|---|---|---|---|---|---|---|---|
| mouse | 87.6 / 0.04 | 86.6 / 0.03 | 86.0 / 0.04 | 86.9 / 0.03 | 86.9 / 0.03 | 83.2 / 0.07 | 61.7 / 0.03 |
| fly | 86.4 / 0.02 | 84.8 / 0.01 | 84.3 / 0.02 | 84.9 / 0.00 | 84.9 / 0.00 | 82.8 / 0.00 | 62.6 / 0.02 |
| worm | 94.8 / 0.01 | 93.7 / 0.00 | 92.6 / 0.01 | 93.7 / 0.01 | 93.7 / 0.01 | 91.3 / 0.01 | 69.5 / 0.07 |
| arabidopsis | 95.4 / 0.01 | 93.9 / 0.00 | 92.2 / 0.00 | 93.9 / 0.00 | 93.9 / 0.00 | 91.4 / 0.00 | 69.5 / 0.02 |
| rice | 84.7 / 0.06 | 80.6 / 0.01 | 78.1 / 0.02 | 80.1 / 0.01 | 80.1 / 0.01 | 74.3 / 0.05 | 58.1 / 0.04 |
| soybean | 83.1 / 0.09 | 78.5 / 0.05 | 74.2 / 0.05 | 77.5 / 0.01 | 77.5 / 0.01 | 68.7 / 0.03 | 55.1 / 0.04 |
| maize | 55.7 / 0.19 | 48.9 / 0.13 | 47.1 / 0.18 | 46.2 / 0.01 | 46.2 / 0.01 | 35.2 / 0.08 | 28.4 / 0.02 |
| barley | 64.1 / 0.15 | 60.5 / 0.11 | 58.5 / 0.20 | 57.9 / 0.00 | 57.9 / 0.00 | 46.0 / 0.08 | 35.1 / 0.02 |

**Single reads**

|  | bloodmap | chromap | Bowtie 2 | bwa-mem2 | bwa-mem3 | strobealign | minimap2 |
|---|---|---|---|---|---|---|---|
| 36 bases | 53.2 / 0.35 | 48.8 / 0.18 | 55.0 / 0.24 | 46.7 / 0.02 | 46.7 / 0.02 | 39.1 / 0.66 | 0.0 / 0.00 |
| 50 bases | 87.5 / 0.07 | 80.4 / 0.01 | 88.3 / 0.08 | 82.5 / 0.00 | 82.5 / 0.00 | 75.2 / 0.14 | 12.4 / 0.00 |
| 100 bases | 92.3 / 0.05 | 56.3 / 0.00 | 89.8 / 0.01 | 89.4 / 0.00 | 89.4 / 0.00 | 85.1 / 0.09 | 80.4 / 0.01 |
| 50 bases, 5% errors | 34.4 / 0.33 | 49.9 / 0.32 | 51.9 / 0.26 | 59.7 / 0.27 | 59.7 / 0.27 | 51.1 / 4.26 | 1.4 / 0.02 |
| near copies elsewhere | 76.9 / 0.15 | 21.3 / 0.03 | 83.5 / 0.10 | 21.8 / 0.01 | 21.8 / 0.01 | 2.3 / 0.07 | 14.1 / 0.02 |
| another human genome, 100 bases | 85.8 / 1.84 | 81.1 / 0.70 | 83.0 / 0.54 | 84.4 / 0.98 | 84.4 / 0.98 | 81.4 / 1.06 | 83.9 / 1.38 |

**No right place exists**

|  | bloodmap | chromap | Bowtie 2 | bwa-mem2 | bwa-mem3 | strobealign | minimap2 |
|---|---|---|---|---|---|---|---|
| mouse reads | 0.0 / 0.23 | 0.0 / 0.59 | 0.0 / 0.28 | 0.0 / 7.84 | 0.0 / 7.84 | 0.0 / 4.54 | 0.0 / 0.03 |
| chimeras | 0.0 / 0.01 | 0.0 / 0.00 | 0.0 / 40.62 | 0.0 / 32.49 | 0.0 / 32.49 | 0.0 / 38.85 | 0.0 / 46.23 |
| human sequence that hg38 lacks | 0.0 / 4.79 | 0.0 / 6.57 | 0.0 / 2.25 | 0.0 / 22.13 | 0.0 / 22.13 | 0.0 / 12.70 | 0.0 / 5.49 |

<!-- end -->

## Alleles and peaks

In the first input every fragment of 50 bases was simulated twice, with the allele of hg38 and with that of a person of the 1000 Genomes Project. In the second,
fragments were drawn around 1,500 planted peaks, 600 of them in transposable elements and duplications, and MACS3 called peaks from the output of every mapper in the same way.
The error of the signal is the sum of the cuts that planted peaks have too many or too few of, as a percentage of the true ones.

<!-- others_measured -->

|  | bloodmap | chromap | Bowtie 2 | bwa-mem2 | bwa-mem3 | strobealign | minimap2 |
|---|---|---|---|---|---|---|---|
| Fragments with the allele of hg38; 50% is without bias | 53.1% | 52.9% | 54.5% | 51.0% | 51.0% | 52.6% | 61.8% |
| Pairs of alleles of which only one was found | 11.4% | 10.6% | 16.2% | 3.7% | 3.7% | 10.9% | 30.5% |
| Planted peaks that MACS3 finds | 99.9% | 99.2% | 98.9% | 99.2% | 99.2% | 98.6% | 97.9% |
| Error of the signal in peaks | 3.9% | 5.9% | 8.2% | 5.3% | 5.3% | 11.8% | 34.5% |

<!-- end -->

## Agreement with chromap on real libraries

A fragment is its chromosome, start, end and barcode, after the filter for mapping quality and the removal of duplicates, with `--shift 4,-5`.

<!-- agreement -->

| Library | of chromap's fragments, in bloodmap | of bloodmap's fragments, in chromap |
|---|---|---|
| bulk ATAC-seq, HCT116, 4M pairs of 101 | 99.1% | 90.5% |
| DNase-seq, K562, 20M pairs of 36 | 96.3% | 92.4% |
| bulk ATAC-seq, dendritic cells, 32M pairs of 50 | 98.6% | 96.9% |
| bulk ATAC-seq, HCT116, 47M pairs of 101 | 99.2% | 93.4% |
| STARR-seq input, K562, 20M pairs of 150 | 99.5% | 93.9% |
| bulk ATAC-seq, A549, 72M single reads of 51 | 92.9% | 85.5% |
| 10x multiome, PBMC, 4M pairs | 98.9% | 98.0% |
| 10x scATAC-seq, PBMC, 60M pairs | 97.8% | 98.0% |

<!-- end -->
