# Bibliography

Steps from each of these algorithms were included in bloodmap. If a step matters for your work, please cite its paper too.

## Mapping

- **chromap**, for the overall strategy, mapping quality, trimming by the overlap of mates, barcode correction, and sorting and removing duplicates: Zhang H, Song L, Wang X, Cheng H, Wang C, Meyer CA, Liu T, Tang M, Aluru S, Yue F, Liu XS, Li H. Fast alignment and preprocessing of
  chromatin profiles with Chromap. *Nature Communications* 12, 6566 (2021). https://doi.org/10.1038/s41467-021-26865-w
- **Minimizers and winnowing**, for keeping one seed per window of the genome: Roberts M, Hayes W, Hunt BR, Mount SM, Yorke JA. Reducing storage requirements for
  biological sequence comparison. *Bioinformatics* 20, 3363 (2004). https://doi.org/10.1093/bioinformatics/bth408. Schleimer S, Wilkerson DS, Aiken A. Winnowing: local
  algorithms for document fingerprinting. *SIGMOD* 76 (2003). https://doi.org/10.1145/872757.872770
- **BWA-MEM** and **Bowtie 2**, for lowering the quality of a mate that was found near its partner if it fits almost as well elsewhere: Li H. Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. arXiv:1303.3997 (2013).
  https://arxiv.org/abs/1303.3997. Langmead B, Salzberg SL. Fast gapped-read alignment with Bowtie 2. *Nature Methods* 9, 357 (2012). https://doi.org/10.1038/nmeth.1923
- **Shift-and matching**, with and without errors, for finding adapters and mates with bit operations: Baeza-Yates R, Gonnet GH. A new approach to text searching.
  *Communications of the ACM* 35(10), 74 (1992). https://doi.org/10.1145/135239.135243. Wu S, Manber U. Fast text searching: allowing errors. *Communications of the ACM* 35(10), 83 (1992). https://doi.org/10.1145/135239.135244
- **cutadapt**, for the rule by which adapters are cut from single reads: Martin M. Cutadapt removes adapter sequences from high-throughput sequencing reads. *EMBnet.journal* 17, 10
  (2011). https://doi.org/10.14806/ej.17.1.200
- **fastp**, for trimming tails of G: Chen S, Zhou Y, Chen Y, Gu J. fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics* 34, i884 (2018).
  https://doi.org/10.1093/bioinformatics/bty560

## Peaks and quality figures

- **MACS**, for calling peaks and summits: Zhang Y, Liu T, Meyer CA, et al. Model-based analysis of ChIP-Seq (MACS). *Genome Biology* 9, R137 (2008). https://doi.org/10.1186/gb-2008-9-9-r137
- **Savitzky-Golay smoothing**, used by MACS to find summits: Savitzky A, Golay MJE. Smoothing and differentiation of data by simplified least squares procedures. *Analytical Chemistry* 36, 1627 (1964).
  https://doi.org/10.1021/ac60214a047
- **The ENCODE pipelines**, for library complexity, TSS enrichment, the limits of quality figures and peaks that replicates agree on: Hitz BC, Lee J-W, Jolanki O, et al. The ENCODE Uniform Analysis Pipelines. bioRxiv 2023.04.04.535623 (2023).
  https://doi.org/10.1101/2023.04.04.535623. Landt SG, Marinov GK, Kundaje A, et al. ChIP-seq guidelines and practices of the ENCODE and modENCODE consortia. *Genome Research* 22, 1813 (2012).
  https://doi.org/10.1101/gr.136184.111
- **Picard**, for the size of the library: Picard Toolkit. Broad Institute (2019). https://broadinstitute.github.io/picard/. It solves the equation of Lander ES, Waterman MS. Genomic mapping by
  fingerprinting random clones: a mathematical analysis. *Genomics* 2, 231 (1988). https://doi.org/10.1016/0888-7543(88)90007-9
- **ArchR**, for the TSS enrichment of single cells: Granja JM, Corces MR, Pierce SE, et al. ArchR is a scalable software package for integrative single-cell chromatin accessibility analysis.
  *Nature Genetics* 53, 403 (2021). https://doi.org/10.1038/s41588-021-00790-6
- **AMULET**, for finding barcodes that hold two cells: Thibodeau A, Eroglu A, McGinnis CS, et al. AMULET: a novel read count-based method for effective multiplet detection from single
  nucleus ATAC-seq data. *Genome Biology* 22, 252 (2021). https://doi.org/10.1186/s13059-021-02469-x

## Files

- **BGZF and tabix**, for compressed fragments and their index: Li H, Handsaker B, Wysoker A, et al. The Sequence Alignment/Map format and SAMtools. *Bioinformatics* 25, 2078 (2009).
  https://doi.org/10.1093/bioinformatics/btp352. Li H. Tabix: fast retrieval of sequence features from generic TAB-delimited files. *Bioinformatics* 27, 718 (2011).
  https://doi.org/10.1093/bioinformatics/btq671
- **Huffman coding**, for writing them: Huffman DA. A method for the construction of minimum-redundancy codes. *Proceedings of the IRE* 40, 1098 (1952).
  https://doi.org/10.1109/JRPROC.1952.273898
