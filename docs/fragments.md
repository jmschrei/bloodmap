# Starting from fragments

`bloodmap peaks` makes every output that comes from cuts from a fragment file, without mapping again. The file can come from bloodmap or from another program, such as
Cell Ranger.

	bloodmap peaks -x hg38.bloodmap --fragments fragments.tsv.gz --call-peaks peaks.narrowPeak --peak-matrix peaks/

- Files are text, gzipped or BGZF, and need not be sorted. Lines hold a sequence, start, end, barcode and count. Bulk files have three fields, or
  a strand as bloodmap writes them. In a file with four or five columns, the fourth is taken for a barcode.
- They must come from paired reads. A file of single reads, such as ENCODE's tagAlign, gives wrong peaks and usually a note. BEDPE files are refused.
- **Ends are used as they are in the file**, and `--shift` moves them further. Most fragment files, such as Cell Ranger's, are already shifted by 4,-5. For those,
  `--shift 0,1` gives the cuts of 4,-4, and `--shift -4,5` gives the ends of the reads.
- Several files separated by commas are one library, so a fragment that is in two of them is a duplicate, unless `--keep-duplicates` is given.
- Figures that need the reads, such as adapters, are null in `--qc`.

## Groups of cells

	bloodmap peaks -x hg38.bloodmap --fragments sample/fragments.tsv.gz --cell-groups clusters.tsv --tss genes.gtf.gz --outdir sample_groups

`clusters.tsv` has a barcode and its group per line, such as the clusters of a first analysis. This writes the usual files, and also
`group_signal.fw`, `group_peaks/` and `group_counts.tsv`. Peaks are called in each group, and `peaks.narrowPeak` holds them joined where they overlap. Use another folder than that of the first run, whose files it would replace. The options are explained in
[outputs.md](outputs.md#groups-of-cells).

## Several samples

	bloodmap peaks -x hg38.bloodmap --fragments control=a.bed.gz,treated=b.bed.gz --outdir both

A name before a `=` makes a file a sample. Duplicates are removed within a sample. `signal.fw` and `qc.json` are of all samples together.
Peaks are called in each sample and joined where they overlap: `sample_peaks/` holds those of each, `peaks.narrowPeak` the joined ones, and `sample_counts.tsv` the cuts of
each sample in the joined ones. `sample_signal.fw` has a track per sample. With barcodes, the name of the sample is put before each barcode, as in
`treated_ACGT...`, also in the file of `--cell-groups`.

## Peaks that replicates agree on

	bloodmap peaks -x hg38.bloodmap --fragments rep1=a.bed.gz,rep2=b.bed.gz --replicated-peaks --call-peaks peaks.narrowPeak --qc qc.json

`--replicated-peaks` follows the overlap rule of ENCODE's pipeline. Peaks are called on all fragments together, and one is kept if half of it, or half of
the other, overlaps a peak of each of two parts: two replicates, or two random halves of all fragments. The larger of the two sets is written, as
ENCODE's optimal set. `--qc` has the rescue and self-consistency ratios with ENCODE's verdict. IDR is not computed.
