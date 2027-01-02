# Peaks from fragments

```bash
bloodmap peaks -x ref.bloodmap --fragments fragments.tsv.gz --call-peaks peaks.narrowPeak --exclude blacklist.bed.gz
```

- Fragment files of bloodmap, chromap or Cell Ranger work, sorted or not, gzipped or not. They must be of pairs: files of single reads give
  only a note, and wrong peaks.
- Do not repeat the shift the file already has: `references/shift.md`, *From fragment files*.
- Peaks are those of `macs3 callpeak --nomodel --shift -75 --extsize 150 --keep-dup all -p 1e-5`. There are no q-values: column 9 is -1.

## Clusters

```bash
bloodmap peaks -x ref.bloodmap --fragments fragments.tsv.gz --cell-groups clusters.tsv --outdir clusters_out
```

`clusters.tsv` has a barcode and a group per line, cut by a tab or a comma; a header line does no harm. It writes for each group a track in `group_signal.fw`, peaks in
`group_peaks/`, and a column in `group_counts.tsv`; `peaks.narrowPeak` and the matrix then use the joined peaks of all groups.
For genome browsers, `figwig fw2bw clusters_out/group_signal.fw -o bigwigs` writes a bigWig per group (`pip install figwig`).
Call peaks this way after clustering: peaks of all cells together miss those of small groups.

## Samples

```bash
bloodmap peaks -x ref.bloodmap --fragments control=a.bed.gz,treated=b.bed.gz --outdir samples_out
```

- `sample_counts.tsv` has whole counts per joined peak and sample, for DESeq2 or edgeR.
- **Files without names are one library:** a fragment in two of them is removed as a duplicate. Name the files of different libraries.
- With barcodes the sample's name comes first, as in `treated_ACGT...`, also in the list for `--cell-groups`.

## Replicates

```bash
bloodmap peaks -x ref.bloodmap --fragments rep1=a.bed.gz,rep2=b.bed.gz --replicated-peaks --call-peaks replicated.narrowPeak --qc qc.json
```

Keeps peaks that two replicates share, by ENCODE's overlap rule; IDR is not computed. `replicates` in `qc.json` has the ratios and a verdict.

## The same peaks for all libraries

```bash
bloodmap peaks -x ref.bloodmap --fragments fragments.tsv.gz --use-peaks peaks.bed --peak-matrix matrix
```

The peaks of `--use-peaks` must not overlap. Merge them first, for example with `bedtools merge`.

## Number of peaks

| Problem | Do |
|---|---|
| tall peaks in repeats, human or mouse | `--exclude` with ENCODE's blacklist: `ENCFF356LFX` for hg38, `ENCFF999QPV` for mm10 |
| peaks on scaffolds | `--exclude not-main,blacklist.bed.gz` |
| too many | `--peak-pvalue 1e-7`, or `--max-peaks` |
| nearly none | read `mapped_reads` and `tss_enrichment` in `qc.json`. An enrichment near 1 means no signal at genes: report that. `--peak-pvalue 0.01` then gives noise |
| none on chrM | by intention. `--mito none` treats it like other sequences |
| a line per summit wanted | `--call-summits` |

`--exclude` also acts on signal, matrices, TSS enrichment and shares of cuts, not on `-o`, the numbers and shares of fragments, duplicates and chrM, NRF, PBC1, PBC2, the library size or the lengths. Leave it out for a track to train a model on, which would else have
holes.
