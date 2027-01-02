# Outputs

`--outdir FOLDER` writes the usual files at once:

| File | What it holds |
|---|---|
| `fragments.bed.gz`, with barcodes `fragments.tsv.gz`, of single reads `reads.bed.gz` | fragments, with a tabix index |
| `peaks.narrowPeak` | peaks |
| `signal.fw` | cuts at each base |
| `qc.json`, `report.html` | quality figures, and a web page of the main ones |
| `cells.tsv` | with barcodes: figures of each barcode |
| `peak_matrix/`, `gene_matrix/` | with barcodes: cuts per cell and peak, and per cell and gene if `--tss` is a GTF or GFF3 file |

The options for single files, such as `-o` and `--signal`, write only what is asked for. In all of these files a cut is an end of a fragment as it is
written, after `--shift`.

Text files are written as BGZF if their name ends in `.gz`. Files get their final names together at the end of a run, so a run that fails leaves older files as they were. A run that was
killed can leave files ending in `.part`, which can be deleted.

## Fragments

`-o` writes a line per fragment. Without barcodes this is BED with the mapping quality and strand, and with barcodes it is the fragment file that Signac, ArchR and
SnapATAC2 read. **For these, map with `--shift 4,-5`**, as they expect Cell Ranger's ends. The number of copies is at most 255. There is no BAM output.

## Peaks

`--call-peaks` does what `macs3 callpeak --nomodel --shift -75 --extsize 150 --keep-dup all -p 1e-5 --min-length 150 --max-gap 100` does with
the two ends of each fragment as reads, the second one on the reverse strand. With the same genome size and without chrM, the intervals were MACS3's on every library tried. 2-8% of
the summits differ. The q-value column holds -1.

- `--call-summits` writes a line per summit, `--max-peaks` keeps the peaks with the smallest p-values, and `--peak-pvalue` sets the threshold.
- `--genome-size` is 94% of the reference unless given.
- `--exclude blacklist.bed` ignores fragments with a cut in these regions. The fragment file keeps them, and in `--qc` the numbers and shares of fragments, duplicates
  and chrM, NRF, PBC1, PBC2, the library size, and the lengths and nucleosome figures still count them. **Use a blacklist for human and mouse**, as repeats that the
  reference holds too few copies of otherwise look like strong peaks.
- `--use-peaks peaks.bed` counts in given peaks instead, so that libraries can be compared.
- chrM makes no peaks and does not count for the fraction in peaks or TSS enrichment. It stays in the fragments and signal, unless `--exclude not-main` leaves it out. `--mito` names it
  where the usual names do not fit.
- **The chloroplast of plants counts like any other sequence.** Its many reads hide peaks and lower the TSS enrichment, so leave it out with `--exclude`, such as `--exclude blacklist.bed,Pt`. A note says so
  if it has a usual name.

## Signal

`--signal` writes the number of cuts at each base, not smoothed and not scaled. A name ending in `.fw` makes a [figwig](https://github.com/jmschrei/figwig)
file, one ending in `.bw` a bigWig for genome browsers, and `--signal a.fw,a.bw` both. `--signal-stranded` writes the starts and the
ends of fragments as two tracks. [Cherimoya](https://github.com/jmschrei/cherimoya) models are trained on this signal with `--shift 4,-4`.

## Cells

Outputs per cell hold the barcodes that are cells. A histogram of the barcodes by the logarithm of their fragments usually has two peaks, background and cells, and the
threshold is the lowest point between them. The log names it. If fewer than ten barcodes are above it, a few clumps of nuclei may hide the cells, and a threshold of 100 or more is
looked for below them; set `--min-cell-fragments` for a library of fewer than ten cells. If cells do not stand out, it is 1,000. If no barcode has that many, no matrix can be written, and the run ends with an error
although the other files are complete. `--min-cell-fragments` sets another one, and `--min-cell-tss` also asks for a TSS enrichment. In samples with much free DNA the background can be called as cells. The log has a note if more than
25,000 are found in this way. A higher `--min-cell-fragments` leaves the background out. `--min-cell-tss` does too, but also drops good cells of few fragments, as their enrichment is not known well. On 10x's
fragment file of 10,000 PBMCs this finds 99.8% of Cell Ranger ATAC's cells, and on one of a multiome library, where Cell Ranger ARC also uses the RNA, 93%.

- `--peak-matrix FOLDER` writes `matrix.mtx.gz`, `barcodes.tsv.gz` and `features.tsv.gz` as 10x does. `scanpy.read_10x_mtx(folder, gex_only=False)` reads them.
  With a name ending in `.fw` it is a figwig file with a track per cell.
- `--tile-matrix FOLDER` counts in 500-base stretches of the genome (`--tile-size`), to cluster cells before there are peaks. `--outdir` does not write it.
- `--gene-matrix FOLDER` counts in each gene and the 2,000 bases before it. If the file says which genes code for proteins, only these are used, here and for TSS enrichment.
- `--cell-signal FILE.fw` writes the cuts at each base in each cell.
- `--cell-qc FILE` has a line per barcode with at least 10 fragments, where `is_cell` is 1 for cells. With `--cell-groups` it has a line for each barcode of that file.

## Groups of cells

`--cell-groups FILE` has a barcode and its group per line, separated by a tab or a comma. The barcodes in it are then the cells of all outputs.

- `--group-signal FILE.fw` writes a track per group.
- `--group-peaks FOLDER` calls peaks in each group, and joins them where they overlap. The other outputs use the joined peaks.
- `--group-counts FILE` writes a table of cuts per peak and group, for DESeq2 or edgeR.

Clusters are usually known only after a first run. [fragments.md](fragments.md) shows how to start from its fragments.

## Quality figures

- **TSS enrichment** needs `--tss`: a GTF or GFF3 file, or a BED file of start sites. It is the cuts per base within 50 bases of start sites over those 1,900 to
  2,000 bases away. A cell with fewer than 20 cuts in those flanks is counted as if it had 20, as in ArchR.
- **Library size** in `--qc` is Picard's estimate from the duplicates. The report also shows how many fragments deeper sequencing would find, with a negative binomial
  model, because Picard's assumption finds too few for libraries of cells.
- **`nucleosome_signal`** is the number of fragments of 151 to 300 bases over that of fragments under 150, without chrM.
- **`multiplet_score`** follows AMULET. It is -log10 of the chance of at least so many places where a cell has more than two fragments over one base. It rises with the
  depth of a cell, so no fixed limit holds: in a PBMC library 24% of the cells were above 2, where under 1% should be doublets. Rank the cells by it, and remove no more than the share of doublets that
  the number of loaded cells lets expect.
  It needs deep libraries: it found 88% of simulated doublets at 21,500 fragments per cell, 67% at 6,500 and 6% at 2,200.
- For ENCODE's figures and limits, see [encode.md](encode.md).
