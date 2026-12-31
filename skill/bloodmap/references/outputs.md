# Files

Names are those of `--outdir`. All positions are 0-based, half-open.

| File | Columns or content |
|---|---|
| `fragments.tsv.gz` (barcodes) | sequence, start, end, barcode, copies; with `.tbi` |
| `fragments.bed.gz` (bulk) | sequence, start, end, `N`, MAPQ, strand of read 1, copies; with `.tbi` |
| `reads.bed.gz` (single reads) | the same, a read per line |
| `peaks.narrowPeak` | narrowPeak; column 8 is -log10 p, column 9 is always -1, column 10 the summit from the start |
| `signal.fw` | figwig, cuts per base, raw counts, not normalized |
| `peak_matrix/` | `matrix.mtx.gz` (peaks by cells, counts of cuts), `features.tsv.gz`, `barcodes.tsv.gz` |
| `gene_matrix/` | the same per gene and the 2,000 bases before it; needs a GTF or GFF3 file as `--tss` |
| `cells.tsv` | a line per barcode with 10 fragments or more; `is_cell` is 1 for cells |
| `qc.json`, `report.html` | figures of the library; `references/quality.md` |
| `group_signal.fw`, `group_peaks/`, `group_counts.tsv` | per group; `sample_...` per sample |

- Copies are counted up to 255.
- Genome browsers do not read `.fw`. Ask for `--signal signal.bw`, or for both with `--signal signal.fw,signal.bw`. With
  `--outdir`, name the folder too: `--signal sample/signal.bw`.
- A failed run leaves older files as they were. Files ending in `.part` are from a killed run and can be deleted.

## Python

```python
import scanpy
cells = scanpy.read_10x_mtx("sample/peak_matrix", gex_only=False)
```

Without `gex_only=False` all peaks are dropped, as they are not genes.

```python
import figwig
signal = figwig.FigWigReader("sample/signal.fw")
counts = signal.sums(["chr1"], [1000000], [1001000])
```

`figwig fw2bw` turns a `.fw` file into bigWig files. figwig: `pip install figwig`.

## R

Signac takes `sample/fragments.tsv.gz` in `CreateFragmentObject`, with its `.tbi` beside it, and ArchR in `createArrowFiles`. Map with
`--shift 4,-5` for both. The names of cells must be those of the other object: `references/single-cell.md`, *Names of barcodes*.
