# Single cells

```bash
bloodmap map -x ref.bloodmap -1 R1.fq.gz -2 R3.fq.gz -b R2.fq.gz --chemistry 10x-atac --barcode-whitelist barcodes.txt \
	--shift 4,-5 --tss genes.gtf.gz --outdir sample
```

For multiome use `--chemistry 10x-multiome` and the ATAC list, and to match the RNA, `--barcode-translate`: *Names of barcodes*.

## Which file holds what

Look at the length of the first reads of each file; names differ between ways of demultiplexing.

| Length | Holds | Option |
|---|---|---|
| 8 or 10 | sample index | leave out |
| 16, or 24 (10x multiome with its spacer) | barcode | `-b` |
| the two others | mates | `-1`, `-2` |

From 10x these are usually `R1`, `R3` as mates, `R2` as barcode, `I1` as sample index. **`-2` is then R3, not R2.** With some
demultiplexers the barcode is `I2` and the mates are `R1`, `R2`.

## Kits

| `--chemistry` | Barcode |
|---|---|
| `10x-atac` | first 16 bases |
| `10x-multiome` | last 16 bases, after a spacer of 8 if the reads have it: right for all multiome data |
| `share-seq` | three pieces of 8 in an index read of 99 bases |

Other kits: `--read-format bc:0:15`, with first and last base from 0, both included. Pieces are joined: `bc:15:22,bc:53:60,bc:91:98`.
A final `:-` takes the reverse complement.

## Whitelist

- Not included. For 10x use the list of the kit from Cell Ranger: `737K-cratac-v1.txt` for ATAC, and for multiome the **ATAC** list of
  `737K-arc-v1.txt`, not the one for RNA, which has the same name. They are in folders named `barcodes` under `lib/python/` of its installation. For
  multiome, `per_barcode_metrics.csv` of a Cell Ranger ARC run also has both barcodes. Gzipped lists work.
- With a list, one wrong base is corrected and the direction is found by itself.
- Without one, wrong barcodes stay as cells of few fragments, and reverse complements are not noticed.

## Names of barcodes

| Other data | Difference |
|---|---|
| Cell Ranger ATAC and ARC | their barcodes end in `-1`; bloodmap's do not. `--cell-groups` ignores a final `-1`, other tools do not |
| RNA of a 10x multiome library | RNA and ATAC barcodes of a cell differ. Row i of the RNA list belongs to row i of the ATAC list |

To write the barcodes of Cell Ranger ARC, those of the RNA with `-1`, give a table of new and old barcodes, new first:

	paste <(zcat rna/737K-arc-v1.txt.gz | sed 's/$/-1/') <(zcat atac/737K-arc-v1.txt.gz) > translate.tsv

and add `--barcode-translate translate.tsv`. For Cell Ranger ATAC, whose list has one column, put the same barcode in both. All outputs,
and `--cell-groups`, then use the new names.

## Cells

Outputs per cell hold barcodes with enough fragments. The limit is found from the library, and the log names it. For a library
or sample of fewer than ten cells, set `--min-cell-fragments`, as the background can else be taken for cells. If cells do not stand
out, 1000 is used, and a note says so. If no barcode has so many, as in a small test library, the matrices are not written and the run ends
with an error, but the other files are complete. Then run `bloodmap peaks` on the fragments with one of the options below; do not map
again. Look at the plot of ranks in `report.html` before changing the limit.

| To | Add |
|---|---|
| set the limit | `--min-cell-fragments 1000` |
| also ask for TSS enrichment | `--min-cell-tss 4`, with `--tss` |
| take cells from another tool | `--cell-groups cells.txt`, a barcode per line; with a second column of groups also peaks per group |

Peaks come from all barcodes, not only from cells.

## Next steps

1. Cluster in another tool, from `peak_matrix/`, from `--tile-matrix FOLDER`, or from `fragments.tsv.gz`.
2. Call peaks per cluster: `references/peaks.md`, *Clusters*. If clusters are known before mapping, as from the RNA, give
   `--cell-groups` to `bloodmap map` and leave out the second run.
