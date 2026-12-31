# From chromap

| chromap | bloodmap |
|---|---|
| `chromap -i -r ref.fa -o index` | `bloodmap index -r ref.fa -o ref.bloodmap` |
| `chromap --preset atac -x index -r ref.fa -1 R1.fq.gz -2 R2.fq.gz -o out.bed` | `bloodmap map -x ref.bloodmap -1 R1.fq.gz -2 R2.fq.gz --shift 4,-5 -o out.bed` |
| `--Tn5-shift`, or `--preset atac` | `--shift 4,-5`. **Not the default** |
| `-r` when mapping | leave out |
| `--trim-adapters`, `--remove-pcr-duplicates`, `--remove-pcr-duplicates-at-cell-level`, `--low-mem`, `--BED` | leave out: always so |
| no `--remove-pcr-duplicates` | `--keep-duplicates` |
| `--summary` | `--cell-qc`, with other columns |
| `--remove-pcr-duplicates-at-bulk-level` | none |
| `--preset chip`, `--preset hic`, `--SAM`, `--TagAlign`, `--pairs`, `--split-alignment` | none: keep chromap |

`-1`, `-2`, `-b`, `-o`, `-t`, `-q`, `-e`, `-l`, `--barcode-whitelist`, `--read-format` and `--barcode-translate` have the same names.

## Differences in the result

- With the same shift, bloodmap has about 98 to 99% of chromap's fragments, and more of its own. A file is not byte-identical.
- MAPQ limits above 40 lose many good pairs: `references/map.md`.
- Only one wrong base of a barcode is corrected.
- Barcodes of one base alone, such as all G, are left out if there is no whitelist.
- For single reads on the forward strand, only the start is shifted.
