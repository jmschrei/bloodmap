# Messages

A message after `bloodmap:` stopped the run, and no output was written unless it says that the other outputs are complete. A `Note:` did not
stop it.

## Index and references

| Message | Do |
|---|---|
| `is not an index of this program` | `-x` was given a FASTA, or an index of another program: build one |
| `is damaged; build it again or get another copy` | copy again and run `bloodmap index --check-index -x FILE` |
| `sequences are ALT or HLA sequences` | use another reference: `references/index.md` |
| `chrX and chrY both hold the regions that they share` | the same |
| `ask for more, or try all the same with --force` | too little memory. Ask the scheduler for more; do not add `--force` |

## Reads

| Message | Do |
|---|---|
| `of the reads were mapped. Is the index of the right genome` | *Few fragments* below |
| `Number of reads left out as` | if many: reads under 30 bases are dropped. `--min-read-length 24` maps them, but chromap finds more of them |
| `the input files hold different numbers of records` | a file is cut short, or lanes are in another order in `-1`, `-2` and `-b` |
| `is given both as first and as second reads` | correct `-1` and `-2` |
| `is damaged or truncated` | download the file again; check its size or checksum |
| `no end marker of BGZF in` | many complete files lack it, all of ENCODE's among them; a file cut exactly between two blocks does too: compare the number of reads, of sequences of a reference or of fragments, or the checksum, with the source |
| `this program writes BED, not alignments` | there is no BAM output |
| `inputs are pipes. Each needs a program of its own` | one program that writes two named pipes, such as `samtools fastq -1 p1 -2 p2`, can make the run wait for ever: write files instead |
| `is a plain gzip file, which only one thread can decode` | harmless. `bgzip` the files if they are mapped often |

`--force` goes on where names of mates differ. Use it only if the user knows that the files belong together: the result is wrong otherwise.

## Barcodes

| Message | Do |
|---|---|
| `less than 5% of the barcodes are in the whitelist` | the list of another kit (for multiome the RNA list instead of ATAC), a wrong `--chemistry`, or `-b` is not the barcode file. Do not add `--force` |
| `the barcodes match the whitelist as reverse complements` | harmless |
| `the reads of -b are too short for` | `-b` names the sample index, or the kit is wrong |
| `so there is nothing to write to`, `the other outputs are complete` | no barcode is a cell, so matrices are missing, and the exit code is 1: `references/single-cell.md`, *Cells* |
| `more cells than most libraries hold` | background may have been called as cells: look at the fragments in `cells.tsv`, then set `--min-cell-fragments` |
| `do not stand out from the background` | look at the ranks in `report.html`, then set `--min-cell-fragments` |

## Peaks and files

| Message | Do |
|---|---|
| `no fragment is on a sequence of the index` | the file and the index name chromosomes differently, `1` and `chr1`, or are of different genomes |
| `names sequences that are not in the index` | `chr1` and `1`: rename in the BED or GTF file |
| `reach over an end of their sequence and were left out` | the index is of another genome or assembly |
| `they look like single reads, as in tagAlign files` | `bloodmap peaks` needs fragments of pairs: map the reads instead |
| `peaks overlap at` | merge the BED file first |
| `no sequence of the index has a usual name of chrM` | `--mito NAME`, or harmless if the reference has none |
| `has a name of the chloroplast` | add that name to `--exclude`, after a comma if it has a value: its reads hide nuclear peaks |
| `fragments were left out, as --shift` | harmless if few |
| `unknown option --preset` | an option of chromap: `references/from-chromap.md` |

## Few fragments

Fewer than another tool: first ask whether both numbers are after the removal of duplicates, which chromap does only with `--preset atac` or
`--remove-pcr-duplicates`, and whether they count fragments or reads. Then read the counts the run printed, in this order:

| Low number | Reason |
|---|---|
| `Number of mapped reads` | wrong genome; `-2` is the barcode file (10x: R2 is the barcode, R3 the second mate); mates in another order |
| `Number of uniquely mapped reads`, mapped is fine | ALT sequences in the reference, or a library of repeats |
| fragments, mapped is fine | duplicates (`duplicate_rate`), or `-q` above 40 |
| barcodes left out | sequencing of the barcode failed |
