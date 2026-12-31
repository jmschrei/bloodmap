---
name: bloodmap
description: >-
  Map ATAC-seq and single-cell ATAC-seq reads with the `bloodmap` command, and make fragment files, peaks, signal tracks, cell
  matrices and quality reports. Use when going from ATAC FASTQ files to fragments or peaks; building a bloodmap index; choosing
  `--shift`, `--chemistry`, whitelist or other barcode options; calling peaks per cluster, sample or replicate from fragment files
  (also Cell Ranger's); following ENCODE's ATAC-seq settings; judging a library or its cells by TSS enrichment, FRiP, duplicates
  or `qc.json`; replacing chromap; loading bloodmap's output into scanpy, Signac or ArchR; or when bloodmap prints an error or
  note, or its output looks wrong. Not for ChIP-seq, Hi-C, RNA-seq or BAM output. Router skill: read the reference file for the
  task before running a command.
license: MIT
---

# bloodmap

| Command | From | To |
|---|---|---|
| `bloodmap index` | reference FASTA | index, once per genome |
| `bloodmap map` | FASTQ | fragments, and all outputs below |
| `bloodmap peaks` | fragment files | peaks, signal, matrices, quality figures; no mapping |

`bloodmap map --help` and the like list every option of a command. The files here hold what the help does not say.
Without these files, `bloodmap skill TOPIC` prints one: `bloodmap skill shift` prints `references/shift.md`.

## Rules for every run

1. **Decide on `--shift`.** The default moves nothing. Files for Signac, ArchR or anything that expects Cell Ranger's or chromap's
   fragments need `--shift 4,-5`. Other uses: `references/shift.md`. Tell the user which shift was used.
2. **For single cells give `-b`.** Without it the run succeeds as bulk, without a warning: `fragments.bed.gz` with `N` in column 4
   instead of `fragments.tsv.gz` with barcodes. Map again.
3. **Index a reference without ALT sequences.**
4. **Read what the run prints.** Lines that begin with `Note:` name wrong inputs that do not stop the run.
5. **Map pairs once.** `bloodmap peaks` makes everything but the fragments again from the fragment file, in seconds, with the same
   options as `bloodmap map` for peaks, signal, matrices and quality. Single reads have to be mapped again.
6. Give each run an `--outdir` of its own. A second run replaces the files of the first.

## Tasks

| To | Read |
|---|---|
| build, check or copy an index; choose a reference | `references/index.md` |
| map bulk libraries, paired or single reads | `references/map.md` |
| map single-cell or multiome libraries, find the barcodes, choose cells | `references/single-cell.md` |
| choose `--shift` | `references/shift.md` |
| call peaks from fragments, per cluster, sample or replicate | `references/peaks.md` |
| follow ENCODE's ATAC-seq pipeline | `references/encode.md` |
| know a file's columns, get a track for a genome browser, or load a file in Python or R | `references/outputs.md` |
| judge a library or cells from `qc.json` or `cells.tsv` | `references/quality.md` |
| turn a chromap command into a bloodmap command | `references/from-chromap.md` |

## Symptoms

| If | Read |
|---|---|
| a line begins with `bloodmap:` or `Note:` | `references/errors.md` |
| few reads are mapped, or few fragments are written | `references/errors.md`, *Few fragments* |
| no peaks, too many peaks, or tall peaks in repeats | `references/peaks.md`, *Number of peaks* |
| too few or too many cells | `references/single-cell.md`, *Cells* |
| fragments are 4 or 5 bases off those of another tool | `references/shift.md` |
| a barcode is not found in another tool's table | `references/single-cell.md`, *Names of barcodes* |
| a run is slow, or hardly advances | `references/index.md`, *Memory and disk* |

## Use another tool for

BAM or SAM output, ChIP-seq, Hi-C, RNA, long reads, variant calls or counts per allele, IDR, and clustering of cells.
