# `--shift A,B`

A is added to the start and B to the end of each fragment, once, in all outputs of the run. Cuts, from which peaks, signal and counts are
made, are the first and the last base of the fragment as written. The default is `0,0`.

| The output is for | `bloodmap map` |
|---|---|
| Signac, ArchR, or beside files of Cell Ranger or chromap | `--shift 4,-5` |
| ENCODE's ATAC-seq settings | `--shift 4,-5` |
| training a model on base-resolution signal, both strands together | `--shift 4,-4`, which puts the cuts of both strands on the same base |
| a tool that shifts by itself; its manual says so | none |
| DNase-seq | none |

If the user has named no use, take `4,-5` for ATAC-seq and say so. Before training a model, ask how its other data were shifted.

## From fragment files

`bloodmap peaks` takes the ends in the file as they are, and `--shift` **adds** to what was done before.

| Ends in the file | Cuts wanted | `bloodmap peaks` |
|---|---|---|
| 4,-5 (Cell Ranger, chromap, or `--shift 4,-5`) | 4,-5 | none |
| 4,-5 | 4,-4 | `--shift 0,1` |
| 4,-5 | not moved | `--shift -4,5` |
| not moved | 4,-5 | `--shift 4,-5` |

- Giving `--shift 4,-5` twice moves ends by 8 and -10. Nothing warns of it.
- A file does not say how it was shifted. `qc.json` of the `bloodmap map` run that made it does, under `settings`; that of
  `bloodmap peaks` has only the shift added in that run.
- Two files with different shifts cannot be compared base by base, nor their duplicates removed together.

## Two shifts from one library

One run has one shift. For peaks at 4,-5 and a training track at 4,-4, map with `--shift 4,-5`, then make the track from the fragments with
`bloodmap peaks --shift 0,1 --signal track.bw`.

## Single reads

Only the end where the read was cut moves: the start of a forward read by A, the end of a reverse read by B. chromap moves both ends of a
forward read.
