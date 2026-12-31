# Mapping bulk libraries

```bash
bloodmap map -x ref.bloodmap -1 R1.fq.gz -2 R2.fq.gz --shift 4,-5 --tss genes.gtf.gz --outdir sample -t 16
```

Without `--outdir`, name each file: `-o`, `--call-peaks`, `--signal`, `--qc`, `--report`.

## What always happens

- Fragments up to 2,000 bases are kept (`-l`), with a MAPQ of 30 or more (`-q`).
- Duplicates are removed. `--keep-duplicates` keeps them, for pairs and single reads; `duplicates` and `nrf` are then `null`.
- Adapters are trimmed. For pairs they are found by the overlap of the mates; do not trim before.
- Reads are taken as ATAC-seq. DNase-seq works the same way without a shift.

## Choices

| Case | Do |
|---|---|
| several lanes | `-1 L1_R1.fq.gz,L2_R1.fq.gz -2 L1_R2.fq.gz,L2_R2.fq.gz`, in the same order, or a quoted pattern `-1 'L*_R1.fq.gz'` |
| single reads | leave out `-2`. The output is `reads.bed.gz`: one read per line, not a fragment |
| single reads with an unusual adapter, or from a pipe | `--adapter SEQ`. From a pipe no adapter is looked for |
| single reads that are not to be trimmed | `--adapter none`. The log still says which adapter it saw. For pairs, trimming cannot be turned off |
| reads under 30 bases | `--min-read-length 24`, the lowest that maps |
| a higher MAPQ is asked for | do not set `-q` above 40: it drops 15 to 40% of the pairs, nearly all of them right |

- A plain gzip file is decompressed by one thread, which then limits the run. Files from `bgzip` use all threads.
- Mates must have the same names in the same order. A run stops where they differ.
