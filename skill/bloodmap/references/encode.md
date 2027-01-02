# ENCODE's ATAC-seq settings

bloodmap has no preset for them. For each replicate, with the read length, here 101, as `--peak-merge-max-length`:

```bash
bloodmap map -x ref.bloodmap -1 R1.fq.gz -2 R2.fq.gz -o rep1.bed.gz --shift 4,-5 \
	--call-peaks rep1.narrowPeak --peak-pvalue 0.01 --peak-merge-max-length 101 --call-summits --max-peaks 300000 \
	--genome-size 2.7e9 --exclude not-main,blacklist.bed.gz \
	--qc rep1.json --tss tss.bed.gz --signal rep1.bw
```

Then the peaks that replicates share. The files hold the shift already, so there is none here:

```bash
bloodmap peaks -x ref.bloodmap --fragments rep1=rep1.bed.gz,rep2=rep2.bed.gz --replicated-peaks \
	--call-peaks replicated.narrowPeak --peak-pvalue 0.01 --peak-merge-max-length 101 --call-summits --max-peaks 300000 \
	--genome-size 2.7e9 --exclude not-main,blacklist.bed.gz --qc replicated.json
```

| Setting | Note |
|---|---|
| `--peak-pvalue 0.01` | loose by design, for the comparison of replicates. Do not use the peaks of one replicate as a final set |
| `--peak-merge-max-length` | the longest read; `read_length` under `settings` in `qc.json` has it |
| `--genome-size 2.7e9` | human, as in MACS2; `hs` stands for another number here. For mouse 1.87e9 |
| `--exclude` | blacklists: `references/peaks.md`, *Number of peaks*. Peaks, TSS enrichment and shares of cuts then leave out scaffolds, chrM and the blacklist; NRF, PBC1, PBC2, the library size and the nucleosome figures leave out chrM only, and the numbers of fragments and duplicates nothing |
| `--tss` | the limits for TSS enrichment are for ENCODE's RefSeq sites, `ENCFF493CCB` for hg38. A GTF gives other numbers |

## What differs from the pipeline

- It aligns with Bowtie 2 and keeps reads with up to four places; bloodmap keeps those with one.
- It removes peaks in the blacklist after calling; here cuts there are left out before.
- `fraction_in_peaks` and `--regions` count cuts, ENCODE counts reads.
- IDR is not computed.

Say so when results are reported as "ENCODE's settings". `encode_checks` in `qc.json` has verdicts for bulk hg38 and mm10 only.
