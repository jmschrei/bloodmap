# ENCODE's pipeline

This command follows the settings of [ENCODE's ATAC-seq pipeline](https://github.com/ENCODE-DCC/atac-seq-pipeline):

	bloodmap map -x hg38.bloodmap -1 R1.fq.gz -2 R2.fq.gz -o fragments.bed.gz \
		--call-peaks peaks.narrowPeak --shift 4,-5 --peak-pvalue 0.01 --peak-merge-max-length 101 --genome-size 2.7e9 \
		--call-summits --max-peaks 300000 --exclude not-main,blacklist.bed.gz \
		--qc qc.json --tss tss.bed.gz --regions promoter=prom.bed.gz,enhancer=enh.bed.gz

- `--peak-merge-max-length` is the read length, here 101. `--qc` reports it as `read_length`.
- `--exclude not-main` leaves out all sequences but the main chromosomes, and chrM too.
- `2.7e9` is what `hs` means in MACS2. bloodmap's own `hs` is the number of MACS3, 2,913,022,398.

The peaks are close to the pipeline's but not the same. The pipeline aligns with Bowtie 2 and keeps reads with up to four places, and it
removes peaks in the blacklist after calling, where bloodmap leaves out fragments with a cut in it before.

`--qc` writes the pipeline's figures: NRF, PBC1 and PBC2 (without chrM), Picard's estimate of the library size, the share of chrM,
nucleosome figures, TSS enrichment, the fraction of cuts in peaks and in each file of `--regions`. ENCODE's own shares are of reads, not cuts, and
`tss_enrichment_encode`, which follows ENCODE's definition, was 15 to 32% lower than the value on ENCODE's portal for four libraries, such as 8.9 and 13.0. A library a little
below a limit for it can pass in ENCODE's pipeline. It needs the
length of the reads, so `bloodmap peaks` does not compute it.

`encode_checks` compares them with ENCODE's limits, for bulk libraries on hg38 and mm10 only. The TSS limits hold for RefSeq start sites. The
limit for the fraction in peaks was set for peaks that passed ENCODE's replicate checks, so the many peaks of the command above pass it easily. Shallow libraries also
pass the limits for NRF, PBC1 and PBC2 whatever their quality, and depth itself is not checked.

For peaks that replicates agree on, see [fragments.md](fragments.md).
