# Mapping reads

`bloodmap map --help` lists every option. This page explains the ones whose effect is not obvious.

## The index

	bloodmap index -r hg38.fa -o hg38.bloodmap

The index is built once per genome from a FASTA file, which can be plain, gzipped or BGZF. The index of hg38 has 5.5 GB, and building it takes
7.8 GB of memory on 8 threads. It holds the reference, so mapping does not read the FASTA. chromap's indexes cannot be used.

**Use a reference without ALT sequences.** For hg38 this is NCBI's `GCA_000001405.15_GRCh38_no_alt_analysis_set`, not UCSC's `hg38.fa`. UCSC's `hg19.fa` has
such sequences too, with names like `chr6_apd_hap1`, and the regions shared by chrX and chrY unmasked:
mask chrY:10,001-2,649,520 and chrY:59,034,050-59,363,566 with N. Reads
from a region that an ALT sequence repeats fit two places and are dropped: on 4 million pairs of HCT116 this lost 99.6% of the fragments in the
MHC and 2.9% of all fragments. The same happens where chrX and chrY share sequence, unless that part of chrY is masked, as it is in the
`no_alt` set. `bloodmap index` prints a note in both cases.

- Mapping needs memory for the whole index, about 6 to 12 GB in all for hg38 and most libraries, and stops at once if there is less, also when a job scheduler sets the limit. `--force` tries
  all the same, which can take hours.
- Keep the index on a local disk. Reading it from a network file system can add seconds to a run.
- `cp` can make a copy that maps more slowly, because the kernel then holds it in small pages. `dd if=... of=... bs=64M` avoids this.
- Every mapping run compares the index with its checksums. `bloodmap index --check-index -x hg38.bloodmap` does only that.

## Read files

- Reads are FASTQ or FASTA, plain, gzipped or BGZF. `-1 -` reads standard input. Several lanes are separated by commas.
- Each pipe, as in `-1 <(zcat a.gz) -2 <(zcat b.gz)`, needs a program of its own that writes to it. One program that fills two pipes, such as `samtools fastq -1 pipe1 -2 pipe2`, can wait for ever.
- **BGZF is much faster than plain gzip**, because only one thread can decompress a plain gzip file. Lanes are decompressed side by side.
  `bgzip` converts a file.
- The two reads of a pair and their barcode must have the same name, up to a final number such as `/1` or `.1`. A run stops where they differ, unless `--force` is given.
- Fragments can have at most 2,000 bases (`-l`). Reads under 30 bases are dropped unless `--min-read-length` is lower; under 24 bases none map. The log says how many were dropped.
  With reads this short many fragments are lost: of simulated pairs of 25 bases bloodmap placed 50% right and chromap 82%. From 30 bases on bloodmap places more.
- Only the first 255 bases of a read are used.

**Adapters** are trimmed by default. In pairs they are found by the overlap of the mates, so raw and trimmed reads both work. For single reads
bloodmap looks for the Illumina, Nextera and small RNA adapters in the first 250,000 reads and cuts the most common one, if at least one read in 1,000 has it. `--adapter SEQ` names
one, which is needed for reads from a pipe, and `--adapter none` leaves reads as they are. In pairs, a tail of 8 or more G, which NextSeq and NovaSeq write
where the signal ran out, is cut too.

**Duplicates** are removed, within each cell if there are barcodes. `--keep-duplicates` keeps them.

**The Tn5 shift** is not applied unless asked for. `--shift 4,-5` is what chromap, Cell Ranger and ENCODE use, and `--shift 4,-4` centers both cuts on the same
base. The first number is added to the start of a fragment and the second to its end. Of a single read only the end that was cut is moved.
Peaks, signal and all counts use the shifted ends.

## Barcodes

	bloodmap map -x hg38.bloodmap -1 R1.fq.gz -2 R3.fq.gz -b R2.fq.gz --chemistry 10x-atac --barcode-whitelist list.txt \
		--shift 4,-5 --outdir sample

Files from 10x are usually named `R1` and `R3` for the mates and `R2` for the barcode.

- `--chemistry` says where the barcode is in the reads of `-b`: `10x-atac` (the first 16 bases), `10x-multiome` (the last 16, behind a spacer
  of 8) or `share-seq` (three pieces of 8 in an index read of 99). For other kits, `--read-format` gives the first and last base of each piece, counted
  from 0, such as `bc:15:22,bc:53:60,bc:91:98`. A final `:-` takes the reverse complement. Barcodes can have up to 32 bases.
- `--barcode-whitelist` takes the kit's list, which bloodmap does not include. Cell Ranger has them: `737K-cratac-v1.txt` for ATAC, and the ATAC version of
  `737K-arc-v1.txt` for multiome, not the RNA one. For barcodes in pieces it can be a list of pieces, or a list for each piece, separated by commas.
- One wrong base is corrected where one known barcode clearly fits best. With lists of pieces this is one base per piece.
- Barcodes are written without Cell Ranger's final `-1`. `--barcode-translate` writes other names, such as those of the RNA of a multiome cell.
- With a list, barcodes that were sequenced as reverse complements are noticed and turned. If fewer than 5% of the first barcodes are in the
  list either way, the run stops, unless `--force` is given.
- Without a list, barcodes that hold an N, repeat one base or were cut short are dropped. The log says how many.

## Limits

- **Samples that differ from the reference** lose fragments. Of simulated pairs of 50 bases from fly genomes, 86% were placed right without
  differences, 79% with 2% of the bases changed and 50% with 5%, where bwa-mem2 places 77%.
- **Allele-specific work** needs another mapper or a correction. With 50-base reads, the allele that the reference lacks is lost in 3.3% of cases
  for a substitution and in half of them for a deletion of 12 bases. bwa-mem2 loses 0.2% and 31%.
- **Gaps near a cut:** an insertion or deletion within 4 bases of the end of a fragment often moves that end by a base or more.
- **Single reads** need a seed of 24 bases without an error. Of reads of 50 bases with one error, about one in eight is lost.
- A genome can have just under 4.29 billion bases, counting 65,536 more for each sequence, so wheat does not fit.
