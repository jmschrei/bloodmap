# Index

```bash
bloodmap index -r ref.fa -o ref.bloodmap
bloodmap index --check-index -x ref.bloodmap
```

- One index serves all read lengths, paired and single reads, bulk and single cells.
- The FASTA can be plain or gzipped. Mapping does not need it again.
- The index is bloodmap's own format. An index of chromap, or of an older bloodmap, has to be built again.

## Reference

| Genome | Use |
|---|---|
| hg38 | NCBI's `GCA_000001405.15_GRCh38_no_alt_analysis_set`, not UCSC's `hg38.fa` |
| hg19 | UCSC's `hg19.fa` without the sequences that have `_hap` in their names, and with chrY:10,001-2,649,520 and chrY:59,034,050-59,363,566 masked with N, as chrX has them too |
| others | the primary assembly, without ALT or HLA sequences |

With ALT sequences, reads from the regions they repeat fit several places and are dropped at the default MAPQ of 30: nearly all of the
MHC is lost. Building prints a note that begins `sequences are ALT or HLA sequences`; stop there and get another reference.

Names of sequences must agree between the index and every other file (`--tss`, `--exclude`, `--use-peaks`): `chr1` and `1` differ.

## Memory and disk

| Step for hg38 | Memory |
|---|---|
| building | about 8 GB |
| mapping | about 6 GB, 10 to 12 GB for some 500 million pairs, 22 GB for 1.9 billion |
| `bloodmap peaks` | about 2 GB |

- Keep the index (5.5 GB for hg38) on a local disk. From a network disk each run takes seconds longer.
- With less memory than the index needs, a run stops. In a Slurm job ask for 16 GB, or for 32 GB with more than a billion pairs. `--force` goes on and can take hours.
- `cp` leaves the index slower to read until it leaves the page cache. Copy with `dd if=ref.bloodmap of=copy.bloodmap bs=64M`.
