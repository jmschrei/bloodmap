# bloodmap

bloodmap maps bulk and single-cell ATAC-seq reads to fragments. The same run can call peaks, count cuts in cells, write signal tracks and report quality figures.

It is based on optimizing [chromap](https://github.com/haowenz/chromap). **If you use bloodmap, please cite the chromap paper**: Zhang H, Song L, Wang X, et al. Fast alignment
and preprocessing of chromatin profiles with Chromap. *Nature Communications* 12, 6566 (2021). https://doi.org/10.1038/s41467-021-26865-w

## Installation

	pip install bloodmap

or `uv tool install bloodmap`. It is a single program without dependencies, for Linux on x86-64 CPUs from about 2009 on (x86-64-v2).

## First steps

	bloodmap index -r GRCh38_no_alt.fa -o hg38.bloodmap
	bloodmap map -x hg38.bloodmap -1 R1.fq.gz -2 R2.fq.gz --shift 4,-5 --tss genes.gtf.gz --outdir sample

[Mapping reads](mapping.md) explains the index, barcodes and options, and [Outputs](outputs.md) what is in the folder `sample`. `bloodmap map --help` lists every option.

```{toctree}
:maxdepth: 1
:caption: User guide

mapping
outputs
fragments
encode
chromap
limitations
```

```{toctree}
:maxdepth: 1
:caption: Reference

how_it_works
benchmarks
bibliography
development
whats_new
```
