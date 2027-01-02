# bloodmap

[![PyPI Downloads](https://static.pepy.tech/personalized-badge/bloodmap?period=total&units=INTERNATIONAL_SYSTEM&left_color=BLACK&right_color=ORANGE&left_text=downloads)](https://pepy.tech/projects/bloodmap) [![CI](https://github.com/jmschrei/bloodmap/actions/workflows/ci.yml/badge.svg)](https://github.com/jmschrei/bloodmap/actions/workflows/ci.yml) [![Documentation Status](https://readthedocs.org/projects/bloodmap/badge/?version=latest)](https://bloodmap.readthedocs.io/en/latest/?badge=latest)

[[docs](https://bloodmap.readthedocs.io/en/latest/index.html)][[benchmarks](https://bloodmap.readthedocs.io/en/latest/benchmarks.html)][[release notes](https://bloodmap.readthedocs.io/en/latest/whats_new.html)]

> [!NOTE]
> bloodmap is based on optimizing [chromap](https://github.com/haowenz/chromap). If you use bloodmap, please cite the chromap paper: Zhang H, Song L, Wang X, et al. Fast alignment and preprocessing of chromatin profiles with Chromap. *Nature Communications* 12, 6566 (2021). https://doi.org/10.1038/s41467-021-26865-w

bloodmap maps bulk and single-cell ATAC-seq reads to fragments. The same run can also call peaks, write signal
tracks, count cuts per cell in peaks and genes, and report quality figures. It is a rewrite of the ATAC-seq part of
chromap in the [Blood](https://github.com/anomalyco/blood) language. Its output is close to chromap's but
[not identical](https://bloodmap.readthedocs.io/en/latest/chromap.html), and it has no ChIP-seq, Hi-C or BAM output. The
[limitations](https://bloodmap.readthedocs.io/en/latest/limitations.html) say when to use another tool.

<!-- headline -->

| Library | Threads | bloodmap | chromap | Faster |
|---|---|---|---|---|
| Bulk, 47 million pairs | 32 | **2.20 s, 6.2 GB** | 58 s, 22.9 GB | 26x |
| Bulk, 47 million pairs | 8 | **7.66 s, 6.1 GB** | 152 s, 22.6 GB | 20x |
| Single-cell, 60 million pairs | 32 | **2.00 s, 6.4 GB** | 56 s, 22.8 GB | 28x |
| Bulk, 483 million pairs | 32 | **18 s, 9.7 GB** | 454 s, 23.6 GB | 25x |
| Single-nucleus, 1.9 billion pairs | 32 | **80 s, 21.8 GB** | not run |  |

<!-- end -->

Times are from compressed reads to deduplicated fragments on two AMD EPYC 9575F
with the files already in memory. Peak calling, signal figwig writing, and quality figures add only 0.5 seconds to the first library.

## Why it is faster

On the first library, bloodmap uses 16 times less CPU time than chromap, and keeps 31 of 32 threads busy where chromap keeps 19.

- **Less work per read.** Longer seeds lead to fewer places in the genome, and more seeds are looked up only if the first ones leave doubt.
- **Bit operations.** Reads and genome are stored as bits, so 64 bases are compared at once.
- **Every step on all threads.** This includes decompressing BGZF files, sorting, and compressing the output.
- **Small data.** The hg38 index has 5.5 GB, against 12.3 GB for chromap's, and is used in place instead of loaded. A fragment takes 8 bytes.

Plain gzip files can only be decompressed by one thread each. The first library then takes 10 seconds, 6 times faster than chromap.
[How it works](https://bloodmap.readthedocs.io/en/latest/how_it_works.html) has the details.

## Other mappers

Time and memory are for the bulk library of 47 million pairs with 32 threads. Accuracy is the mean of 47 sets of simulated pairs: the
percentage of fragments reported at the right place and at a wrong one, with a mapping quality of at least 30. Adapters were trimmed by fastp for the
mappers that do not trim them; their times, but for Bowtie 2, are without that.

<!-- summary -->

| Mapper | Time | Memory | Right place | Wrong place |
|---|---|---|---|---|
| bloodmap | 2.20 s | 6.2 GB | 82.9% | 0.15% |
| chromap | 58 s | 22.9 GB | 77.7% | 0.13% |
| bwa-mem3 | 128 s | 31.2 GB | 84.5% | 0.39% |
| strobealign | 181 s | 26.9 GB | 78.9% | 0.36% |
| minimap2 | 253 s | 22.6 GB | 53.0% | 0.20% |
| bwa-mem2 | 367 s | 35.5 GB | 84.5% | 0.39% |
| Bowtie 2 | 605 s | 15.7 GB | 78.8% | 0.31% |

<!-- end -->

bwa-mem2 places more pairs right on average, and is the better choice for reads with many errors, long gaps or clusters of variants: with 5% errors it
places 83.7% of pairs right, and bloodmap 52.2%. For pairs of 250 bases these are 94.1% and 92.1%. The general mappers do not write
fragments, so their times include samtools. The [benchmarks](https://bloodmap.readthedocs.io/en/latest/benchmarks.html) have every library, every simulated set and the methods.

## Installation

```bash
pip install bloodmap
```

Or, with [uv](https://docs.astral.sh/uv/):

```bash
uv tool install bloodmap
```

It is a single program without dependencies, for Linux on x86-64. Mapping to the human genome needs 6 to 12 GB of memory for most libraries.

### Development install

This needs [Blood](https://github.com/anomalyco/blood) 0.0.23 and Clang 16 or newer.

```bash
git clone https://github.com/jmschrei/bloodmap.git
cd bloodmap
blood build bloodmap.main -o bloodmap
blood test
python3 tests/run.py ./bloodmap
```

## Claude Code Skill

bloodmap ships a [Claude Code](https://claude.com/claude-code) skill that teaches a coding agent to use it. It is only installed if you ask for it:

```bash
bloodmap skill --install
```

## Usage

#### Build an index

```bash
bloodmap index -r GRCh38_no_alt.fa -o hg38.bloodmap
```

This is done once per genome. Use a [reference without ALT sequences](https://bloodmap.readthedocs.io/en/latest/mapping.html#the-index).

#### Map a bulk library

```bash
bloodmap map -x hg38.bloodmap -1 R1.fq.gz -2 R2.fq.gz --shift 4,-5 --tss genes.gtf.gz --outdir sample
```

`--outdir` writes [fragments, peaks, signal, quality figures and a report](https://bloodmap.readthedocs.io/en/latest/outputs.html) into one folder. Fragments are not shifted
for Tn5 unless `--shift` is given. chromap, Cell Ranger and ENCODE use `4,-5`.

#### Map a single-cell library

```bash
bloodmap map -x hg38.bloodmap -1 R1.fq.gz -2 R3.fq.gz -b R2.fq.gz --chemistry 10x-atac \
	--barcode-whitelist list.txt --shift 4,-5 --tss genes.gtf.gz --outdir sample
```

This also writes matrices of cells by peaks and by genes. 10x ATAC, 10x multiome and SHARE-seq are built in, and
[other barcodes](https://bloodmap.readthedocs.io/en/latest/mapping.html#barcodes) can be described.

#### Start from fragments

```bash
bloodmap peaks -x hg38.bloodmap --fragments sample/fragments.tsv.gz --cell-groups clusters.tsv --outdir groups
```

This calls peaks and writes signal for each group of cells without mapping again. It also takes
[several samples or replicates](https://bloodmap.readthedocs.io/en/latest/fragments.html), and fragment files of other programs.

## Bibliography

Steps from each of these algorithms were included in bloodmap. The [full references](https://bloodmap.readthedocs.io/en/latest/bibliography.html) say which.

- Mapping: [chromap](https://doi.org/10.1038/s41467-021-26865-w), [minimizers](https://doi.org/10.1093/bioinformatics/bth408) and [winnowing](https://doi.org/10.1145/872757.872770), [BWA-MEM](https://arxiv.org/abs/1303.3997), [Bowtie 2](https://doi.org/10.1038/nmeth.1923), shift-and matching [without](https://doi.org/10.1145/135239.135243) and [with errors](https://doi.org/10.1145/135239.135244), [cutadapt](https://doi.org/10.14806/ej.17.1.200), [fastp](https://doi.org/10.1093/bioinformatics/bty560)
- Peaks and quality: [MACS](https://doi.org/10.1186/gb-2008-9-9-r137), [Savitzky-Golay smoothing](https://doi.org/10.1021/ac60214a047), ENCODE's [pipelines](https://doi.org/10.1101/2023.04.04.535623) and [guidelines](https://doi.org/10.1101/gr.136184.111), [Picard](https://broadinstitute.github.io/picard/) and the [Lander-Waterman equation](https://doi.org/10.1016/0888-7543(88)90007-9), [ArchR](https://doi.org/10.1038/s41588-021-00790-6), [AMULET](https://doi.org/10.1186/s13059-021-02469-x)
- Files: [BGZF](https://doi.org/10.1093/bioinformatics/btp352), [tabix](https://doi.org/10.1093/bioinformatics/btq671), [Huffman coding](https://doi.org/10.1109/JRPROC.1952.273898)

## License

MIT, see [LICENSE](LICENSE). The notices of chromap and MACS3 are in [THIRD-PARTY-NOTICES.md](THIRD-PARTY-NOTICES.md).
