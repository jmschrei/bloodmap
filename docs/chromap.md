# Differences from chromap

bloodmap does what `chromap --preset atac` does, but it is not an exact copy. chromap 0.3.3 was used for all comparisons;
[benchmarks.md](benchmarks.md) says how many fragments the two share.

**What to change in a command**

| chromap | bloodmap |
|---|---|
| `chromap -i -r ref.fa -o ref.index` | `bloodmap index -r ref.fa -o ref.bloodmap` |
| `chromap --preset atac -x ref.index -r ref.fa` | `bloodmap map -x ref.bloodmap --shift 4,-5` |
| `--summary` | `--cell-qc` with barcodes, `--qc` without; the columns differ |
| `--remove-pcr-duplicates-at-bulk-level` | not available |
| SAM, TagAlign, pairs and PAF output; ChIP-seq and Hi-C presets; split alignment | not available |

**What differs in the output**

- Ends are not shifted unless `--shift` is given. Of a single read only the end that was cut is moved, and chromap moves both ends of forward
  reads.
- Without a whitelist, barcodes that repeat one base are dropped. At most one base of a barcode is corrected, or one per piece with lists of pieces.
- Adapter trimming also cuts tails of G, and errors near the 3' end of a mate count for less, so bloodmap places some pairs that chromap leaves out.
- The highest mapping quality is 40, not 60, for pairs that no two unique seeds place, which is 15 to 40% of the pairs written, depending on the library.
  `-q` above 40 drops them all.
- With `-q 0` the two agree less, because chromap picks at random among places that are equally good.
- The output does not depend on the number of threads.
- A truncated gzip file stops the run, unless it is BGZF and was cut between two blocks, which gives a note. chromap accepts some with single reads.
