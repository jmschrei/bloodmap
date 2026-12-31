# How it works

bloodmap follows chromap's strategy: look up a few seeds of each read, compare the read with the genome where they lead, and keep pairs that fit one place clearly
better than any other. The speed comes from doing less work for each read and from keeping all threads busy.

On 47 million pairs with 32 threads, chromap 0.3.3 uses 1,095 seconds of CPU time and bloodmap 68, which is 16 times less. chromap keeps 19 of the 32 threads busy on
average, and bloodmap 31. Together these make the run 26 times faster. The [benchmarks](benchmarks.md) have the other libraries.

## Why it is faster

- **Fewer places to compare.** Seeds have 24 bases, where chromap's have 17, so a seed fits fewer places by chance. Two seeds of each mate are looked up first, and up to seven more only if those leave doubt.
- **One cache line per lookup.** The buckets of the seed table are one cache line each, and are fetched before they are needed.
- **Comparison of 64 bases at a time.** Reads and genome are stored as bits, so that one operation compares 64 bases. There is no general alignment step, and only one gap of up to 8 bases is tried.
- **Decompression on all threads.** The blocks of a BGZF file are decompressed side by side, and their reads are packed into bits while they are still in the cache.
  Threads decompress the next reads while others map. This does not work for plain gzip, which has to be read in order.
- **Sorting in memory.** A fragment is kept in 8 bytes, or 16 with a barcode. Threads sort, format and compress different parts of the genome at the same time. Parts with very many fragments, such as chrM, are divided.
- **One pass.** Peaks, signal, matrices and quality figures are computed from the fragments in memory, without writing and reading them again.

## Why it needs less memory

The index of hg38 has 5.5 GB, including the genome. chromap's has 12.3 GB, and the genome comes on top. bloodmap uses the file in place instead of loading it, so runs on the same machine
share one copy. What grows with the library is the fragments: a library of 47 million pairs takes 6.2 GB in all, and one of 1.9 billion pairs 22 GB.

## How reads are placed

The index keeps one 24-base seed for every window of 32 bases, with its places in the genome unless there are more than 256. A read is looked up by a few of its
seeds. If they lead to one place, the whole read is compared with the genome there. Otherwise the places of its seeds are compared, and a
mate without a place is searched for near the other one. A gap of up to 8 bases is allowed.

A pair gets a mapping quality of 0 if it fits elsewhere as well, or if its errors and seeds leave too much doubt. The weights for that doubt come
from a logistic regression on simulated pairs of 32 to 250 bases from five genomes.
