# Building and testing

Building needs Linux on x86-64, [Blood](https://github.com/anomalyco/blood) 0.0.23 and Clang 16 or newer. `BLOOD_CC` names the Clang if it is not on the path. The tests also need Python
3.10 or newer, without packages.

	blood build bloodmap.main -o bloodmap
	blood test
	python3 tests/run.py ./bloodmap

By default Blood builds for CPUs with AVX2. `BLOOD_CPU=native` builds for the present one, and `BLOOD_CPU=x86-64-v2` for older ones.

`blood test` runs the unit tests, which are in `*_tests.blood` beside the code. `tests/run.py` runs the whole program on simulated reads.
Both take a few seconds. `tests/mutate.py` breaks the program in small ways, one at a time, and lists the changes that no test notices.
`tests/accuracy.py`, which needs numpy, measures how many reads of a real genome are placed right, and `tests/compare.py` how many fragments two files share.

| Folder | What it holds |
|---|---|
| `src/main.blood`, `src/cli/` | the command, its options and their checks |
| `src/index/` | reading a reference, and building, checking and reading an index |
| `src/reads/` | decompression, records, packing, barcodes and adapters |
| `src/mapping/` | the mappers, `pairs` and `singles`, and what they share |
| `src/run/` | a run from start to end |
| `src/output/` | sorting, duplicates, and writing fragments |
| `src/cuts/` | peaks, signal, counts, quality figures, and figwig and bigWig files |
| `skill/` | the skill for coding agents. After a change, `python3 skill/embed.py` puts it into the program |
| `tests/` | the end-to-end tests |

## Documentation

These pages are built by Sphinx and hosted on Read the Docs. To build them into `docs/_build`:

	pip install -r docs/requirements.txt
	sphinx-build -W docs docs/_build

## Releases

`python3 release.py` builds the archive for GitHub, the wheel for PyPI and their checksums into `dist/`. It also needs `musl-tools`, as the released program is static.
It is built for x86-64-v2, so it runs on any x86-64 Linux with a CPU from about 2009 on, and is some 10% slower than a build for AVX2.
The version is named in `src/main.blood`, `package.blood`, `CITATION.cff` and `CHANGELOG.md`. CI builds the same files, and drafts a GitHub release for a tag such as `v0.1.0`.
