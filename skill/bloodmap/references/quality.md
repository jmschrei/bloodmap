# Quality

`qc.json` holds figures of the library. `null` means not computed, not 0: `tss_enrichment` needs `--tss`, and
`mitochondrial_fraction` a sequence with a usual name of chrM, or `--mito NAME`.

## Bulk

`encode_checks` has verdicts for hg38 and mm10: `pass`, `acceptable` (ENCODE accepts it) or `low`. The limits:

| Figure | Pass | Acceptable |
|---|---|---|
| `nrf`, `pbc1` | above 0.9 | |
| `pbc2` | above 3 | |
| `tss_enrichment_encode`, hg38 | above 7 | above 5 |
| `tss_enrichment_encode`, mm10 | above 15 | above 10 |
| `fraction_in_peaks` | above 0.3 | above 0.2 |
| `nucleosome_free_fraction`, under 150 bases | above 0.4 | |
| `nucleosome_free_per_mononucleosomal`, under 150 over 151 to 300 bases | above 2.5 | |

- `tss_enrichment` is bloodmap's own definition. Compare it between bloodmap runs with the same `--tss` file only, not with those limits. Near 1 there is no signal at genes.
- `fraction_in_peaks` counts cuts, without chrM, and grows with the number of peaks. Compare it at the same `--peak-pvalue`.
- **Depth is not checked.** A shallow library or subsample passes `nrf`, `pbc1` and `pbc2` whatever its quality, and with `--peak-pvalue 0.01`
  also `fraction_in_peaks`, as single cuts become peaks: the log then says `at least 1 cuts`. Do not report these as passed.
- `nrf` leaves out chrM, `duplicate_rate` does not, so the two can seem to disagree.
- `duplicate_rate` and `estimated_library_size` say whether more sequencing would help. `report.html` draws it.

## Cells

`cells.tsv`, for rows with `is_cell` 1. Look at the distributions before choosing limits; they differ between tissues and kits.

| Column | Means |
|---|---|
| `tss_enrichment` | as for the library; a barcode with few cuts is held low |
| `fraction_in_peaks` | share of cuts in peaks |
| `nucleosome_signal` | fragments of 151 to 300 bases over those under 150 |
| `multiplet_score` | higher for two cells with one barcode, but also for deep cells. Rank by it and remove no more than the expected share of doublets; no fixed limit holds |

`multiplet_score` finds most doublets with about 20,000 fragments per cell and few under 3,000. A low score does not rule one out.
