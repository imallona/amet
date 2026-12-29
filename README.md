# amet

Within-cell and across-cell DNA methylation heterogeneity from single-cell data.

## TL;DR

```
git clone https://github.com/imallona/amet && cd amet/method
cargo build --release

target/release/amet \
  --genome mm10.fa \
  --cells cells.tsv \
  --features promoters.bed \
  --output-prefix run1
```

`cells.tsv` has a header and the columns `cell_id`, `path` and, optionally, `group` and `format`. Cell files are allc, Bismark coverage, Bismark singleC or scNMT `cpg_level` tables.

Outputs: `run1.cell_feature.tsv.gz` (one row per cell and feature), `run1.feature.tsv.gz` (one row per feature and group) and `run1.pair_counts.tsv.gz`.

- `i_total`: mutual information between CpGs 1 to k positions apart within one cell, summed over lags. Zero on average for a sequence without comethylation structure, at any methylation level.
- `jsd`: Jensen-Shannon divergence between the cells of a group, on their counts of neighbouring CpG pairs. Zero on average when the cells share one pattern distribution.
- `i_norm`, `jsd_norm`: the same, divided by the entropy of the mean methylation.

Flags, formats and formulas are in [docs/usage.md](docs/usage.md). The simulations and dataset analyses are in [imallona/amet_analysis](https://github.com/imallona/amet_analysis) (private).

## Contact

izaskun dot mallona dot work at gmail.com

## License

GPL-3.0-or-later
