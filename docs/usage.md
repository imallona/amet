# Usage

## Flags

| Flag | Default | Description |
|---|---|---|
| `--genome` | | Reference FASTA. CpG positions are cached in `<fasta>.cpg`. Exclusive with `--cpg-reference`. |
| `--cpg-reference` | | `chrom`, 0-based CpG start; sorted within chromosome. |
| `--cells` | | Manifest TSV. |
| `--features` | | BED of regions, 3 or 4 columns, no overlaps. Repeat the flag to score several BEDs in one pass; outputs are then named `<prefix>.<bed name>.*`. |
| `--output-prefix` | | Prefix of the three output files. |
| `--build-cpg-only` | off | Write `<fasta>.cpg` and exit. |
| `--group-column` | `group` | Manifest column with the group label. |
| `--meth-call-threshold` | `0.0` | A CpG is methylated when `m/t` exceeds this. |
| `--min-reads-per-cpg` | `1` | Reads needed for a CpG to count as observed. |
| `--min-cpgs-per-feature` | `5` | Covered CpGs a cell needs in a feature. |
| `--min-pairs-per-feature` | `10` | Lag-1 CpG pairs a cell needs in a feature. |
| `--min-cells-per-group` | `10` | Scored cells a group needs for `jsd`. |
| `--i-max-lag` | `3` | Largest lag k of `i_total`. |
| `--max-pair-distance` | `0` (off) | Largest distance in nucleotides between the CpGs of a pair. |
| `--threads` | `0` (all) | |

Scores below a threshold are `NA`.

## Cell formats

| Format | `format` value | Detected from the name | Columns |
|---|---|---|---|
| allc | `allc`, `methylpy` | default | chr, 1-based pos, strand, context, mc, cov, flag |
| Bismark coverage | `cov`, `bismark_cov` | `*.cov`, `*.cov.*` | chr, 1-based start, end, percentage, methylated, unmethylated; no header |
| Bismark singleC | `bismark`, `singlec` | `*.bismark.*`, `*.singlec.*` | 10 columns with header; CpG rows only |
| scNMT | `scnmt`, `cpg_level` | `*.cpg_level.*`, `*.scnmt.*` | chr, 1-based G pos, met_reads, nonmet_reads, rate; header |

Counts of the two strands of a CpG are summed. Chromosome names with and without `chr` match each other.

## Outputs

`cell_feature.tsv.gz`: `cell_id group feature_id n_covered mean_meth n_zeros n_ones i_total i_norm i_1 ... i_k`

`feature.tsv.gz`: `feature_id group n_cells mean_coverage mean_meth_mean mean_meth_var i_total_mean i_total_var jsd jsd_norm`

`pair_counts.tsv.gz`: `cell_id group feature_id lag n00 n01 n10 n11`. Every score can be recomputed from this table.

## Scores

A pair at lag k is two CpGs k reference positions apart, both observed in the cell. An unobserved CpG is not skipped over.

```
I_k     = H(X_i) + H(X_{i+k}) - H(X_i, X_{i+k}) - 1 / (2 N_k ln 2)
i_total = sum of I_k for k = 1..k_max
i_norm  = i_total / (k_max * H(mean_meth))
```

`N_k` is the number of pairs at lag k. The last term of `I_k` is the expected plug-in mutual information of `N_k` independent pairs.

```
jsd      = H(mean of P_c) - mean of H(P_c) - (K - 1) / (2 ln 2) * (1 - 1/n) * mean(1 / N_c)
jsd_norm = jsd / (2 * H(mean_meth_mean))
```

`P_c` is the lag-1 pair distribution (00, 01, 10, 11) of cell c, `N_c` its number of pairs, n the number of cells and K the number of occupied bins. The last term is the expected plug-in JSD of cells that share one distribution.

Both corrections are first order in 1/N and assume independent pairs, so scores can be negative, and a residual positive JSD remains where neighbouring CpGs are strongly correlated. `i_norm` and `jsd_norm` are `NA` when the mean methylation is below 0.1 or at or above 0.9.
