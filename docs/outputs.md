# Outputs

Three gzipped tables per feature set.

## `run1.cell_feature.tsv.gz`

One row per cell and feature.

```
cell_id group feature_id n_covered mean_meth n_zeros n_ones i_total i_norm i_1 ... i_k
```

## `run1.feature.tsv.gz`

One row per feature and group.

```
feature_id group n_cells mean_coverage mean_meth_mean mean_meth_var i_total_mean i_total_var jsd jsd_norm
```

## `run1.pair_counts.tsv.gz`

Every score can be recomputed from it.

```
cell_id group feature_id lag n00 n01 n10 n11
```

Scores below a threshold are `NA`.
