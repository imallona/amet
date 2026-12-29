# Scores

## Within a cell

Mutual information between CpGs k positions apart.

```
I_k     = H(X_i) + H(X_{i+k}) - H(X_i, X_{i+k}) - E_0
i_total = sum of I_k for k = 1..k_max
i_norm  = i_total / (k_max * H(mean_meth))
```

`E_0` is the mean of the first three terms over all pair tables with the observed margins (hypergeometric). Both CpGs of a pair are observed in the cell.

## Across cells

Jensen-Shannon divergence between the cells of a group.

```
jsd      = H(mean of P_c) - mean of H(P_c) - (K - 1) / (2 ln 2) * (1 - 1/n) * mean(1 / N_c)
jsd_norm = jsd / (2 * H(mean_meth_mean))
```

`P_c` is the distribution of neighbouring pairs (00, 01, 10, 11) of cell c, `N_c` its pairs, n the cells, K the occupied bins.

## Limits

The last term removes sampling bias.

Scores can be negative. `jsd` stays positive where neighbouring CpGs correlate strongly. Normalised scores are `NA` outside mean methylation [0.1, 0.9).
