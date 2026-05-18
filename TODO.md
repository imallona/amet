# amet TODO

## Reconcile `i_total_resid` vs `i_norm`

amet currently has two distinct ways of expressing a "methylation-decoupled" within-cell entropy, and the workflow uses both under different names:

- `i_norm`: analytical normalization, `i_total / (k_max * H(mean_meth))`, NA outside the allowed methylation range [0.1, 0.9). Computed by the amet binary (`method/src/scores/normalize.rs`) and emitted as a column of `cell_feature.tsv.gz`. The headline within-cell score, read directly across the simulations, tool-comparison benchmarks, eval scripts, and dataset Rmds.
- `i_total_resid` (in `workflow/Rmd/crc_windows_sce.Rmd`): empirical residuals from a per-window `lm(i_total ~ mean_meth + I(mean_meth^2))` fit. Used as the input to the SCE-based differential entropy testing and the per-cell embeddings.

These are different quantities computed by different math. The working split is `i_norm` everywhere as the general score and `i_total_resid` only inside the differential-testing chain. Confirm this is the intended canonical decision, document it, and harmonize naming across the simulations, evals, dataset Rmds, and figure Rmds.
