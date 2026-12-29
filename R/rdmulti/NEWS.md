# rdmulti 2.1.0

## Inference and compatibility

* The pooled confidence intervals in `rdmc()` and `rdms()` now use the
  requested `level` unless `pooled_opt` specifies a different level.
* The pooled fit now inherits `cluster`. To keep the pooled fit unclustered,
  use `pooled_opt = list(cluster = NULL)`. When clusters span cutoffs,
  `rdmc()` warns that weighted standard errors assume independent cutoff
  estimates. They omit cross-cutoff covariances.
* Use a named list for computed pooled options and observation vectors.
  Strings of named literal values such as `"h=20, level=99"` remain valid.
* Weighted estimates use the successful fits. If all cutoff fits fail,
  `rdmc()` reports an error. Small weighted p-values retain precision.

## Estimation and plotting

* Weights and covariates stay aligned with selected and reordered observations.
  Weights can be column names or numeric columns. A single column can be
  shared across cutoffs.
* Single-cutoff subsets and closely spaced cutoff values are handled
  separately. In two-score designs, cutoff columns retain distinct coordinate
  pairs even when several cutoffs share a coordinate.
* `rdms(plot = TRUE)` draws cutoff estimates and any pooled estimate.
  Plots respect conventional inference, and `rdmcplot()` retains the full
  polynomial grid for small samples.
