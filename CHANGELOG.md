# Changelog

All notable changes to RDMULTI will be recorded here. This changelog starts
with the May 2026 modernization baseline.

## [2.1.0] - 2026-12-29

### Changed

- Python `rdmc` now returns tables, arrays, scalars and the fitted RDROBUST
  object directly. Remove the outer `[0]` index from accesses such as
  `fit.CI[0]` and `fit.tau[0]`. The `rdms` dictionary is unchanged.
- In R and Python, a pooled fit inherits `cluster` unless explicitly overridden.
  Use `pooled_opt = list(cluster = NULL)` in R or
  `pooled_opt={"cluster": None}` in Python to opt out. Named literal strings
  remain supported. Use a list or dictionary for computed options.
- `rdmc` warns when clusters span cutoffs. The weighted variance still
  assumes independent cutoff estimates. In Stata the pooled VCE remains
  specified in `pooled_opt()`.

### Fixed

- Pooled `rdmc` and `rdms` confidence intervals honor `level`, including
  explicit pooled overrides (#21). Tables and plots distinguish the levels.
- Cutoff groups remain distinct at close values. `rdms` preserves paired
  coordinates in R and Python. Stata handles symmetric radii and two-score
  ranges without subtracting the first cutoff coordinate from distances.
- Weighted estimates use only successful fits, retain small tail probabilities
  and report an error if every fit fails. R supports single-cutoff subsets.
- R and Python keep weights and covariates aligned through subsetting, retain
  the full polynomial grid in small samples, and implement `rdms(plot=TRUE)`.
  Plots respect conventional intervals and shade each side separately.
- Stata preserves existing variables and matrices during estimation and
  plotting. Corrected shifted graph points, conventional summaries, weighted
  and pooled interval scalars, pooled counts, weighted standard errors and
  pooled bias bandwidths. Use `e(ci_pool_l)` and `e(ci_pool_r)` for the
  pooled limits. The `e(ci_weight_l)` and `e(ci_weight_r)` scalars now
  contain the weighted limits.

## [2.0.1] - 2026-12-26

### Fixed

- In R, `rdmc()`, `rdms()`, and `rdmcplot()` now resolve weights in `data` and
  keep them aligned when `subset` selects or reorders observations. This can
  change weighted estimates. Fixed selection of a single covariate in
  `rdmc()` (#17).
- In Python, the three functions now accept separate left and right
  bandwidths for each cutoff. Fixed handling of missing cutoffs in `rdmc()`
  and confidence level labels in `rdmc()` and `rdms()` (#18).
- In Python, `rdmcplot()` now reports one confidence interval per bin, honors
  marker choices, and supports the default colors for up to ten cutoffs.
  Confidence intervals no longer connect bin means across cutoffs (#19).

## [2.0.0] - 2026-05-15

Modernization release prepared across May 15-16, 2026.

### Added

- Added fixed-seed numerical contract coverage for the R and Python
  implementations.
- Added repository release hardening, including GitHub Actions CI, issue and
  pull request templates, Dependabot configuration, Git attributes and ignore
  rules, and PyPI trusted publishing support.
- Added modern Python package metadata under `Python/rdmulti`, including
  `pyproject.toml`, package-level licensing, and README content.

### Changed

- Bumped the R and Python packages to version 2.0.0 and updated the Stata
  distribution date to 2026-05-15.
- Modernized package metadata with current author emails, GPL-3.0 licensing
  metadata, and repository issue links.
- Moved the Python package from `python/rdmulti` to `Python/rdmulti` and removed
  stale generated Python build artifacts from version control.
- Aligned R, Python, and Stata wrappers with the current `rdrobust` option set.
- Replaced old Stata-facing wrapper spellings such as `covsdropvar` and
  `covsevalvar` with `covs_dropvar` and `covs_evalvar`.
- Refreshed README content, R documentation, Python documentation, Stata help
  files and PDFs, and the R, Python, and Stata illustration scripts.
- Excluded RStudio project metadata from R package builds.

### Validated

- Added package-level checks intended to cover Python numerical contracts, R
  numerical contracts, R package build/check workflows, and Stata help artifact
  consistency.
