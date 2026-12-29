candidate_roots <- unique(c(
  Sys.getenv("RDMULTI_REPO_ROOT", unset = NA_character_),
  normalizePath(file.path(getwd(), "..", ".."), winslash = "/", mustWork = FALSE),
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)
))
candidate_roots <- candidate_roots[!is.na(candidate_roots)]

repo_root <- NA_character_
for (root in candidate_roots) {
  if (file.exists(file.path(root, "R", "simdata_multic.csv"))) {
    repo_root <- root
    break
  }
}

if (is.na(repo_root)) {
  message("Skipping rdmulti numerical contracts: repository illustration data not found.")
  quit(save = "no", status = 0)
}

suppressPackageStartupMessages(library(rdmulti))

# Bandwidth selection can drift by a few parts in 10 million across numerical
# stacks. Keep the historical values with a one-part-per-million relative bound.
bandwidth_tolerance <- 1e-6

assert_allclose <- function(actual, expected, tolerance = 1e-8) {
  comparison <- all.equal(
    unname(actual),
    expected,
    tolerance = tolerance,
    check.attributes = FALSE
  )
  if (!isTRUE(comparison)) {
    stop(comparison, call. = FALSE)
  }
}

data <- read.csv(file.path(repo_root, "R", "simdata_multic.csv"))
invisible(capture.output(result <- rdmc(data$y, data$x, data$c)))

assert_allclose(
  result$Coefs,
  matrix(c(484.83090323, 297.98107945, 398.91490949, 436.40049184), nrow = 1)
)
assert_allclose(
  result$Pv,
  matrix(c(7.84407236e-48, 8.54527540e-16, 0, 7.41987105e-04), nrow = 1),
  # Match the relative tolerance of the Python p-value baseline.
  tolerance = 1e-6
)
assert_allclose(
  result$H,
  matrix(
    c(
      14.6619828, 14.6619828,
      11.9522678, 11.9522678,
      NA_real_, NA_real_,
      13.6840172, 13.6840172
    ),
    nrow = 2
  ),
  tolerance = bandwidth_tolerance
)
assert_allclose(
  result$Nh,
  matrix(c(149, 140, 120, 126, 269, 266, 273, 277), nrow = 2)
)

data_cumul <- read.csv(file.path(repo_root, "R", "simdata_cumul.csv"))
cvec <- c(data_cumul$c[1], data_cumul$c[2])
invisible(capture.output(result_cumul <- rdms(data_cumul$y, data_cumul$x, cvec)))

assert_allclose(
  result_cumul$Coefs,
  matrix(c(395.4918261, 342.87249624, NA_real_), nrow = 1)
)
assert_allclose(
  result_cumul$Pv,
  matrix(c(1.59995659e-145, 3.42385007e-120, NA_real_), nrow = 1)
)
assert_allclose(
  result_cumul$H,
  matrix(c(15.10927597, 15.10927597, 12.22129226, 12.22129226, NA_real_, NA_real_), nrow = 2),
  tolerance = bandwidth_tolerance
)
assert_allclose(
  result_cumul$Nh,
  matrix(c(140, 146, 142, 123, NA_real_, NA_real_), nrow = 2)
)

# Weights follow the subset, and data can contain them.
quiet <- function(expression) {
  capture.output(result <- expression)
  result
}
keep <- rep(c(TRUE, TRUE, FALSE), length.out = nrow(data))
data$w <- seq(0.5, 1.5, length.out = nrow(data))
data_cumul$w <- data$w[seq_len(nrow(data_cumul))]
weights <- c("w", "w")

result <- quiet(rdmc("y", "x", "c", weightsvec = weights, subset = keep, data = data))
result_plot <- quiet(rdmcplot("y", "x", "c", weightsvec = weights, subset = keep, data = data, nodraw = TRUE))
for (i in 1:2) {
  cutoff <- c(33, 66)[i]
  kept <- data[keep & data$c == cutoff, ]
  assert_allclose(
    result$Coefs[1, i],
    rdrobust::rdrobust(kept$y, kept$x, c = cutoff, weights = kept$w)$Estimate[1]
  )
  plot <- quiet(rdrobust::rdplot(kept$y, kept$x, c = cutoff, kernel = "uni", weights = kept$w, hide = TRUE))
  left <- plot$vars_poly[plot$vars_poly[, 1] < cutoff, 2]
  assert_allclose(result_plot$Yhat0[seq_along(left), i], left)
}

keep_cumul <- keep[seq_len(nrow(data_cumul))]
kept <- data_cumul[keep_cumul, ]
result_cumul <- quiet(rdms("y", "x", cvec, weightsvec = weights, subset = keep_cumul, data = data_cumul))
assert_allclose(
  result_cumul$Coefs[1, 1:2],
  sapply(cvec, function(cutoff) {
    rdrobust::rdrobust(kept$y, kept$x, c = cutoff, weights = kept$w)$Estimate[1]
  })
)

# One covariate can be selected for each cutoff.
covariate <- cbind(z = cos(seq_len(nrow(data))))
assert_allclose(
  quiet(rdmc(data$y, data$x, data$c, covs_mat = covariate, covs_list = list(1, 1)))$Coefs,
  quiet(rdmc(data$y, data$x, data$c, covs_mat = covariate))$Coefs
)

# level applies to the pooled estimate as well; a level in pooled_opt is kept.
xc <- data$x - data$c
pooled <- list(
  rdmc = function(...) quiet(rdmc(data$y, data$x, data$c, ...)),
  rdms = function(...) quiet(rdms(data$y, data$x, c(33, 66), xnorm = xc, ...))
)
for (f in pooled) {
  for (level in c(90, 95, 99)) {
    fit <- rdrobust::rdrobust(data$y, xc, h = 20, level = level)
    out <- f(level = level, pooled_opt = "h=20")
    assert_allclose(out$CI[, ncol(out$CI)], fit$ci[3, ])
    assert_allclose(out$CI_cl[, ncol(out$CI_cl)], fit$ci[1, ])
  }
  out <- f(level = 90)
  assert_allclose(out$CI[, ncol(out$CI)], rdrobust::rdrobust(data$y, xc, level = 90)$ci[3, ])
  out <- f(level = 90, pooled_opt = "h=20, level=99")
  assert_allclose(out$CI[, ncol(out$CI)], fit$ci[3, ])
}
