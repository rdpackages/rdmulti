# A single column is common to all cutoffs. Resolve column names before
# applying the observation subset, including when rows are reordered.
.rd_weights <- function(weights, data, env, subset, n, cnum) {
  if (is.null(weights)) return(NULL)
  if (is.character(weights)) {
    if (!length(weights)) stop("Supply at least one weight column")
    weights <- do.call(cbind, lapply(weights, function(key) {
      if (!is.null(data) && key %in% names(data)) data[[key]] else get(key, envir=env)
    }))
  }
  weights <- as.matrix(weights)
  if (nrow(weights) != n || !ncol(weights) %in% c(1L, cnum))
    stop("Supply one weight column or one per cutoff, with one row per observation")
  if (!is.null(subset)) weights <- weights[subset,,drop=FALSE]
  if (ncol(weights) == 1L) weights <- weights[,rep(1L, cnum),drop=FALSE]
  weights
}

.rd_sides <- function(value, cnum) {
  if (is.null(value)) return(NULL)
  if (is.null(dim(value))) {
    if (!length(value) %in% c(1L, cnum, 2L*cnum))
      stop("Expected a common value, one per cutoff, or a two-column matrix")
    value <- matrix(value, nrow=cnum, ncol=2)
  }
  if (nrow(value) == cnum && ncol(value) == 1L)
    value <- cbind(value, value)
  if (nrow(value) != cnum || ncol(value) != 2L)
    stop("Expected a two-column matrix with one row per cutoff")
  as.matrix(value)
}

# Keep the documented option-string syntax without evaluating arbitrary code.
# Use a named list for computed quantities and observation-level inputs.
.rd_literal <- function(x) {
  if (is.null(x) || is.atomic(x)) return(x)
  if (is.call(x) && is.symbol(x[[1L]]) &&
      as.character(x[[1L]]) %in% c("c", "+", "-", "*", "/", "^", "(")) {
    return(do.call(as.character(x[[1L]]), lapply(as.list(x)[-1L], .rd_literal),
                   envir=baseenv()))
  }
  stop("Use a named list for nonliteral pooled options")
}

.rd_pooled <- function(options, level, cluster, data, subset, n) {
  if (is.null(options)) options <- list()
  if (is.character(options) && length(options) == 1L) {
    call <- str2lang(paste0("list(", options, ")"))
    if (!is.call(call) || !identical(call[[1L]], quote(list)))
      stop("Use named pooled options")
    options <- as.list(call)[-1L]
    if (identical(options[["cluster"]], quote(cluster))) options$cluster <- NULL
    options <- lapply(options, .rd_literal)
  }
  if (!is.list(options) || (length(options) &&
      (is.null(names(options)) || any(!nzchar(names(options))) || anyDuplicated(names(options)))))
    stop("Use distinct named pooled options")
  for (key in c("cluster", "weights", "covs")) {
    x <- options[[key]]
    if (is.null(x)) next
    if (is.character(x) && !is.null(data) && all(x %in% names(data))) {
      x <- if (key == "covs") data[,x,drop=FALSE] else data[[x]]
    }
    if (NROW(x) != n) stop("Pooled observation vectors must match the original sample")
    if (key == "covs") x <- as.matrix(x)
    if (!is.null(subset)) x <- if (key == "covs") x[subset,,drop=FALSE] else x[subset]
    options[[key]] <- x
  }
  if (!"level" %in% names(options)) options$level <- level
  if (!"cluster" %in% names(options)) options$cluster <- cluster
  options
}

.rd_per_cutoff <- function(value, cnum, default=NULL) {
  if (is.null(value)) value <- default
  if (is.null(value)) return(NULL)
  if (length(value) == 1L) return(rep(value, cnum))
  if (length(value) != cnum)
    stop("Expected one common option or one value per cutoff")
  value
}
