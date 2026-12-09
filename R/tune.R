#' Tune the number of topics and other settings
#'
#' Fits [tot()] for each row of a grid of settings on the same random split of
#' the documents, and scores each fit on the held-out documents. Use it to
#' choose `k`, `time_weight` (the setting the paper reports results are most
#' sensitive to), `alpha`, `beta` or `min_shape`. `search_k()` is a shortcut
#' for a grid over `k` alone.
#'
#' With `n_folds = 1` (default), a fraction `holdout` of the documents is set
#' aside once. With `n_folds` of 2 or more, the documents are split into that
#' many folds and each fold is held out in turn (cross-validation); the scores
#' are averaged over folds and their standard errors are added as columns
#' ending in `_se`. Each fit uses the documents not held out and is scored by
#' \describe{
#'   \item{`perplexity`}{Held-out perplexity by document completion: each
#'     held-out document's tokens are split at random into two halves, topic
#'     proportions are estimated from the first half and its timestamp
#'     ([predict.tot()]), and the second half is scored. Lower is better.}
#'   \item{`coherence`}{Mean UMass coherence of the top `n_top` words of each
#'     topic, computed from document co-occurrence in the training documents
#'     (Mimno et al., 2011). Higher (closer to 0) is better.}
#'   \item{`time_mae`}{Mean absolute error of `predict(type = "time")` on the
#'     held-out documents, in the units of `as.numeric(time)` (days for
#'     `Date`, seconds for `POSIXct`). Lower is better.}
#' }
#' The scores rarely agree on a single best setting. Perplexity tends to keep
#' improving as `k` grows, and a larger `time_weight` lowers `time_mae` while
#' it can make topics less coherent. Look for the range where perplexity and
#' timestamp error stop improving while coherence is still high, then inspect
#' [terms.tot()] for a few candidates. A single split gives scores that vary
#' with the seed; cross-validation (`n_folds`) averages that variation out at
#' the cost of `n_folds` times the fits. [set.seed()] makes either
#' reproducible.
#'
#' @inheritParams tot
#' @param grid A data frame with one column per [tot()] argument to vary
#'   (such as `k`, `time_weight`, `alpha`, `beta`, `min_shape`) and one row
#'   per combination, for example from [expand.grid()]. It must include `k`
#'   unless `k` is given in `...`. A `time_weight` column may mix numbers and
#'   `"inverse_length"` (as character).
#' @param k Candidate numbers of topics, each at least 2.
#' @param holdout Fraction of documents held out for scoring when
#'   `n_folds = 1`.
#' @param n_folds Number of cross-validation folds; `1` uses a single
#'   held-out split.
#' @param n_top Number of top words per topic used for coherence.
#' @param keep_fits Keep the fitted models in attribute `"fits"` (with
#'   cross-validation, those of the first fold).
#' @param ... Further arguments to [tot()] shared by all fits, such as
#'   `n_iter`. `alpha` defaults to `50 / k` for each `k`.
#'
#' @return A data frame of class `"tot_tune"`: the columns of `grid`
#'   followed by `perplexity`, `coherence` and `time_mae` (and their standard
#'   errors with cross-validation), one row per combination. Per-fold scores
#'   are in attribute `"folds"`. It has a [plot()] method.
#' @references Mimno, D., Wallach, H., Talley, E., Leenders, M. and McCallum,
#'   A. (2011). Optimizing semantic coherence in topic models. *Proceedings of
#'   the 2011 Conference on Empirical Methods in Natural Language
#'   Processing*, 262--272.
#' @examples
#' set.seed(1)
#' sim <- simulate_tot(n_docs = 150, n_topics = 3)
#' res <- search_k(sim$x, sim$time, k = 2:4, n_iter = 50)
#' res
#' plot(res)
#'
#' grid <- expand.grid(k = 3, time_weight = c(0.1, 1))
#' tune_tot(sim$x, sim$time, grid, n_iter = 50)
#' @export
tune_tot <- function(x, time, grid, ..., holdout = 0.2, n_folds = 1L,
                     n_top = 10L, keep_fits = FALSE) {
  if (!is.data.frame(grid) || nrow(grid) < 1 || ncol(grid) < 1) {
    stop("`grid` must be a data frame with at least one row and column.",
         call. = FALSE)
  }
  shared <- list(...)
  if (is.null(grid$k) && is.null(shared$k)) {
    stop("`grid` must have a `k` column, or `k` must be given in `...`.",
         call. = FALSE)
  }
  clash <- intersect(names(grid), names(shared))
  if (length(clash)) {
    stop("Give ", paste0("`", clash, "`", collapse = ", "),
         " in `grid` or in `...`, not both.", call. = FALSE)
  }
  if (!is.numeric(holdout) || length(holdout) != 1 || !is.finite(holdout) ||
      holdout <= 0 || holdout >= 1) {
    stop("`holdout` must be a number between 0 and 1.", call. = FALSE)
  }
  check_count(n_folds, "n_folds", min = 1)
  check_count(n_top, "n_top", min = 2)
  dtm <- as_triplet(x)
  if (length(time) != dtm$D) {
    stop("`time` must have one value per document (row of `x`).", call. = FALSE)
  }
  m <- Matrix::sparseMatrix(i = dtm$i + 1L, j = dtm$j + 1L, x = dtm$v,
                            dims = c(dtm$D, dtm$V),
                            dimnames = list(dtm$docs, dtm$vocab))
  if (n_folds == 1) {
    n_test <- round(dtm$D * holdout)
    if (n_test < 1 || dtm$D - n_test < 2) {
      stop("`holdout` leaves no documents to fit or to score.", call. = FALSE)
    }
    tests <- list(sort(sample.int(dtm$D, n_test)))
  } else {
    if (n_folds > dtm$D / 2) {
      stop("`n_folds` must be at most half the number of documents.",
           call. = FALSE)
    }
    fold <- sample(rep_len(seq_len(n_folds), dtm$D))
    tests <- lapply(seq_len(n_folds), function(f) which(fold == f))
  }

  fits <- vector("list", nrow(grid))
  per_fold <- do.call(rbind, lapply(seq_along(tests), function(f) {
    test <- tests[[f]]
    train_x <- m[-test, , drop = FALSE]
    test_x <- m[test, , drop = FALSE]
    halves <- split_tokens(test_x)
    do.call(rbind, lapply(seq_len(nrow(grid)), function(r) {
      args <- c(list(x = train_x, time = time[-test]), grid_row(grid, r), shared)
      fit <- do.call(tot, args)
      if (keep_fits && f == 1) fits[[r]] <<- fit
      pred <- predict(fit, test_x, type = "time")
      data.frame(
        row = r, fold = f,
        perplexity = completion_perplexity(fit, halves, time[test]),
        coherence = mean(umass_coherence(fit, train_x, n_top)),
        time_mae = mean(abs(as.numeric(pred) - as.numeric(time[test])),
                        na.rm = TRUE)
      )
    }))
  }))

  scores <- c("perplexity", "coherence", "time_mae")
  out <- grid
  for (s in scores) {
    out[[s]] <- as.vector(tapply(per_fold[[s]], per_fold$row, mean))
  }
  if (n_folds > 1) {
    for (s in scores) {
      out[[paste0(s, "_se")]] <- as.vector(tapply(per_fold[[s]], per_fold$row,
                                                  stats::sd)) / sqrt(n_folds)
    }
  }
  rownames(out) <- NULL
  attr(out, "folds") <- per_fold
  if (keep_fits) attr(out, "fits") <- fits
  class(out) <- c("tot_tune", "data.frame")
  out
}

#' @rdname tune_tot
#' @export
search_k <- function(x, time, k, ..., holdout = 0.2, n_folds = 1L,
                     n_top = 10L, keep_fits = FALSE) {
  if (!is.numeric(k) || length(k) < 1 || anyNA(k) || any(k < 2) ||
      any(k != round(k))) {
    stop("`k` must be whole numbers >= 2.", call. = FALSE)
  }
  tune_tot(x, time, data.frame(k = as.integer(k)), ..., holdout = holdout,
           n_folds = n_folds, n_top = n_top, keep_fits = keep_fits)
}

#' @export
print.tot_tune <- function(x, ...) {
  cat("Topics over Time: held-out comparison of settings\n")
  df <- x
  attr(df, "fits") <- NULL
  attr(df, "folds") <- NULL
  print(as.data.frame(unclass(df), stringsAsFactors = FALSE),
        row.names = FALSE, ...)
  invisible(x)
}

#' Plot a comparison of settings
#'
#' Draws one panel per score. When a single setting varies, it is on the
#' horizontal axis; otherwise each combination is labeled. With
#' cross-validation, bars show plus or minus one standard error.
#'
#' @param x The result of [tune_tot()] or [search_k()].
#' @param ... Passed to [graphics::plot()].
#' @return `x`, invisibly.
#' @export
plot.tot_tune <- function(x, ...) {
  scores <- c("perplexity", "coherence", "time_mae")
  settings <- setdiff(names(x), c(scores, paste0(scores, "_se")))
  varying <- settings[vapply(settings, function(s) {
    length(unique(x[[s]])) > 1
  }, logical(1))]
  if (length(varying) == 1 && is.numeric(x[[varying]])) {
    xs <- x[[varying]]
    xlab <- varying
    labels <- NULL
  } else {
    xs <- seq_len(nrow(x))
    xlab <- ""
    shown <- if (length(varying)) varying else settings
    labels <- do.call(paste, c(lapply(shown, function(s) {
      paste0(s, "=", format(x[[s]]))
    }), sep = ", "))
  }
  o <- order(xs)
  op <- graphics::par(mfrow = c(1, 3),
                      mar = c(if (is.null(labels)) 5 else 9, 4, 3, 1))
  on.exit(graphics::par(op))
  titles <- c(perplexity = "Held-out perplexity (lower is better)",
              coherence = "UMass coherence (higher is better)",
              time_mae = "Time prediction error (lower is better)")
  for (s in scores) {
    se <- x[[paste0(s, "_se")]]
    lo <- if (is.null(se)) x[[s]] else x[[s]] - se
    hi <- if (is.null(se)) x[[s]] else x[[s]] + se
    graphics::plot(xs[o], x[[s]][o], type = if (is.null(labels)) "b" else "p",
                   xlab = xlab, ylab = "", ylim = range(lo, hi, na.rm = TRUE),
                   main = titles[[s]], cex.main = 0.9,
                   xaxt = if (is.null(labels)) "s" else "n", ...)
    if (!is.null(se)) {
      ok <- is.finite(se) & se > 0
      graphics::arrows(xs[ok], lo[ok], xs[ok], hi[ok], angle = 90, code = 3,
                       length = 0.03)
    }
    if (!is.null(labels)) {
      graphics::axis(1, at = xs, labels = labels, las = 2, cex.axis = 0.8)
    }
  }
  invisible(x)
}

# One grid row as a list of tot() arguments. Character values that read as
# numbers become numbers, so a time_weight column can mix 0.3 and
# "inverse_length".
grid_row <- function(grid, r) {
  lapply(grid[r, , drop = FALSE], function(v) {
    if (is.factor(v)) v <- as.character(v)
    if (is.character(v)) {
      num <- suppressWarnings(as.numeric(v))
      if (!is.na(num)) v <- num
    }
    v
  })
}

# Split each document's tokens into two random halves (binomial thinning).
split_tokens <- function(m) {
  t <- methods::as(m, "TsparseMatrix")
  a <- stats::rbinom(length(t@x), t@x, 0.5)
  build <- function(v) {
    Matrix::sparseMatrix(i = t@i + 1L, j = t@j + 1L, x = v, dims = dim(m),
                         dimnames = dimnames(m))
  }
  list(first = build(a), second = build(t@x - a))
}

completion_perplexity <- function(fit, halves, time) {
  theta <- predict(fit, halves$first, type = "topics", time = time)
  s <- methods::as(halves$second, "TsparseMatrix")
  keep <- s@x > 0
  i <- s@i[keep] + 1L
  j <- s@j[keep] + 1L
  p <- rowSums(theta[i, , drop = FALSE] * t(fit$phi)[j, , drop = FALSE])
  exp(-sum(s@x[keep] * log(p)) / sum(s@x[keep]))
}

# UMass coherence per topic: sum over ranked word pairs (i < j) of
# log((D(w_i, w_j) + 1) / D(w_i)), with D counted over training documents.
umass_coherence <- function(fit, m, n_top) {
  top <- terms.tot(fit, n_top)
  b <- methods::as(m > 0, "dMatrix")
  vapply(seq_len(ncol(top)), function(k) {
    idx <- match(top[, k], colnames(fit$phi))
    co <- as.matrix(Matrix::crossprod(b[, idx, drop = FALSE]))
    s <- 0
    for (j in 2:length(idx)) for (i in seq_len(j - 1)) {
      if (co[i, i] > 0) s <- s + log((co[i, j] + 1) / co[i, i])
    }
    s
  }, numeric(1))
}
