# Conditional Gumbel utilities for categorical diagnostics and joint estimation.
# Each group contains the category rows of one variable; columns are subjects.
# An exponential race gives an exact draw conditional on the observed winner:
# T_min ~ Exp(sum(exp(theta))); losing clocks add independent Exp(exp(theta_j)).
# Work on the log scale to avoid overflow for extreme fitted logits.
# Conditional Gumbel construction: Hoogeboom et al. (2021), Section 2.3,
# https://arxiv.org/abs/2102.05379 (implemented here via exponential clocks).
choir_surrogate_residuals <- function(observed, theta, groups, seed = NULL) {
  if (!is.matrix(theta) || !is.numeric(theta) || any(!is.finite(theta)) ||
      !is.matrix(observed) || !identical(dim(observed), dim(theta)) ||
      anyNA(observed) || any(!observed %in% c(0, 1)))
    stop("Supply finite logits and matching complete one-hot observations.")
  rows <- unlist(groups, use.names = FALSE)
  if (!length(groups) || any(lengths(groups) < 1L) || !is.numeric(rows) ||
      anyNA(rows) || any(rows != as.integer(rows)) ||
      !identical(sort(as.integer(rows)), seq_len(nrow(theta))))
    stop("Category groups must partition the logit rows exactly once.")
  if (any(vapply(groups, function(idx)
      any(colSums(observed[idx, , drop = FALSE]) != 1), logical(1))))
    stop("Each subject must have exactly one observed category per variable.")
  if (!is.null(seed)) {
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (had_seed) previous_seed <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(if (had_seed) assign(".Random.seed", previous_seed, envir = .GlobalEnv)
            else rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
    set.seed(seed)
  }
  residual <- theta * 0
  gamma <- 0.5772156649015329
  for (idx in groups) {
    logits <- theta[idx, , drop = FALSE]
    centered <- sweep(logits, 2L, apply(logits, 2L, max), "-")
    log_p <- sweep(centered, 2L, log(colSums(exp(centered))), "-")
    # Normalize rates to sum to one. The minimum time is independent of winner.
    log_minimum <- log(stats::rexp(ncol(theta)))
    a <- sweep(log_p, 2L, log_minimum, "+")
    b <- matrix(log(stats::rexp(length(logits))), nrow(logits), ncol(logits))
    largest <- pmax(a, b)
    log_clock <- largest + log(exp(a - largest) + exp(b - largest))
    winner <- observed[idx, , drop = FALSE] == 1
    log_clock[winner] <- a[winner]
    residual[idx, ] <- -log_clock - gamma
  }
  list(residual = residual, utility = theta + residual + gamma,
       gumbel_mean = gamma)
}

# Construct one surrogate observation on the natural-parameter scale, not the
# fitted signal alone. The conditional error preserves the observed outcomes;
# subject and within-variable category centering removes the intercept and
# matches the identifiability constraints on the fitted latent signal.
choir_latent_loading_matrix <- function(observed, signal, mu, groups, seed = NULL) {
  if (!is.matrix(signal) || !identical(dim(signal), dim(observed)) ||
      !is.numeric(mu) || length(mu) != nrow(signal) || any(!is.finite(mu)))
    stop("Supply a fitted signal and marginal intercept for each latent loading block.")
  theta <- sweep(signal, 1L, mu, "+")
  draw <- choir_surrogate_residuals(observed, theta, groups, seed = seed)
  choir_center_logits(signal + draw$residual, groups, subjects = TRUE)
}
