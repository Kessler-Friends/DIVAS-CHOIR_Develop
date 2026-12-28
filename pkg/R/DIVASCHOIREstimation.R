# Method-specific CHOIR estimators. Preprocessing lives in SignalExtractUtils.R;
# null simulations and bootstrap orchestration live in DIVASCHOIRSignalExtract.R.

# MCA: truncate the SVD of the centered/scaled indicator matrix.
choir_estimate_mca <- function(x, rank) {
  decomposition <- svd(x)
  rank <- min(rank, length(decomposition$d))
  values <- decomposition$d[seq_len(rank)]
  idx <- seq_len(rank)
  u <- decomposition$u[, idx, drop = FALSE]
  v <- decomposition$v[, idx, drop = FALSE]
  signal <- (u * rep(values, each = nrow(x))) %*% t(v)
  dimnames(signal) <- dimnames(x)
  list(u = u, v = v, d = values, spectrum = decomposition$d,
       signal = signal, rank = rank, method = "mca", lambda = NULL)
}

# Rank-constrained nuclear norm: multinomial NLL + lambda * ||eta||_*,
# subject to rank(eta) <= rank. An unpenalized intercept is retained.
choir_estimate_rank_constrained_nuclear_norm <- function(x, rank = NULL, lambda = NULL,
                                                         max_iter = 1000L, tol = 1e-7,
                                                         lambda_grid = NULL, fixed_mu = NULL,
                                                         rank_grid = NULL) {
  # 1. Prepare one-hot observations and logit-centering constraints.
  z <- MatCenterDIVASCHOIR(x, method = "rank_constrained_nuclear_norm")
  setup <- attr(z, "divaschoir_setup")
  groups <- setup$groups
  if (!is.null(rank) && (!is.numeric(rank) || length(rank) != 1L ||
      !is.finite(rank) || rank < 0 || rank != floor(rank) || rank > .Machine$integer.max))
    stop("rank must be a nonnegative integer")
  if (!is.null(lambda) && (!is.numeric(lambda) || length(lambda) != 1L ||
      !is.finite(lambda) || lambda < 0))
    stop("lambda must be a finite nonnegative number")
  if (is.null(rank) && !is.null(rank_grid) && (!is.numeric(rank_grid) || !length(rank_grid) ||
      any(!is.finite(rank_grid) | rank_grid < 0 | rank_grid != floor(rank_grid) |
          rank_grid > .Machine$integer.max)))
    stop("rank_grid must contain nonnegative integers")
  if (is.null(lambda) && !is.null(lambda_grid) && (!is.numeric(lambda_grid) || !length(lambda_grid) ||
      any(!is.finite(lambda_grid) | lambda_grid < 0)))
    stop("lambda_grid must contain finite nonnegative numbers")
  if (!is.numeric(max_iter) || length(max_iter) != 1L || !is.finite(max_iter) ||
      max_iter < 1 || max_iter != floor(max_iter) || max_iter >= .Machine$integer.max)
    stop("max_iter must be a positive integer")
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0)
    stop("tol must be a finite positive number")
  if (!is.null(fixed_mu)) {
    if (!is.numeric(fixed_mu) || length(fixed_mu) != nrow(z) ||
        any(!is.finite(fixed_mu)) ||
        any(vapply(groups, function(rows) abs(sum(fixed_mu[rows])) > 1e-8, logical(1))))
      stop("fixed_mu must contain finite category-centered intercepts in observation row order")
    fixed_mu <- as.numeric(fixed_mu)
  }

  # The same intercept-only initialization is used for fitting and penalty
  # calibration. Counts may exclude an entire subject-variable response.
  initial_intercept <- function(counts) {
    if (!is.null(fixed_mu)) return(fixed_mu)
    mu <- numeric(nrow(counts))
    for (rows in groups) {
      category_counts <- rowSums(counts[rows, , drop = FALSE])
      total <- sum(category_counts)
      p <- if (total > 0) category_counts / total else rep(1 / length(rows), length(rows))
      log_p <- log(pmax(p, 1e-8))
      mu[rows] <- log_p - mean(log_p)
    }
    mu
  }

  # 2. Fit a fixed rank and penalty using proximal gradient descent.
  # A held-out response has zero counts in every category.
  fit_counts <- function(counts, rank, lambda, warn_nonconvergence = TRUE) {
    q <- nrow(counts)
    n <- ncol(counts)
    # Category and subject centering reduce the maximum feasible rank.
    k <- as.integer(min(rank, q - length(groups), n - 1L))

    # Initialize at the intercept-only model using training responses only.
    eta <- matrix(0, q, n, dimnames = dimnames(counts))
    mu <- initial_intercept(counts)

    # Evaluate the multinomial negative log likelihood. Zero counts for a
    # held-out response contribute no loss.
    evaluate_likelihood <- function(mu, eta) {
      theta <- sweep(eta, 1L, mu, "+")
      log_probs <- choir_log_softmax(theta, groups)
      probs <- exp(log_probs)
      loss <- -sum(counts * log_probs)
      list(theta = theta, log_probs = log_probs, probs = probs, loss = loss)
    }
    current <- evaluate_likelihood(mu, eta)

    # The response totals are fixed throughout optimization: one for an
    # observed response and zero for a held-out response.
    response_totals <- lapply(groups, function(rows)
      colSums(counts[rows, , drop = FALSE]))
    compute_gradient <- function(probs) {
      gradient_eta <- matrix(0, q, n, dimnames = dimnames(counts))
      for (j in seq_along(groups)) {
        rows <- groups[[j]]
        gradient_eta[rows, ] <-
          sweep(probs[rows, , drop = FALSE], 2L, response_totals[[j]], "*") -
          counts[rows, , drop = FALSE]
      }
      gradient_mu <- rowSums(gradient_eta)
      list(eta = gradient_eta, mu = gradient_mu)
    }
    gradient <- compute_gradient(current$probs)

    # Propose a feasible proximal gradient step at the specified step size.
    proximal_update <- function(mu, eta, gradient, step_size) {
      B <- eta - step_size * gradient$eta
      B <- choir_center_logits(B, groups)

      # Shrink the singular values and retain at most rank directions.
      eta_new <- matrix(0, q, n, dimnames = dimnames(eta))
      d_new <- numeric(0)
      if (k > 0L) {
        decomposition <- svd(B, nu = k, nv = k)
        d <- pmax(decomposition$d[seq_len(k)] - step_size * lambda, 0)
        keep <- which(d > 0)
        if (length(keep) > 0L) {
          d_new <- d[keep]
          eta_new[] <- tcrossprod(
            sweep(decomposition$u[, keep, drop = FALSE], 2L, d_new, "*"),
            decomposition$v[, keep, drop = FALSE]
          )
        }
      }

      # The shared intercept is unpenalized; fixed-intercept refits do not update it.
      mu_new <- mu
      if (is.null(fixed_mu)) {
        mu_new <- mu - step_size * gradient$mu / n
        for (rows in groups)
          mu_new[rows] <- mu_new[rows] - mean(mu_new[rows])
      }

      list(mu = mu_new, eta = eta_new, d = d_new)
    }

    # Iterate with backtracking. The metric weights the intercept by n, since
    # it is repeated across the n subjects in the natural parameter matrix.
    objective <- current$loss # eta starts at zero, so its nuclear norm is zero.
    trace <- data.frame(iteration = 0:max_iter, objective = NA_real_,
      step_size = NA_real_, backtracks = NA_integer_, relative_step = NA_real_,
      relative_objective_change = NA_real_, stationarity = NA_real_)
    trace$objective[1L] <- objective
    step_size <- 1
    iterations <- 0L
    converged <- FALSE
    convergence_reason <- "max_iter"
    for (iter in seq_len(max_iter)) {
      trial_step <- step_size
      accepted <- FALSE
      # Require sufficient decrease of the complete penalized objective, not
      # only the likelihood. The small allowance handles floating-point error.
      roundoff <- 32 * .Machine$double.eps * max(1, abs(objective))
      for (bt in 0:50) {
        candidate <- proximal_update(mu, eta, gradient, trial_step)
        trial <- evaluate_likelihood(candidate$mu, candidate$eta)
        trial_objective <- trial$loss + lambda * sum(candidate$d)
        step_sq <- sum((candidate$eta - eta)^2) + n * sum((candidate$mu - mu)^2)
        if (is.finite(trial_objective) && is.finite(step_sq) &&
            trial_objective <= objective - step_sq / (4 * trial_step) + roundoff) {
          accepted <- TRUE
          break
        }
        trial_step <- trial_step / 2
      }
      if (!accepted) {
        convergence_reason <- "line_search_failed"
        break
      }

      relative_step <- sqrt(step_sq) / max(1, sqrt(sum(eta^2) + n * sum(mu^2)))
      relative_objective_change <- abs(objective - trial_objective) / max(1, abs(objective))
      # Dividing the relative step by its step size prevents declaring
      # convergence solely because backtracking made the step very small.
      stationarity <- relative_step / trial_step
      mu <- candidate$mu
      eta <- candidate$eta
      current <- trial
      objective <- trial_objective
      iterations <- iter
      trace[iter + 1L, 2:7] <- list(objective, trial_step, bt, relative_step,
        relative_objective_change, stationarity)
      if (relative_step <= tol && relative_objective_change <= tol && stationarity <= tol) {
        converged <- TRUE
        convergence_reason <- "tolerance"
        break
      }
      gradient <- compute_gradient(current$probs)
      # Test a larger step next time, except near stationarity where rounding
      # can otherwise cause repeated oversized steps at an unchanged objective.
      step_size <- if (stationarity <= 10 * tol && relative_objective_change <= tol)
        min(trial_step, 1) else min(2 * trial_step, 64)
    }
    trace <- trace[seq_len(iterations + 1L), , drop = FALSE]
    if (!converged && warn_nonconvergence)
      warning("Rank-constrained nuclear-norm fit did not converge: ", convergence_reason, call. = FALSE)

    # Return the same core fields as the CVXR estimator, plus solver diagnostics.
    decomposition <- svd(eta, nu = k, nv = k)
    keep <- which(decomposition$d[seq_len(k)] > max(1, decomposition$d[1L]) * 1e-7)
    if (k == 0L) {
      u <- matrix(0, q, 0L)
      v <- matrix(0, n, 0L)
    } else {
      u <- decomposition$u[, keep, drop = FALSE]
      v <- decomposition$v[, keep, drop = FALSE]
    }
    for (key in c("divaschoir_variable_levels", "divaschoir_p_hat"))
      attr(eta, key) <- attr(z, key)
    list(u = u, v = v, d = decomposition$d[keep], spectrum = decomposition$d,
      signal = eta, rank = length(keep), rank_cap = as.integer(rank), effective_rank_cap = k,
      method = "rank_constrained_nuclear_norm", lambda = lambda, mu = mu,
      theta = current$theta, probability_matrix = current$probs, log_probs = current$log_probs,
      loss = current$loss, objective = current$loss + lambda * sum(decomposition$d),
      converged = converged, convergence_reason = convergence_reason,
      iterations = iterations, trace = trace)
  }

  # 3. Select rank and/or lambda by five-fold response cross-validation.
  select_rank_lambda_cv <- function() {
    n <- ncol(z); J <- length(groups)
    max_rank <- as.integer(min(nrow(z) - J, n - 1L))
    if (n < 2L || J < 2L)
      stop("Five-fold response CV needs at least two variables and two subjects; supply rank and lambda explicitly.")
    if (any(rowSums(z) == 0))
      stop("Response CV requires each declared category to be observed; remove unused levels before fitting.")

    # Preserve the caller's RNG state and use identical folds for every candidate.
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (had_seed) saved_seed <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(if (had_seed) assign(".Random.seed", saved_seed, envir = .GlobalEnv)
            else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
              rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
    cv_seed <- 20261019L
    set.seed(cv_seed)

    # Stratify by observed category to retain every category in every training
    # fold. A singleton response is always training-only (fold 0): leaving it
    # out would make its unpenalized category intercept unidentified at a finite MLE.
    strata <- unlist(lapply(seq_len(J), function(j)
      lapply(groups[[j]], function(row) list(variable = j, subjects = which(z[row, ] > 0)))),
      recursive = FALSE, use.names = FALSE)
    sizes <- vapply(strata, function(s) length(s$subjects), integer(1))
    eligible <- strata[sizes > 1L]
    n_scored <- sum(sizes[sizes > 1L])
    if (n_scored < 5L)
      stop("Five-fold response CV needs at least five non-singleton responses; supply rank and lambda explicitly.")
    folds <- matrix(0L, n, J)
    labels <- rep(sample.int(5L), length.out = n_scored)
    offset <- 0L
    for (s in eligible[sample.int(length(eligible))]) {
      m <- length(s$subjects)
      folds[s$subjects[sample.int(m)], s$variable] <- labels[offset + seq_len(m)]
      offset <- offset + m
    }

    # A subject must also have at least one response in each training fold.
    # Repair any row allocated entirely to a single fold by a within-category
    # swap where possible, otherwise by a move preserving category coverage.
    fold_sizes <- tabulate(folds[folds > 0L], nbins = 5L)
    for (i in seq_len(n)) {
      b <- folds[i, 1L]
      if (b == 0L || any(folds[i, ] != b)) next
      repaired <- FALSE
      for (j in sample.int(J)) {
        category <- groups[[j]][which(z[groups[[j]], i] > 0)]
        partners <- which(z[category, ] > 0 & folds[, j] > 0L & folds[, j] != b)
        partners <- partners[vapply(partners, function(h) any(folds[h, -j] != b), logical(1))]
        if (length(partners)) {
          h <- partners[sample.int(length(partners), 1L)]
          folds[i, j] <- folds[h, j]
          folds[h, j] <- b
          repaired <- TRUE
          break
        }
      }
      if (!repaired) {
        # With at least two observations per eligible category, at most one
        # alternate fold is forbidden, so a valid move always exists.
        j <- sample.int(J, 1L)
        category <- groups[[j]][which(z[groups[[j]], i] > 0)]
        other_labels <- unique(folds[which(z[category, ] > 0 & seq_len(n) != i), j])
        choices <- setdiff(seq_len(5L), c(b, if (length(other_labels) == 1L) other_labels))
        next_fold <- choices[which.min(fold_sizes[choices])]
        folds[i, j] <- next_fold
        fold_sizes[b] <- fold_sizes[b] - 1L
        fold_sizes[next_fold] <- fold_sizes[next_fold] + 1L
      }
    }
    if (any(folds == 0L))
      warning(sum(folds == 0L), " singleton responses are kept in training and excluded from CV scoring.", call. = FALSE)

    # Penalty threshold at which the intercept-only signal is optimal. For
    # default relative penalties, scale by training observations within each
    # fold; explicit lambda or lambda_grid entries stay in absolute units.
    penalty_scale <- function(counts) {
      p0 <- exp(choir_log_softmax(matrix(initial_intercept(counts), nrow(counts), 1L), groups))
      score <- counts
      for (rows in groups) {
        totals <- colSums(counts[rows, , drop = FALSE])
        score[rows, ] <- counts[rows, , drop = FALSE] - p0[rows, 1L] %o% totals
      }
      max(1e-6, svd(choir_center_logits(score, groups), nu = 0L, nv = 0L)$d[1L])
    }
    training <- held <- vector("list", 5L)
    for (b in seq_len(5L)) {
      mask <- matrix(FALSE, nrow(z), n)
      for (j in seq_len(J)) mask[groups[[j]], folds[, j] == b] <- TRUE
      held[[b]] <- mask
      training[[b]] <- z
      training[[b]][mask] <- 0
    }
    fold_scales <- vapply(training, penalty_scale, numeric(1))
    full_scale <- penalty_scale(z)
    relative_grid <- is.null(lambda) && is.null(lambda_grid)
    penalties <- if (!is.null(lambda)) lambda else if (relative_grid)
      c(1.05, 0.75, 0.45, 0.25, 0.1) else sort(unique(lambda_grid), decreasing = TRUE)
    full_penalties <- if (relative_grid) penalties * full_scale else penalties
    fold_penalties <- if (relative_grid) outer(penalties, fold_scales) else
      matrix(penalties, length(penalties), 5L)

    adaptive_grid <- is.null(rank) && is.null(rank_grid)
    ranks <- if (!is.null(rank)) as.integer(rank) else if (adaptive_grid)
      seq.int(0L, min(10L, max_rank)) else sort(unique(as.integer(pmin(rank_grid, max_rank))))

    # All K=0 and penalties at/above the intercept-only threshold give the
    # same fit within a fold. Reuse those fits instead of solving them repeatedly.
    baseline <- lapply(training, function(counts) fit_counts(counts, 0L, 0, warn_nonconvergence = FALSE))
    evaluate_ranks <- function(ranks) {
      candidates <- data.frame(rank_cap = rep(ranks, each = length(penalties)),
        lambda = rep(full_penalties, length(ranks)),
        lambda_factor = if (relative_grid) rep(penalties, length(ranks)) else NA_real_)
      nc <- nrow(candidates)
      scores <- matrix(NA_real_, nc, 5L)
      fitted_ranks <- iterations <- matrix(NA_integer_, nc, 5L)
      convergence <- matrix(FALSE, nc, 5L)
      evaluated_lambdas <- matrix(NA_real_, nc, 5L)
      for (i in seq_len(nc)) {
        k <- candidates$rank_cap[i]
        p <- (i - 1L) %% length(penalties) + 1L
        evaluated_lambdas[i, ] <- fold_penalties[p, ]
        if (isTRUE(getOption("divaschoir.cv_progress", FALSE))) {
          cat(sprintf("Five-fold CV candidate: rank cap = %d, lambda = %.8g\n", k, candidates$lambda[i]))
          flush(stdout())
        }
        for (b in seq_len(5L)) {
          penalty <- fold_penalties[p, b]
          fit <- if (k == 0L || penalty >= fold_scales[b]) baseline[[b]] else
            fit_counts(training[[b]], k, penalty, warn_nonconvergence = FALSE)
          convergence[i, b] <- fit$converged
          fitted_ranks[i, b] <- fit$rank
          iterations[i, b] <- fit$iterations
          if (fit$converged)
            scores[i, b] <- -sum(z[held[[b]]] * fit$log_probs[held[[b]]])
        }
      }
      candidates$cv_loss <- rowSums(scores) / n_scored
      candidates$converged_folds <- rowSums(convergence)
      candidates$mean_fitted_rank <- rowMeans(fitted_ranks)
      list(selection = candidates, cv_fold_scores = scores, cv_fold_ranks = fitted_ranks,
           cv_fold_iterations = iterations, cv_fold_converged = convergence,
           cv_fold_lambdas = evaluated_lambdas)
    }
    search <- evaluate_ranks(ranks)
    repeat {
      selection <- search$selection
      eligible_rows <- which(is.finite(selection$cv_loss))
      if (!length(eligible_rows))
        stop("No rank/penalty candidate converged in all five folds; increase max_iter or adjust the grids.")
      min_loss <- min(selection$cv_loss[eligible_rows])
      # Only numerical ties are resolved in favor of a smaller rank cap,
      # then a larger penalty; no one-standard-error rule is applied.
      tied <- eligible_rows[selection$cv_loss[eligible_rows] <= min_loss + 1e-8 * max(1, abs(min_loss))]
      best <- tied[order(selection$rank_cap[tied], -selection$lambda[tied])[1L]]
      upper <- max(selection$rank_cap)
      binding <- selection$rank_cap[best] == upper && any(search$cv_fold_ranks[best, ] >= upper)
      if (!adaptive_grid || upper >= max_rank || !binding) break
      expanded <- seq.int(upper + 1L, min(max_rank, max(upper + 5L, 2L * upper)))
      extra <- evaluate_ranks(expanded)
      for (key in names(search)) search[[key]] <- rbind(search[[key]], extra[[key]])
    }
    if (any(selection$converged_folds < 5L))
      warning(sum(selection$converged_folds < 5L), " CV candidates excluded because not all folds converged.", call. = FALSE)
    fit <- fit_counts(z, selection$rank_cap[best], selection$lambda[best], warn_nonconvergence = FALSE)
    if (!fit$converged)
      stop("The selected rank-constrained fit did not converge on all observations: ", fit$convergence_reason)
    for (key in names(search)) fit[[key]] <- search[[key]]
    fit$selection_method <- "five_fold_response_cv"
    fit$selection_index <- best
    fit$cv_folds <- folds
    fit$cv_seed <- cv_seed
    fit$cv_n_scored <- n_scored
    fit$cv_fold_sizes <- fold_sizes
    fit$cv_lambda_scales <- fold_scales
    fit$lambda_scale <- full_scale
    fit$lambda_factor <- selection$lambda_factor[best]
    fit
  }

  # 4. Return the fitted model. Fixed-parameter refits skip CV.
  if (is.null(rank) || is.null(lambda)) return(select_rank_lambda_cv())
  fit_counts(z, rank, lambda)
}

# Nuclear: multinomial NLL + lambda * ||eta||_*, with an unpenalized intercept.
# rank is accepted for interface compatibility; lambda determines the fitted rank.
choir_estimate_nuclear_norm <- function(x, rank = NULL, lambda = NULL,
                                        max_iter = 1000L, tol = 1e-7,
                                        lambda_grid = NULL, fixed_mu = NULL) {
  # Prepare one-hot observations and logit-centering constraints.
  z <- MatCenterDIVASCHOIR(x, method = "nuclear_norm")
  setup <- attr(z, "divaschoir_setup")
  groups <- setup$groups
  if (!is.null(fixed_mu)) {
    if (!is.numeric(fixed_mu) || length(fixed_mu) != nrow(z) ||
        any(!is.finite(fixed_mu)) ||
        any(vapply(groups, function(rows) abs(sum(fixed_mu[rows])) > 1e-8, logical(1))))
      stop('fixed_mu must contain finite category-centered intercepts in observation row order')
    fixed_mu <- as.numeric(fixed_mu)
  }

  # Fit one penalty. A held-out response has zero counts in every category.
  fit_counts <- function(counts, penalty, initial_theta = NULL) {
    q <- nrow(counts); n <- ncol(counts)
    eta_variable <- CVXR::Variable(c(q, n))
    mu_variable <- if (is.null(fixed_mu)) CVXR::Variable(c(q, 1L)) else matrix(fixed_mu, q, 1L)
    theta_expression <- eta_variable + mu_variable %*% matrix(1, 1L, n)
    group_matrix <- matrix(0, length(groups), q)
    loss <- 0
    # Add each variable's multinomial negative log likelihood: log-sum-exp
    # of its category logits minus the observed category's logit. Totals are
    # 1 for observed responses and 0 for held-out responses, which add no loss.
    # Also record category groups for the centering constraints below.
    for (j in seq_along(groups)) {
      rows <- groups[[j]]
      group_matrix[j, rows] <- 1
      logits <- theta_expression[rows, , drop = FALSE]
      totals <- matrix(colSums(counts[rows, , drop = FALSE]), 1L, n)
      loss <- loss + sum(totals * CVXR::log_sum_exp(logits, axis = 2L, keepdims = TRUE)) -
        sum(counts[rows, , drop = FALSE] * logits)
    }
    objective <- CVXR::Minimize(loss + penalty * CVXR::norm_nuc(eta_variable))
    constraints <- list(
      eta_variable %*% matrix(1, n, 1L) == 0, # Subject-centered latent effects.
      group_matrix %*% eta_variable == 0      # Category-centered latent effects.
    )
    if (is.null(fixed_mu)) constraints <- c(constraints, list(group_matrix %*% mu_variable == 0))
    problem <- CVXR::Problem(objective, constraints)

    if (!is.null(initial_theta)) {
      if (is.null(fixed_mu)) CVXR::value(mu_variable) <- matrix(rowMeans(initial_theta), q, 1L)
      CVXR::value(eta_variable) <- choir_center_logits(initial_theta, groups)
    }
    CVXR::psolve(problem, solver = 'CLARABEL', warm_start = TRUE,
                 num_iter = max_iter, abstol = tol, reltol = tol, feastol = tol)
    converged <- identical(CVXR::status(problem), 'optimal')
    if (!converged) stop('Nuclear fit did not converge; CVXR status: ', CVXR::status(problem))
    eta <- choir_center_logits(CVXR::value(eta_variable), groups)
    mu <- if (is.null(fixed_mu)) as.numeric(CVXR::value(mu_variable)) else fixed_mu
    if (is.null(fixed_mu)) for (rows in groups) mu[rows] <- mu[rows] - mean(mu[rows])
    theta <- sweep(eta, 1L, mu, '+')
    dimnames(eta) <- dimnames(theta) <- dimnames(z)
    log_probs <- choir_log_softmax(theta, groups)
    for (key in c("divaschoir_variable_levels", "divaschoir_p_hat"))
      attr(eta, key) <- attr(z, key)
    decomposition <- svd(eta)
    keep <- which(decomposition$d > max(1, decomposition$d[1L]) * 1e-7)
    list(u = decomposition$u[, keep, drop = FALSE],
         v = decomposition$v[, keep, drop = FALSE], d = decomposition$d[keep],
         spectrum = decomposition$d, signal = eta, rank = length(keep),
         method = "nuclear_norm", lambda = penalty, mu = mu, theta = theta,
         probability_matrix = exp(log_probs), log_probs = log_probs,
         objective = -sum(counts * log_probs) + penalty * sum(decomposition$d),
         converged = converged)
  }

  # Five-fold response CV; reuse folds and warm-start along the penalty grid.
  select_lambda_cv <- function() {
    if (is.null(lambda_grid)) {
      baseline <- z
      for (rows in groups) baseline[rows, ] <- rowMeans(z[rows, , drop = FALSE])
      lambda_max <- max(svd(choir_center_logits(z - baseline, groups), nu = 0L, nv = 0L)$d)
      lambda_grid <- max(lambda_max, 1e-6) * c(1.05, 0.75, 0.45, 0.25, 0.1)
    }
    grid <- sort(unique(lambda_grid), decreasing = TRUE)
    selection <- data.frame(lambda = grid, cv_loss = NA_real_)
    # Preserve caller RNG state; use labels only for scoring, never assignment.
    had_seed <- exists('.Random.seed', envir = .GlobalEnv, inherits = FALSE)
    if (had_seed) saved_seed <- get('.Random.seed', envir = .GlobalEnv)
    on.exit(if (had_seed) assign('.Random.seed', saved_seed, envir = .GlobalEnv)
            else if (exists('.Random.seed', envir = .GlobalEnv, inherits = FALSE))
              rm('.Random.seed', envir = .GlobalEnv), add = TRUE)
    set.seed(20261019)
    J <- length(groups); n <- ncol(z)
    if (J < 2L || n < 2L || J*n < 5L)
      stop('Five-fold response CV needs at least two variables, two subjects, and five responses; supply lambda explicitly.')
    repeat {
      folds <- matrix(sample(rep(1:5, length.out = n*J)), n, J)
      if (all(vapply(1:5, function(k) all(rowSums(folds != k) > 0) &&
                     all(colSums(folds != k) > 0), logical(1)))) break
    }
    starts <- vector('list', 5L)
    fold_scores <- matrix(NA_real_, length(grid), 5L)
    for (k in seq_along(grid)) {
      if (isTRUE(getOption("divaschoir.cv_progress", FALSE))) {
        cat(sprintf("Five-fold CV candidate %d/%d: lambda = %.8g\n",
                    k, length(grid), grid[k]))
        flush(stdout())
      }
      score <- 0
      for (fold in 1:5) {
        training <- z
        held <- matrix(FALSE, nrow(z), n)
        for (j in seq_len(J)) held[groups[[j]], folds[,j] == fold] <- TRUE
        training[held] <- 0
        held_out <- fit_counts(training, grid[k], starts[[fold]])
        starts[[fold]] <- held_out$theta
        fold_scores[k,fold] <- -sum(z[held] * held_out$log_probs[held])
        score <- score + fold_scores[k,fold]
      }
      selection$cv_loss[k] <- score / (n*J)
    }
    best <- which.min(selection$cv_loss)
    fit <- fit_counts(z, grid[best])
    fit$selection <- selection
    fit$selection_method <- "five_fold_response_cv"
    fit$cv_folds <- folds
    fit$cv_fold_scores <- fold_scores
    fit$cv_seed <- 20261019L
    fit
  }

  # Bootstrap/null refits pass a fixed lambda and skip CV.
  if (is.null(lambda)) return(select_lambda_cv())
  fit_counts(z, lambda)
}
