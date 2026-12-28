test_that("rank-constrained nuclear norm shares one-hot preparation", {
  raw <- data.frame(a = factor(rep(c("a", "b"), 3)),
                    b = factor(rep(c("x", "y", "z"), 2)))
  method <- "rank_constrained_nuclear_norm"
  prepared <- MatCenterDIVASCHOIR(raw, method = method)
  nuclear <- MatCenterDIVASCHOIR(raw, method = "nuclear_norm")
  expect_identical(attr(prepared, "divaschoir_method"), method)
  attr(nuclear, "divaschoir_method") <- method
  expect_identical(prepared, nuclear)
  expect_identical(MatCenterDIVASCHOIR(prepared, method = method), prepared)
})

test_that("rank-constrained nuclear norm routes cross-validation through DIVASmain", {
  raw <- data.frame(a = factor(rep(c("a", "b"), 3)),
                    b = factor(rep(c("x", "y", "z"), 2)))
  method <- "rank_constrained_nuclear_norm"
  capture.output(fit <- DIVASmain(categorical_datablock = list(cat = raw),
    categorical_method = method, categorical_rank_grid = 0:1,
    categorical_lambda_grid = 100, categorical_simulate_null = FALSE,
    nsim = 1L, iprint = FALSE, ReturnDetail = TRUE))
  info <- fit$Phase1_categorical$estimation[[1L]]
  expect_identical(info$method, method)
  expect_identical(info$rank_cap, 0L)
  expect_equal(info$selection$rank_cap, 0:1)
  expect_equal(info$selection$lambda, c(100, 100))
  expect_equal(info$cull_fraction, 0.5)
  expect_equal(fit$Phase1_categorical$rBars, 0)
})

test_that("main forwards the shared relative culling default and explicit overrides", {
  raw <- data.frame(a = factor(rep(c("a", "b"), 3)),
                    b = factor(rep(c("x", "y", "z"), 2)))
  fractions <- numeric()
  local_mocked_bindings(DIVASCHOIRSignalExtract = function(datablock, cull, ...) {
    fractions <<- c(fractions, cull)
    stop("culling fraction forwarded")
  }, .package = "DIVAS")
  for (method in c("mca", "nuclear_norm", "rank_constrained_nuclear_norm"))
    expect_error(DIVASmain(categorical_datablock = list(cat = raw),
      categorical_method = method), "culling fraction forwarded")
  expect_error(DIVASmain(categorical_datablock = list(cat = raw),
    categorical_method = "rank_constrained_nuclear_norm", categorical_cull_fraction = 1),
    "culling fraction forwarded")
  expect_error(DIVASmain(categorical_datablock = list(cat = raw),
    categorical_method = "rank_constrained_nuclear_norm", categorical_cull_fraction = 0.75),
    "culling fraction forwarded")
  expect_equal(fractions, c(0.5, 0.5, 0.5, 1, 0.75))
})

rank_constraint_test_data <- function() {
  data.frame(a = factor(c("a", "a", "a", "b", "b", "b", "a", "a", "b", "b", "a", "b")),
             b = factor(c("x", "y", "x", "z", "z", "y", "y", "x", "z", "x", "x", "y")),
             c = factor(c("m", "m", "n", "n", "n", "m", "m", "m", "n", "n", "m", "n")))
}

test_that("fixed-parameter proximal optimization maintains feasibility and decreases the objective", {
  raw <- rank_constraint_test_data()
  z <- MatCenterDIVASCHOIR(raw, method = "rank_constrained_nuclear_norm")
  groups <- attr(z, "divaschoir_setup")$groups
  fit <- choir_estimate_rank_constrained_nuclear_norm(z, rank = 2L, lambda = 0.5)
  expect_true(fit$converged)
  expect_identical(fit$convergence_reason, "tolerance")
  expect_identical(fit$rank_cap, 2L)
  expect_equal(fit$rank, 2L)
  expect_true(all(diff(fit$trace$objective) <= 1e-10))
  expect_lt(fit$objective, fit$trace$objective[1L])
  expect_equal(fit$objective, tail(fit$trace$objective, 1L), tolerance = 1e-10)
  expect_equal(fit$objective, -sum(z * fit$log_probs) + 0.5 * sum(fit$spectrum))
  expect_equal(fit$theta, sweep(fit$signal, 1L, fit$mu, "+"), ignore_attr = TRUE)
  expect_equal(as.vector(fit$signal), as.vector(tcrossprod(
    sweep(fit$u, 2L, fit$d, "*"), fit$v)), tolerance = 1e-8)
  expect_lt(max(abs(rowSums(fit$signal))), 1e-10)
  for (rows in groups) {
    expect_lt(max(abs(colSums(fit$signal[rows, , drop = FALSE]))), 1e-10)
    expect_lt(abs(sum(fit$mu[rows])), 1e-10)
    expect_equal(as.numeric(colSums(fit$probability_matrix[rows, , drop = FALSE])),
                 rep(1, ncol(z)), tolerance = 1e-10)
  }
  expect_lte(tail(fit$trace$stationarity, 1L), 1e-7)
})

test_that("fixed-parameter optimization handles zero rank and fixed intercepts", {
  raw <- rank_constraint_test_data()
  z <- MatCenterDIVASCHOIR(raw, method = "rank_constrained_nuclear_norm")
  groups <- attr(z, "divaschoir_setup")$groups
  for (parameters in list(c(0, 0.5), c(2, 100))) {
    fit <- choir_estimate_rank_constrained_nuclear_norm(z, rank = parameters[1L], lambda = parameters[2L])
    expect_true(fit$converged)
    expect_equal(fit$rank, 0L)
    expect_equal(dim(fit$u), c(nrow(z), 0L))
    expect_equal(dim(fit$v), c(ncol(z), 0L))
    expect_true(all(fit$signal == 0))
    expect_equal(as.numeric(fit$probability_matrix[, 1L]), as.numeric(rowMeans(z)))
  }
  mu <- c(0.2, -0.2, 0.3, -0.1, -0.2, 0.1, -0.1)
  fixed <- choir_estimate_rank_constrained_nuclear_norm(z, rank = 1L, lambda = 1, fixed_mu = mu)
  expect_true(fixed$converged)
  expect_identical(fixed$mu, mu)
  expect_lte(fixed$rank, 1L)
  expect_error(choir_estimate_rank_constrained_nuclear_norm(z, rank = 1L, lambda = 1,
    fixed_mu = rep(1, nrow(z))), "fixed_mu")
})

test_that("proximal convergence is reliable near a stationary point", {
  fit <- choir_estimate_rank_constrained_nuclear_norm(rank_constraint_test_data(), rank = 2L, lambda = 2)
  expect_true(fit$converged)
  expect_lt(fit$iterations, 1000L)
  expect_lte(tail(fit$trace$relative_step, 1L), 1e-7)
})

test_that("the fixed-parameter solver reports nonconvergence and validates its inputs", {
  raw <- rank_constraint_test_data()
  expect_warning(fit <- choir_estimate_rank_constrained_nuclear_norm(raw, rank = 1L, lambda = 0.5,
    max_iter = 1L), "did not converge: max_iter")
  expect_false(fit$converged)
  expect_identical(fit$convergence_reason, "max_iter")
  expect_equal(fit$iterations, 1L)
  expect_error(choir_estimate_rank_constrained_nuclear_norm(raw, rank = 1.5, lambda = 1), "rank must")
  expect_error(choir_estimate_rank_constrained_nuclear_norm(raw, rank = 1L, lambda = -1), "lambda must")
  expect_error(choir_estimate_rank_constrained_nuclear_norm(raw, rank = 1L, lambda = 1, tol = 0), "tol must")
  expect_error(choir_estimate_rank_constrained_nuclear_norm(raw, rank = 1L, lambda = 1, max_iter = 0), "max_iter must")
})

test_that("proximal fitting agrees with CVXR when the rank cap is inactive", {
  skip_if_not_installed("CVXR", minimum_version = "1.8.2")
  raw <- rank_constraint_test_data()
  fit <- choir_estimate_rank_constrained_nuclear_norm(raw, rank = 10L, lambda = 0.5)
  reference <- choir_estimate_nuclear_norm(raw, lambda = 0.5)
  expect_true(fit$converged)
  expect_equal(fit$rank, reference$rank)
  expect_lt(abs(fit$objective - reference$objective), 1e-5)
  expect_lt(max(abs(fit$probability_matrix - reference$probability_matrix)), 1e-4)
  expect_lt(sqrt(sum((fit$signal - reference$signal)^2)) /
              sqrt(sum(reference$signal^2)), 2e-4)
  expect_gt(min(svd(crossprod(fit$v, reference$v), nu = 0L, nv = 0L)$d), 0.9999)
})

test_that("joint CV scores a shared set of held-out responses and refits the winner", {
  raw <- rank_constraint_test_data()
  z <- MatCenterDIVASCHOIR(raw, method = "rank_constrained_nuclear_norm")
  groups <- attr(z, "divaschoir_setup")$groups
  set.seed(42)
  old_seed <- .Random.seed
  fit <- choir_estimate_rank_constrained_nuclear_norm(z, rank_grid = 0:2,
    lambda_grid = c(0.7, 1.5, 3))
  expect_identical(.Random.seed, old_seed)
  expect_equal(nrow(fit$selection), 9L)
  expect_true(all(fit$cv_fold_converged))
  expect_equal(sort(unique(as.vector(fit$cv_folds))), 1:5)
  expect_equal(fit$cv_n_scored, nrow(raw) * ncol(raw))
  expect_equal(fit$selection$cv_loss, rowSums(fit$cv_fold_scores) / fit$cv_n_scored)
  expect_equal(fit$selection_index, which.min(fit$selection$cv_loss))
  expect_equal(fit$rank_cap, 1L)
  expect_equal(fit$lambda, 0.7)
  expect_equal(fit$rank, 1L)
  for (b in seq_len(5L)) {
    expect_true(all(rowSums(fit$cv_folds != b) > 0))
    held <- matrix(FALSE, nrow(z), ncol(z))
    for (j in seq_along(groups)) held[groups[[j]], fit$cv_folds[, j] == b] <- TRUE
    training <- z; training[held] <- 0
    expect_true(all(rowSums(training) > 0))
    fold_fit <- choir_estimate_rank_constrained_nuclear_norm(training,
      rank = fit$rank_cap, lambda = fit$lambda)
    expect_null(fold_fit$selection)
    expect_equal(fit$cv_fold_scores[fit$selection_index, b],
      -sum(z[held] * fold_fit$log_probs[held]))
  }
  refit <- choir_estimate_rank_constrained_nuclear_norm(z, rank = fit$rank_cap, lambda = fit$lambda)
  expect_equal(fit$signal, refit$signal)
  expect_equal(fit$objective, refit$objective)
})

test_that("default penalty factors are calibrated only on each training fold", {
  raw <- rank_constraint_test_data()
  z <- MatCenterDIVASCHOIR(raw, method = "rank_constrained_nuclear_norm")
  groups <- attr(z, "divaschoir_setup")$groups
  fit <- choir_estimate_rank_constrained_nuclear_norm(z, rank = 1L)
  factors <- c(1.05, 0.75, 0.45, 0.25, 0.1)
  expect_equal(fit$selection$lambda_factor, factors)
  expect_true(all(fit$selection$rank_cap == 1L))
  expect_equal(fit$selection$lambda, factors * fit$lambda_scale)
  expect_equal(fit$cv_fold_lambdas, outer(factors, fit$cv_lambda_scales))
  expect_equal(fit$lambda, fit$lambda_factor * fit$lambda_scale)
  for (b in seq_len(5L)) {
    counts <- z
    score <- z * 0
    for (j in seq_along(groups)) {
      rows <- groups[[j]]
      counts[rows, fit$cv_folds[, j] == b] <- 0
      p <- rowSums(counts[rows, , drop = FALSE])
      p <- p / sum(p)
      score[rows, ] <- counts[rows, , drop = FALSE] - p %o% colSums(counts[rows, , drop = FALSE])
    }
    expected <- max(svd(choir_center_logits(score, groups), nu = 0L, nv = 0L)$d)
    expect_equal(fit$cv_lambda_scales[b], expected)
  }
})

test_that("rank-only CV includes the intercept-only baseline and breaks numerical ties", {
  raw <- rank_constraint_test_data()
  fit <- choir_estimate_rank_constrained_nuclear_norm(raw, lambda = 100)
  expect_equal(fit$selection$rank_cap, 0:4)
  expect_true(all(fit$selection$lambda == 100))
  expect_identical(fit$rank_cap, 0L)
  expect_equal(fit$rank, 0L)
  custom <- choir_estimate_rank_constrained_nuclear_norm(raw, rank_grid = c(0, 2, 99),
    lambda_grid = c(100, 200))
  expect_equal(unique(custom$selection$rank_cap), c(0L, 2L, 4L))
  expect_equal(custom$lambda, 200)
  expect_error(choir_estimate_rank_constrained_nuclear_norm(raw, rank_grid = c(1, 2.5)), "rank_grid")
  expect_error(choir_estimate_rank_constrained_nuclear_norm(raw, lambda_grid = c(1, -1)), "lambda_grid")
})

test_that("response folds preserve rare categories and never remove all of a subject's responses", {
  raw <- data.frame(a = factor(c("a", "a", "a", "b", "b", "rare")),
                    b = factor(rep(c("x", "y", "z"), 2)))
  expect_warning(fit <- choir_estimate_rank_constrained_nuclear_norm(raw, rank = 0L,
    lambda_grid = 100), "singleton responses are kept in training")
  expect_equal(fit$cv_folds[6L, 1L], 0L)
  expect_equal(fit$cv_n_scored, 11L)
  expect_equal(sum(fit$cv_fold_sizes), 11L)
  z <- MatCenterDIVASCHOIR(raw, method = "rank_constrained_nuclear_norm")
  groups <- attr(z, "divaschoir_setup")$groups
  for (b in 1:5) {
    training <- z
    for (j in seq_along(groups)) training[groups[[j]], fit$cv_folds[, j] == b] <- 0
    expect_true(all(rowSums(training) > 0))
    expect_true(all(colSums(training) > 0))
  }
  bigger <- data.frame(a = factor(rep(letters[1:3], 100)), b = factor(rep(c("x", "y"), 150)))
  large <- choir_estimate_rank_constrained_nuclear_norm(bigger, rank = 0L, lambda_grid = 100)
  for(b in 1:5) expect_true(all(rowSums(large$cv_folds != b) > 0))
  expect_equal(sum(large$cv_fold_sizes), 600L)
})

test_that("CV excludes nonconverged candidates rather than reporting their partial scores", {
  raw <- rank_constraint_test_data()
  expect_warning(fit <- choir_estimate_rank_constrained_nuclear_norm(raw, rank_grid = 0:1,
    lambda_grid = c(0.5, 100), max_iter = 1L), "CV candidates excluded")
  bad <- which(fit$selection$converged_folds < 5L)
  expect_true(length(bad) > 0L)
  expect_true(all(is.na(fit$selection$cv_loss[bad])))
  expect_true(fit$selection$converged_folds[fit$selection_index] == 5L)
  expect_identical(fit$rank_cap, 0L)
})

test_that("nonzero signal extraction reuses the selected penalty in bootstrap refits", {
  capture.output(fit <- DIVASCHOIRSignalExtract(list(cat = rank_constraint_test_data()),
    method = "rank_constrained_nuclear_norm", rank_grid = 0:2,
    lambda_grid = c(0.7, 1.5, 3), nsim = 2L, simulate_null = FALSE, seed = 17))
  info <- fit$estimation[[1L]]
  expect_equal(info$rank_cap, 1L)
  expect_equal(info$rank, 1L)
  expect_identical(info$bootstrap_rank_policy, "realized_rank")
  expect_equal(info$angle_rank_cap, 1L)
  expect_equal(info$retained_rank_cap, 1L)
  expect_equal(info$bootstrap_lambda, info$lambda)
  expect_equal(fit$rBars, 1L)
  expect_equal(info$angle_lambdas, rep(info$lambda, 2L))
  expect_equal(info$retained_lambdas, rep(info$lambda, 2L))
  expect_equal(info$bootstrap_max_iter, 5000L)
  expect_equal(info$refit_diagnostics$stage, rep(c("angle", "retained"), each = 2L))
  expect_true(all(info$refit_diagnostics$converged))
  expect_true(all(info$refit_diagnostics$iterations <= info$bootstrap_max_iter))
  expect_true(all(is.finite(info$refit_diagnostics$stationarity)))
  expect_true(all(info$angle_ranks <= info$rank))
  expect_true(all(info$retained_ranks <= fit$rBars))
})

test_that("bootstrap fixes realized and retained ranks rather than the selected rank cap", {
  raw <- rank_constraint_test_data()
  z <- MatCenterDIVASCHOIR(raw, method = "rank_constrained_nuclear_norm")
  groups <- attr(z, "divaschoir_setup")$groups
  q <- nrow(z); n <- ncol(z)
  U <- matrix(0, q, 3L)
  for (j in seq_along(groups)) U[groups[[j]][1:2], j] <- c(1, -1) / sqrt(2)
  V <- qr.Q(qr(cbind(rep(1, n), diag(n)[, 1:3])))[, 2:4, drop = FALSE]
  calls <- list()

  # Force an observed CV cap of four, a realized rank of two, and one direction
  # retained after culling. Return missing directions in both bootstrap stages.
  local_mocked_bindings(choir_estimate_rank_constrained_nuclear_norm = function(
      x, rank = NULL, lambda = NULL, lambda_grid = NULL, rank_grid = NULL,
      fixed_mu = NULL, max_iter = 1000L, tol = 1e-7, ...) {
    calls[[length(calls) + 1L]] <<- list(rank = rank, lambda = lambda,
      lambda_grid = lambda_grid, rank_grid = rank_grid, fixed_mu = fixed_mu,
      max_iter = max_iter, tol = tol)
    if (is.null(lambda)) {
      idx <- 1:2; rank_cap <- 4L; lambda <- 0.7
    } else {
      rank_cap <- rank
      idx <- if (!is.null(fixed_mu)) 3L else if (length(calls) == 7L) integer() else 1L
    }
    d <- c(2, 1, 1)[idx]
    u <- U[, idx, drop = FALSE]; v <- V[, idx, drop = FALSE]
    signal <- tcrossprod(sweep(u, 2L, d, "*"), v)
    dimnames(signal) <- dimnames(x)
    mu <- if (is.null(fixed_mu)) numeric(q) else fixed_mu
    theta <- sweep(signal, 1L, mu, "+")
    log_probs <- choir_log_softmax(theta, groups)
    list(u = u, v = v, d = d, spectrum = c(d, rep(0, min(q, n) - length(d))),
         signal = signal, rank = length(d), rank_cap = rank_cap, lambda = lambda,
         mu = mu, theta = theta, probability_matrix = exp(log_probs), log_probs = log_probs,
         converged = TRUE, iterations = if (!is.null(fixed_mu)) 1500L else 20L,
         objective = 1, trace = data.frame(relative_objective_change = 1e-9,
           stationarity = 1e-8, step_size = 1))
  }, .package = "DIVAS")

  capture.output(fit <- DIVASCHOIRSignalExtract(list(cat = raw),
    method = "rank_constrained_nuclear_norm", rank_grid = 2:4,
    lambda_grid = c(0.7, 1), nsim = 2L, null_nsim = 2L, cull_rank = TRUE,
    cull = 1, seed = 17))
  info <- fit$estimation[[1L]]
  expect_equal(length(calls), 7L)
  expect_null(calls[[1L]]$lambda)
  expect_null(calls[[1L]]$rank)
  expect_equal(calls[[1L]]$rank_grid, 2:4)
  expect_equal(vapply(calls[-1L], `[[`, numeric(1), "lambda"), rep(0.7, 6))
  expect_equal(vapply(calls[-1L], `[[`, integer(1), "rank"), c(1L, 1L, 2L, 2L, 1L, 1L))
  expect_equal(vapply(calls, `[[`, integer(1), "max_iter"), c(1000L, rep(5000L, 6L)))
  expect_equal(vapply(calls, `[[`, numeric(1), "tol"), rep(1e-7, 7L))
  expect_true(all(vapply(calls[-1L], function(call) is.null(call$rank_grid) && is.null(call$lambda_grid), logical(1))))
  expect_true(all(vapply(calls[2:3], function(call) identical(call$fixed_mu, info$null_mu), logical(1))))
  expect_true(all(vapply(calls[4:7], function(call) is.null(call$fixed_mu), logical(1))))
  expect_equal(info$rank_cap, 4L)
  expect_equal(info$rank, 2L)
  expect_equal(info$angle_rank_cap, 2L)
  expect_equal(info$retained_rank_cap, 1L)
  expect_equal(info$null_rank_cap, 1L)
  expect_equal(info$refit_diagnostics$stage, rep(c("null", "angle", "retained"), each = 2L))
  expect_equal(info$refit_diagnostics$draw, rep(1:2, 3L))
  expect_equal(info$refit_diagnostics$iterations, c(1500, 1500, rep(20, 4L)))
  expect_equal(info$cull_fraction, 1)
  expect_equal(info$angle_ranks, c(1L, 1L))
  expect_equal(info$retained_ranks, c(1L, 0L))
  expect_equal(fit$rBars, 1L)
  expect_equal(fit$rankDiagnostics[[1L]]$subject_q95_deg[2L], 90)
  diagnostics <- fit$rankDiagnostics[[1L]]
  expect_equal(diagnostics$subject_cutoff_deg, diagnostics$subject_random_deg)
  expect_equal(diagnostics$feature_cutoff_deg, diagnostics$feature_random_deg)
  expect_equal(diagnostics$retained, diagnostics$subject_q95_deg < diagnostics$subject_random_deg)
  expect_true(all(fit$VVHatCacheBars[[1L]][[2L]] == 0))
  expect_true(all(fit$UUHatCacheBars[[1L]][[2L]] == 0))

  calls <- list()
  capture.output(overridden <- DIVASCHOIRSignalExtract(list(cat = raw),
    method = "rank_constrained_nuclear_norm", rank_grid = 2:4,
    lambda_grid = c(0.7, 1), nsim = 2L, null_nsim = 2L, cull_rank = TRUE,
    cull = 0.75, seed = 17))
  expect_equal(overridden$estimation[[1L]]$cull_fraction, 0.75)
  diagnostic_override <- overridden$rankDiagnostics[[1L]]
  expect_equal(diagnostic_override$subject_cutoff_deg, diagnostic_override$subject_random_deg * 0.75)
  expect_equal(diagnostic_override$feature_cutoff_deg, diagnostic_override$feature_random_deg * 0.75)
})
