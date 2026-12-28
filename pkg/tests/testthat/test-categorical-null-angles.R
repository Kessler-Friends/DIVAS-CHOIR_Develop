test_that("nuclear null fits fix the observed marginal intercept only for calibration", {
  raw <- data.frame(a=factor(rep(c('a','a','a','b'),4)),
                    b=factor(rep(c('x','x','y','z'),4)))
  z <- MatCenterDIVASCHOIR(raw, method='nuclear_norm')
  groups <- attr(z,'divaschoir_setup')$groups
  expected_mu <- log(rowMeans(z))
  for(rows in groups) expected_mu[rows] <- expected_mu[rows]-mean(expected_mu[rows])
  original <- choir_estimate_nuclear_norm
  fixed_calls <- list(); free_calls <- 0L
  local_mocked_bindings(choir_estimate_nuclear_norm=function(..., fixed_mu=NULL) {
    fit <- original(..., fixed_mu=fixed_mu)
    if(is.null(fixed_mu)) free_calls <<- free_calls+1L else {
      expect_equal(fixed_mu, expected_mu, ignore_attr=TRUE)
      expect_identical(fit$mu, as.numeric(fixed_mu))
      fixed_calls[[length(fixed_calls)+1L]] <<- fit
    }
    fit
  })
  capture.output(fit <- DIVASCHOIRSignalExtract(list(cat=z), method='nuclear_norm',
    lambda_grid=.5, fixed_rank=1L, nsim=2L, null_nsim=3L, seed=51))
  expect_length(fixed_calls,3L)
  expect_equal(free_calls,5L) # Observed fit and both bootstrap passes.
  expect_equal(fit$estimation[[1]]$null_mu,expected_mu,ignore_attr=TRUE)
  expect_true(fit$estimation[[1]]$null_intercept_fixed)
  for(rows in groups) {
    p <- exp(expected_mu[rows]); p <- p/sum(p)
    expect_equal(unname(p),unname(rowMeans(z)[rows]))
  }
})

test_that("loading diagnostics use retained-space angles and omit degenerate null bounds", {
  caches <- lapply(c(10, 20, 30), function(angle) diag(c(1, cos(angle * pi / 180))))
  bounds <- choir_loading_diagnostic_bounds(caches, 0)
  expect_equal(bounds$perturbation, unname(quantile(c(10, 20, 30), 0.95)))
  expect_true(is.na(bounds$random))
  expect_equal(choir_loading_diagnostic_bounds(caches, 75)$random, 75)
  expect_equal(choir_loading_diagnostic_bounds(list(matrix(0, 2, 2)), 75)$perturbation, 90)
  expect_equal(choir_loading_diagnostic_bounds(list(diag(1 + 1e-12, 2)), 75)$perturbation, 0)
  expect_false(choir_feature_culling_applies(TRUE, TRUE, 0))
  expect_false(choir_feature_culling_applies(TRUE, TRUE, 1e-6))
  expect_true(choir_feature_culling_applies(TRUE, TRUE, 75))
  expect_false(choir_feature_culling_applies(FALSE, TRUE, 75))
  expect_false(choir_feature_culling_applies(TRUE, FALSE, 75))
})

test_that("categorical null directions are compared to the fixed observed subspace", {
  raw <- data.frame(
    a = factor(rep(c("a", "a", "a", "b", "c", "c"), 10)),
    b = factor(rep(c("x", "y", "y", "y", "x"), 12)),
    c = factor(rep(c("l", "m", "n", "l"), 15))
  )
  block <- MatCenterDIVASCHOIR(raw)
  metadata <- attr(block, "divaschoir_variable_levels")
  p_hat <- attr(block, "divaschoir_p_hat")

  # Reproduce multiple directions against the same reference subspace.
  draw_null <- function() {
    draw <- lapply(metadata, function(variable) {
      p <- p_hat[match(variable$rows, rownames(block))]
      mu <- log(p) - mean(log(p))
      probabilities <- exp(mu - max(mu))
      probabilities <- probabilities / sum(probabilities)
      expect_equal(probabilities, p)
      factor(vapply(seq_len(ncol(block)), function(i) {
        sample(variable$levels, 1L, prob = probabilities)
      }, character(1)), levels = variable$levels)
    })
    names(draw) <- vapply(metadata, `[[`, character(1), "variable")
    svd(MatCenterDIVASCHOIR(as.data.frame(draw), allow_empty_levels = TRUE),
        nu = 2L, nv = 2L)
  }
  angle <- function(direction, basis) {
    projection <- basis %*% crossprod(basis, direction)
    cosine <- sqrt(sum(projection^2)) / sqrt(sum(direction^2))
    acos(pmin(1, pmax(0, cosine))) * 180 / pi
  }
  reference <- svd(block, nu = 2L, nv = 2L)
  set.seed(123)
  expected_subject <- expected_feature <- numeric(3L)
  for (i in seq_len(3L)) {
    direction <- draw_null()
    expected_subject[i] <- angle(direction$v[, 1L], reference$v)
    expected_feature[i] <- angle(direction$u[, 1L], reference$u)
  }

  fit <- NULL
  capture.output(fit <- DIVASCHOIRSignalExtract(
    list(categorical = block), fixed_rank = 2L, nsim = 4L, seed = 123
  ))
  cache <- fit$nullAngleCaches[[1L]]
  expect_length(cache$subject, 1000L)
  expect_length(cache$feature, 1000L)
  expect_equal(cache$subject[1:3], expected_subject)
  expect_equal(cache$feature[1:3], expected_feature)
  expect_equal(fit$estimation[[1L]]$null_reference_rank, 2L)
  expect_true(all(is.finite(unlist(cache))))
  expect_true(all(unlist(cache) >= 0 & unlist(cache) <= 90))
  diagnostics <- fit$rankDiagnostics[[1L]]
  expect_equal(diagnostics$subject_random_deg,
               rep(unname(quantile(cache$subject, 0.05)), 2L))
  expect_equal(diagnostics$feature_random_deg,
               rep(unname(quantile(cache$feature, 0.05)), 2L))
  expect_equal(diagnostics$subject_cutoff_deg,
               diagnostics$subject_random_deg * 0.5)
  expect_equal(fit$rBars, 2)

  culled <- NULL
  capture.output(culled <- DIVASCHOIRSignalExtract(
    list(categorical = block), fixed_rank = 2L, nsim = 4L, seed = 123,
    cull_rank = TRUE
  ))
  expect_equal(culled$nullAngleCaches, fit$nullAngleCaches)
  expected_retained <- diagnostics$subject_q95_deg < diagnostics$subject_cutoff_deg
  expect_equal(culled$rankDiagnostics[[1L]]$retained, expected_retained)
  expect_equal(culled$rBars, sum(expected_retained))
  expect_false(any(culled$rankDiagnostics[[1L]]$feature_culling_applied))

  capture.output(both <- DIVASCHOIRSignalExtract(
    list(categorical = block), fixed_rank = 2L, nsim = 4L, seed = 123,
    cull_rank = TRUE, cull_loadings = TRUE, cull = 1
  ))
  joint_diagnostics <- both$rankDiagnostics[[1L]]
  expect_true(all(joint_diagnostics$feature_culling_applied))
  expect_equal(joint_diagnostics$feature_cutoff_deg, joint_diagnostics$feature_random_deg)
  expect_equal(joint_diagnostics$retained,
    joint_diagnostics$subject_q95_deg < joint_diagnostics$subject_cutoff_deg &
      joint_diagnostics$feature_q95_deg < joint_diagnostics$feature_cutoff_deg)
  expect_equal(both$rBars, sum(joint_diagnostics$retained))
})

test_that("main accepts a categorical block culled to zero rank", {
  raw <- data.frame(
    a = factor(rep(c("a", "a", "a", "b", "c", "c"), 10)),
    b = factor(rep(c("x", "y", "y", "y", "x"), 12)),
    c = factor(rep(c("l", "m", "n", "l"), 15))
  )
  expect_warning(capture.output(fit <- DIVASmain(
    categorical_datablock = list(cat = raw), categorical_method = "mca",
    categorical_rank = 2L, categorical_cull = TRUE, nsim = 4L, seed = 123,
    iprint = FALSE, ReturnDetail = TRUE
  )), NA)
  expect_equal(fit$Phase1_categorical$estimation[[1L]]$rank, 2L)
  expect_equal(fit$rBars, 0)
  expect_equal(ncol(fit$VBars[[1L]]), 0L)
  expect_equal(ncol(fit$UBars[[1L]]), 0L)
  expect_null(fit$Scores)
  expect_null(fit$diagnostic_plots)
})

test_that("main forwards the null count separately from bootstrap count", {
  raw <- data.frame(a = factor(rep(c("a", "b"), 20)),
                    b = factor(rep(c("x", "x", "y", "y"), 10)))
  output <- capture.output(fit <- DIVASmain(
    categorical_datablock = list(cat = raw), categorical_method = "mca",
    categorical_rank = 2L, categorical_cull = TRUE, categorical_null_nsim = 7L,
    categorical_cull_fraction = 0.5,
    nsim = 3L, seed = 123, iprint = FALSE, ReturnDetail = TRUE
  ))
  categorical <- fit$Phase1_categorical
  expect_length(categorical$nullAngleCaches[[1L]]$subject, 7L)
  expect_length(categorical$nullAngleCaches[[1L]]$feature, 7L)
  expect_length(categorical$estimation[[1L]]$null_ranks, 7L)
  expect_equal(categorical$estimation[[1L]]$null_nsim, 7L)
  expect_length(categorical$estimation[[1L]]$angle_ranks, 3L)
  expect_equal(categorical$rankDiagnostics[[1L]]$subject_cutoff_deg,
               categorical$rankDiagnostics[[1L]]$subject_random_deg * 0.5)
  expect_true(any(grepl("Null simulation: 7/7", output, fixed = TRUE)))
  for (bad in list(0, -1, 1.5, NA_real_, Inf, c(1, 2), "200")) {
    expect_error(DIVASCHOIRSignalExtract(list(cat = raw), null_nsim = bad),
                 "null_nsim must be a positive integer")
  }
  full_bound <- capture.output(fit_full_bound <- DIVASmain(
    categorical_datablock = list(cat = raw), categorical_method = "mca",
    categorical_rank = 2L, categorical_cull = TRUE, categorical_null_nsim = 7L,
    categorical_cull_fraction = 1,
    nsim = 3L, seed = 123, iprint = FALSE, ReturnDetail = TRUE
  ))
  full_diagnostics <- fit_full_bound$Phase1_categorical$rankDiagnostics[[1L]]
  expect_equal(full_diagnostics$subject_cutoff_deg, full_diagnostics$subject_random_deg)
  expect_equal(full_diagnostics$retained,
               full_diagnostics$subject_q95_deg < full_diagnostics$subject_random_deg)
  capture.output(fit_both <- DIVASmain(
    categorical_datablock = list(cat = raw), categorical_method = "mca",
    categorical_rank = 2L, categorical_cull = TRUE, categorical_null_nsim = 7L,
    categorical_cull_fraction = 1, categorical_cull_loadings = TRUE,
    nsim = 3L, seed = 123, iprint = FALSE, ReturnDetail = TRUE
  ))
  # MCA weights change across null draws, so even a full contrast-rank fit
  # can have an informative loading-angle bound.
  both_diagnostics <- fit_both$Phase1_categorical$rankDiagnostics[[1L]]
  expect_true(all(both_diagnostics$feature_culling_applied))
  expect_equal(both_diagnostics$retained,
    full_diagnostics$retained & (both_diagnostics$feature_q95_deg < both_diagnostics$feature_cutoff_deg))
  expect_lt(sum(both_diagnostics$retained), sum(full_diagnostics$retained))
  for (bad in list(0, -1, 1.01, NA_real_, Inf, c(0.4, 0.5), "0.5")) {
    expect_error(DIVASmain(categorical_cull_fraction = bad),
                 "categorical_cull_fraction must be a number", fixed = TRUE)
  }
})
