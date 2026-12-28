test_that("conditional utilities preserve observed winners and fitted location shifts", {
  theta <- rbind(c(-1000, 1000, 0), c(1000, -1000, 1), c(0, 0, -1),
                 c(2, -2, 0), c(-2, 2, 0))
  z <- theta * 0
  z[cbind(c(1, 2, 3), 1:3)] <- 1
  z[cbind(c(4, 5, 4), 1:3)] <- 1
  groups <- list(1:3, 4:5)
  set.seed(14)
  rng <- .Random.seed
  fit <- choir_surrogate_residuals(z, theta, groups, seed = 7)
  expect_identical(.Random.seed, rng)
  expect_true(all(is.finite(fit$residual)))
  for (idx in groups)
    expect_equal(max.col(t(fit$utility[idx, , drop = FALSE])),
                 max.col(t(z[idx, , drop = FALSE])))
  expect_equal(fit$utility - theta - fit$gumbel_mean, fit$residual)
  shifted <- choir_surrogate_residuals(z, theta + 10000, groups, seed = 7)
  expect_equal(shifted$residual, fit$residual)
  expect_equal(shifted$utility, fit$utility + 10000)
  expect_error(choir_surrogate_residuals(z, theta, list(1:3, 3:5)), "partition")
  expect_error(choir_surrogate_residuals(z * 0, theta, groups), "exactly one")
})

test_that("calibrated categorical responses recover centered Gumbel noise marginally", {
  set.seed(91)
  n <- 30000L
  p <- c(0.15, 0.3, 0.55)
  theta <- matrix(log(p), 3, n)
  z <- theta * 0
  z[cbind(sample.int(3L, n, replace = TRUE, prob = p), seq_len(n))] <- 1
  fit <- choir_surrogate_residuals(z, theta, list(1:3), seed = 101)
  expect_equal(rowMeans(fit$residual), rep(0, 3), tolerance = 0.04)
  expect_equal(apply(fit$residual, 1L, var), rep(pi^2 / 6, 3), tolerance = 0.07)
  # This also distinguishes conditional sampling from unconditional draws.
  expect_equal(max.col(t(fit$utility)), max.col(t(z)))
})

test_that("latent loading observations preserve the conditional draw and signal centering", {
  raw <- data.frame(a = factor(c("a", "a", "a", "b", "b", "b")),
                    b = factor(c("x", "y", "z", "x", "x", "y")))
  observed <- MatCenterDIVASCHOIR(raw, method = "rank_constrained_nuclear_norm")
  setup <- attr(observed, "divaschoir_setup")
  signal <- choir_center_logits(matrix(seq_len(length(observed))^2 / 100,
    nrow(observed), ncol(observed), dimnames = dimnames(observed)), setup$groups)
  set.seed(27)
  before <- .Random.seed
  result <- choir_latent_loading_matrix(observed, signal, setup$mu, setup$groups, seed = 15)
  expect_identical(.Random.seed, before)
  draw <- choir_surrogate_residuals(observed, sweep(signal, 1L, setup$mu, "+"),
                                    setup$groups, seed = 15)
  expect_equal(result, choir_center_logits(draw$utility, setup$groups), tolerance = 1e-12)
  expect_equal(as.numeric(rowMeans(result)), rep(0, nrow(result)), tolerance = 1e-12)
  for (rows in setup$groups)
    expect_equal(as.numeric(colSums(result[rows, , drop = FALSE])), rep(0, ncol(result)), tolerance = 1e-12)
  expect_false(isTRUE(all.equal(result, signal)))
  expect_false(isTRUE(all.equal(result,
    choir_latent_loading_matrix(observed, signal, setup$mu, setup$groups, seed = 16))))
})
