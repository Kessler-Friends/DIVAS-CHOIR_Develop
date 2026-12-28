test_that("loading-space quadratic constraint is equivalent to its angle bound", {
  X <- matrix(c(2, 0, 0, 1, 0, 0), 2, 3)
  U <- matrix(c(1, 0), 2, 1)
  constraint <- joint_loading_quadratics(X, U, 30)
  candidates <- list(c(1, 0, 0), c(1, 1, 0)/sqrt(2), c(0, 1, 0))
  for (v in candidates) {
    angle <- projAngleMJ(matrix(X %*% v, ncol = 1), U)
    difference <- drop(crossprod(v, (constraint$Q1 - constraint$Q2) %*% v))
    expect_equal(joint_loading_angle(v, constraint), angle, tolerance = 1e-7)
    expect_identical(difference <= 0, angle <= 30)
  }
  expect_true(is.na(joint_loading_angle(c(0, 0, 1), constraint)))
  scaled <- joint_loading_quadratics(100 * X, U, 30)
  expect_equal(scaled$Q1, constraint$Q1)
  expect_equal(scaled$Q2, constraint$Q2)
})

test_that("joint search adds the loading constraint for each included block only", {
  V <- list(matrix(c(1, 0, 0), 3), matrix(c(1, 0, 0), 3))
  U <- list(matrix(c(1, 0), 2), matrix(c(1, 0), 2))
  X <- list(matrix(c(1, 0, 0, 1, 0, 0), 2, 3),
            matrix(c(0, 1, 1, 0, 0, 0), 2, 3))
  constraints <- Map(joint_loading_quadratics, X, U, c(10, 10))
  seen <- list()
  local_mocked_bindings(
    penaltyCCPJPEarlyStop = function(v0, Qo1, Qo2, Qc1, Qc2, Vorth, optArgin) {
      seen[[length(seen) + 1L]] <<- list(Q1 = Qc1, Q2 = Qc2)
      v <- matrix(c(1, 0, 0), 3)
      list(opt_v = v, cache_v = list(v), converge = TRUE)
    },
    ccpOutVisualMJ = function(...) NULL,
    .package = "DIVAS"
  )
  f <- function(included, loading = NULL) {
    capture.output(result <- BlockJointStrucEstimateJP(included, c("a", "b"),
      V, c(20, 20), c(1, 1), c(0, 0), list(), loading_constraints = loading))
    result
  }
  legacy <- f(c(TRUE, TRUE))
  expect_equal(ncol(legacy$Vi), 1L)
  both <- f(c(TRUE, TRUE), constraints)
  expect_length(seen[[2]]$Q1, 4L)
  expect_equal(seen[[2]]$Q1[3:4], lapply(constraints, `[[`, "Q1"))
  expect_equal(seen[[2]]$Q2[3:4], lapply(constraints, `[[`, "Q2"))
  expect_equal(ncol(both$Vi), 0L) # block b has a 90-degree loading angle
  one <- f(c(TRUE, FALSE), constraints)
  expect_length(seen[[3]]$Q1, 3L)
  expect_equal(seen[[3]]$Q1[[3]], constraints[[1]]$Q1)
  expect_equal(ncol(one$Vi), 1L)
  expect_equal(as.numeric(one$loadingAngles), c(0, 90))
})

test_that("joint loading constraints work with the numerical CCP solver", {
  V <- matrix(c(1, 0, 0), 3)
  U <- matrix(c(1, 0), 2)
  X <- matrix(c(2, 0, 0, 1, 0, 0), 2, 3)
  local_mocked_bindings(ccpOutVisualMJ = function(...) NULL, .package = "DIVAS")
  capture.output(fit <- DJIVEJointStrucEstimateJP(list(V, V), list(U, U),
    c(10, 10), c(10, 10), c(1, 1), dataname = c("a", "b"),
    loading_datablock = list(X, X)))
  expect_equal(ncol(fit$outMap[["3"]]), 1L)
  expect_true(all(fit$loadingAnglesMap[["3"]] <= 10.1))
})

test_that("main supplies one fixed latent loading observation rather than the fitted signal", {
  continuous <- matrix(seq_len(12), 2, 6)
  raw <- data.frame(a = factor(c("a", "a", "a", "a", "b", "b")),
                    b = factor(c("x", "x", "y", "z", "z", "x")))
  captured <- NULL
  phase1 <- function(x) list(
    VBars = list(matrix(0, ncol(x), 0)), UBars = list(matrix(0, nrow(x), 0)),
    phiBars = 90, psiBars = 90, rBars = 0L,
    EHats = list(x), singVals = list(0), singValsHat = list(0), rSteps = list(0L),
    VVHatCacheBars = list(list()), UUHatCacheBars = list(list()))
  local_mocked_bindings(
    DJIVESignalExtractJP = function(datablock, ...) phase1(datablock[[1]]),
    DIVASCHOIRSignalExtract = function(datablock, ...) {
      x <- datablock[[1]]
      p <- phase1(x)
      p$rBars <- 1L
      c(p, list(preparedBlocks = datablock,
        analysisBlocks = list(cat = matrix(0, nrow(x), ncol(x), dimnames = dimnames(x))),
        estimation = list(list(mu = attr(x, "divaschoir_setup")$mu))))
    },
    DJIVEJointStrucEstimateJP = function(..., loading_datablock) {
      captured <<- loading_datablock
      stop("loading matrices captured")
    }, .package = "DIVAS"
  )
  for (method in c("mca", "nuclear_norm", "rank_constrained_nuclear_norm")) {
    expect_error(DIVASmain(continuous_datablock = list(cont = continuous),
      categorical_datablock = list(cat = raw), categorical_method = method,
      rowCent = TRUE, iprint = FALSE, seed = 17), "loading matrices captured")
    expected <- MatCenterDIVASCHOIR(raw, method = method)
    if (method != "mca") {
      setup <- attr(expected, "divaschoir_setup")
      expected <- choir_latent_loading_matrix(expected, matrix(0, nrow(expected), ncol(expected),
        dimnames = dimnames(expected)), setup$mu, setup$groups, seed = 17)
    }
    expect_equal(captured[[1]], MatCenterJP(continuous, FALSE, TRUE))
    expect_equal(captured[[2]], expected)
    expect_equal(as.numeric(rowMeans(captured[[2]])), rep(0, nrow(expected)), tolerance = 1e-12)
    expect_true(any(captured[[2]] != 0))
  }
  # The indicator option remains available for comparison.
  expect_error(DIVASmain(continuous_datablock = list(cont = continuous),
    categorical_datablock = list(cat = raw), categorical_method = "rank_constrained_nuclear_norm",
    categorical_joint_loading_representation = "centered_indicator", iprint = FALSE),
    "loading matrices captured")
  observed <- MatCenterDIVASCHOIR(raw, method = "rank_constrained_nuclear_norm")
  expect_equal(captured[[2]], sweep(observed, 1L, rowMeans(observed), "-"))
  expect_error(DIVASmain(continuous_datablock = list(cont = continuous),
    categorical_datablock = list(cat = raw), categorical_method = "rank_constrained_nuclear_norm",
    seed = 17, categorical_joint_loading_seed = 27, iprint = FALSE), "loading matrices captured")
  setup <- attr(observed, "divaschoir_setup")
  expect_equal(captured[[2]], choir_latent_loading_matrix(observed,
    matrix(0, nrow(observed), ncol(observed), dimnames = dimnames(observed)),
    setup$mu, setup$groups, seed = 27))
  expect_error(DIVASmain(continuous_datablock = list(cont = continuous),
    categorical_datablock = list(cat = raw), joint_loading_constraint = FALSE,
    iprint = FALSE), "loading matrices captured")
  expect_null(captured)
})
