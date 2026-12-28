# Categorical reconstruction with fixed subject directions.
# Fit every retained component together; components add in logit space.
choir_reconstruct <- function(observed, V, order, ranks, max_iter = 1000L, tol = 1e-8) {
  # 1. Recover the observed indicators, even when extraction used MCA.
  if (identical(attr(observed, "divaschoir_method"), "mca")) {
    p <- attr(observed, "divaschoir_p_hat")
    z <- sweep(sweep(observed, 1L, sqrt(p), "*"), 1L, p, "+")
    if (anyNA(z) || any(abs(z - round(z)) > 1e-7))
      stop("MCA input cannot be recovered as one-hot observations.")
    z <- round(z)
    attr(z, "divaschoir_method") <- "nuclear_norm"
  } else z <- MatCenterDIVASCHOIR(observed, method = "nuclear_norm")
  metadata <- attr(z, "divaschoir_variable_levels")
  groups <- lapply(metadata, function(variable) match(variable$rows, rownames(z)))
  if (anyNA(unlist(groups)) || anyNA(z) || any(!z %in% c(0, 1)) ||
      any(vapply(groups, function(rows) any(colSums(z[rows, , drop = FALSE]) != 1), logical(1))))
    stop("Categorical reconstruction requires complete one-hot responses and category metadata.")
  if (any(rowSums(z) == 0)) stop("Remove unobserved levels before unpenalized categorical reconstruction.")
  n <- ncol(z); d <- nrow(z)
  if (is.null(V)) V <- matrix(0, n, 0L)
  if (!is.matrix(V) || nrow(V) != n || any(!is.finite(V)) ||
      length(order) != length(ranks) || anyNA(ranks) || any(!is.finite(ranks)) || any(ranks < 1L) ||
      any(ranks != as.integer(ranks)) || sum(ranks) != ncol(V))
    stop("Categorical reconstruction basis, component order and ranks do not match.")
  if (!is.null(rownames(V)) && !is.null(colnames(z)) &&
      !identical(rownames(V), colnames(z))) stop("Categorical responses and subject scores are misaligned.")
  # Center fixed scores so eta has zero subject mean; retain each component span.
  score_means <- colMeans(V)
  V <- sweep(V, 2L, score_means, "-")
  r <- ncol(V)
  if (r > 0L && qr(V)$rank < r) stop("Centered categorical score directions must be linearly independent.")
  mu <- log(rowMeans(z))
  for (rows in groups) mu[rows] <- mu[rows] - mean(mu[rows])
  baseline_theta <- matrix(mu, d, n)
  baseline_nll <- -sum(z * choir_log_softmax(baseline_theta, groups))

  # 2. Convex multinomial likelihood with within-variable identifiability.
  B <- matrix(0, d, r)
  status <- "intercept_only"
  solver_details <- list()
  if (r > 0L) {
    mu_variable <- CVXR::Variable(c(d, 1L))
    B_variable <- CVXR::Variable(c(d, r))
    theta <- mu_variable %*% matrix(1, 1L, n) + B_variable %*% t(V)
    group_matrix <- matrix(0, length(groups), d)
    loss <- 0
    for (j in seq_along(groups)) {
      rows <- groups[[j]]
      group_matrix[j, rows] <- 1
      logits <- theta[rows, , drop = FALSE]
      loss <- loss + sum(CVXR::log_sum_exp(logits, axis = 2L, keepdims = TRUE)) -
        sum(z[rows, , drop = FALSE] * logits)
    }
    problem <- CVXR::Problem(CVXR::Minimize(loss), list(
      group_matrix %*% mu_variable == 0, group_matrix %*% B_variable == 0))
    status <- choir_reconstruction_cone_status(problem, max_iter, tol)
    if (status %in% c("optimal_inaccurate", "solver_error")) {
      # The summed likelihood can be poorly scaled for larger cohorts. Scaling
      # by n leaves its minimizer and all constraints unchanged.
      warning("Retrying categorical reconstruction with mean likelihood after cone solver status: ", status)
      problem <- CVXR::Problem(CVXR::Minimize(loss / n), list(
        group_matrix %*% mu_variable == 0, group_matrix %*% B_variable == 0))
      status <- choir_reconstruction_cone_status(problem, max_iter, tol)
    }
    if (status %in% c("optimal_inaccurate", "solver_error")) {
      # Conditional on V, categorical variables have disjoint coefficients and
      # constraints. Separate cone programs minimize the identical likelihood,
      # while avoiding one large exponential-cone system.
      warning("Retrying categorical reconstruction separately by variable.")
      for (rows in groups) {
        k <- length(rows)
        intercept <- CVXR::Variable(c(k, 1L))
        coefficients <- CVXR::Variable(c(k, r))
        logits <- intercept %*% matrix(1, 1L, n) + coefficients %*% t(V)
        variable_loss <- sum(CVXR::log_sum_exp(logits, axis = 2L, keepdims = TRUE)) -
          sum(z[rows, , drop = FALSE] * logits)
        ones <- matrix(1, 1L, k)
        variable_problem <- CVXR::Problem(CVXR::Minimize(variable_loss / n), list(
          ones %*% intercept == 0, ones %*% coefficients == 0))
        variable_status <- choir_reconstruction_cone_status(variable_problem, max_iter, tol)
        if (variable_status %in% c("optimal_inaccurate", "solver_error")) {
          # A small unconstrained reference-category parameterization avoids
          # exponential cones. Verify likelihood stationarity independently.
          warning("Checking categorical reconstruction by direct likelihood optimization for ",
                  rownames(z)[rows[1L]], ".")
          direct <- choir_reconstruct_variable_optim(z[rows, , drop = FALSE], V,
            if (variable_status == "solver_error") mu[rows] else as.numeric(CVXR::value(intercept)),
            if (variable_status == "solver_error") B[rows, , drop = FALSE] else matrix(CVXR::value(coefficients), k, r), max_iter, tol)
          mu[rows] <- direct$mu
          B[rows, ] <- direct$B
          solver_details[[length(solver_details) + 1L]] <- list(
            variable = rownames(z)[rows[1L]], backend = "BFGS_stationarity_checked",
            cvxr_status = variable_status, mean_gradient = direct$gradient,
            convergence = direct$convergence)
        } else {
          if (!identical(variable_status, "optimal"))
            stop("Categorical reconstruction did not converge for ", rownames(z)[rows[1L]],
                 "; CVXR status: ", variable_status)
          mu[rows] <- as.numeric(CVXR::value(intercept))
          B[rows, ] <- matrix(CVXR::value(coefficients), k, r)
        }
      }
      status <- "optimal"
    } else {
      if (!identical(status, "optimal"))
        stop("Categorical reconstruction did not converge; CVXR status: ", status)
      mu <- as.numeric(CVXR::value(mu_variable))
      B <- matrix(CVXR::value(B_variable), d, r)
    }
    for (rows in groups) {
      mu[rows] <- mu[rows] - mean(mu[rows])
      B[rows, ] <- sweep(B[rows, , drop = FALSE], 2L, colMeans(B[rows, , drop = FALSE]), "-")
    }
  }

  # 3. Reconstruct additive natural-parameter components and probabilities.
  dimnames(B) <- list(rownames(z), colnames(V))
  eta <- B %*% t(V)
  dimnames(eta) <- dimnames(z)
  theta <- sweep(eta, 1L, mu, "+")
  log_probs <- choir_log_softmax(theta, groups)
  near_boundary <- max(abs(theta)) > 30 || any(exp(log_probs) < 1e-10)
  if (near_boundary) warning("Categorical reconstruction has extreme logits; a finite unpenalized MLE may not exist.")
  blocks <- loadings <- list()
  offset <- 0L
  for (j in seq_along(order)) {
    cols <- offset + seq_len(ranks[j])
    key <- as.character(order[j])
    loadings[[key]] <- B[, cols, drop = FALSE]
    blocks[[key]] <- B[, cols, drop = FALSE] %*% t(V[, cols, drop = FALSE])
    dimnames(blocks[[key]]) <- dimnames(z)
    offset <- offset + ranks[j]
  }
  list(matBlockMap = blocks, matLoadingMap = loadings, mu = setNames(mu, rownames(z)),
       eta = eta, theta = theta, probabilities = exp(log_probs), residual = z - exp(log_probs),
       basis = V, score_means = score_means, nll = -sum(z * log_probs),
       baseline_nll = baseline_nll, status = status, near_boundary = near_boundary,
       solver_details = solver_details,
       method = "multinomial_fixed_scores")
}

choir_reconstruction_cone_status <- function(problem, max_iter, tol) {
  tryCatch({
    CVXR::psolve(problem, solver = "CLARABEL", num_iter = max_iter,
                 abstol = tol, reltol = tol, feastol = tol)
    CVXR::status(problem)
  }, error = function(e) {
    warning("Categorical reconstruction cone solver failed: ", conditionMessage(e))
    "solver_error"
  })
}

# Minimize the same multinomial likelihood in an identifiable reference-category
# parameterization, then return coefficients centered within the variable.
choir_reconstruct_variable_optim <- function(z, V, mu, B, max_iter, tol) {
  n <- ncol(z); k <- nrow(z); q <- ncol(V) + 1L
  design <- cbind(1, V)
  original_design <- design
  # Orthonormal coordinates improve conditioning without changing the fixed
  # score span or the unpenalized likelihood. Transform coefficients back below.
  design_qr <- qr(design)
  design <- qr.Q(design_qr) * sqrt(n)
  transform <- qr.coef(design_qr, design)
  initial <- cbind(mu, B)
  initial <- initial[-k, , drop = FALSE] - rep(initial[k, ], each = k - 1L)
  if (any(!is.finite(initial))) initial[] <- 0
  initial <- initial %*% t(solve(transform))
  evaluate <- function(parameters, gradient = FALSE) {
    logits <- rbind(matrix(parameters, k - 1L, q) %*% t(design), 0)
    log_probs <- choir_log_softmax(logits, list(seq_len(k)))
    if (gradient) return(as.vector((exp(log_probs) - z)[-k, , drop = FALSE] %*% design / n))
    -sum(z * log_probs) / n
  }
  result <- stats::optim(as.vector(initial), evaluate,
    function(parameters) evaluate(parameters, TRUE), method = "BFGS",
    control = list(maxit = max(1000L, max_iter), reltol = 1e-13))
  # Likelihood changes can round to zero before the gradient is accurate enough,
  # particularly near separation. Polish using the analytic multinomial Hessian
  # and a line search; the objective and acceptance tolerance remain unchanged.
  for (iteration in seq_len(200L)) {
    grad <- evaluate(result$par, TRUE)
    if (max(abs(grad)) < 1e-8) break
    probabilities <- exp(choir_log_softmax(
      rbind(matrix(result$par, k - 1L, q) %*% t(design), 0), list(seq_len(k))))
    hessian <- matrix(0, (k-1L)*q, (k-1L)*q)
    for (a in seq_len(k-1L)) for (b in seq_len(k-1L)) {
      ia <- a + (seq_len(q)-1L)*(k-1L)
      ib <- b + (seq_len(q)-1L)*(k-1L)
      weight <- probabilities[a,] * ((a==b)-probabilities[b,])
      hessian[ia,ib] <- crossprod(design, design * weight) / n
    }
    spectrum <- eigen(hessian, symmetric=TRUE)
    step <- as.vector(spectrum$vectors %*%
      (crossprod(spectrum$vectors,grad) / pmax(spectrum$values,1e-12)))
    scale <- min(1, 20/max(abs(step)))
    old_value <- evaluate(result$par)
    accepted <- FALSE
    for (backtrack in seq_len(50L)) {
      candidate <- result$par - scale*step
      value <- evaluate(candidate)
      if (is.finite(value) && value <= old_value - 1e-4*scale*sum(grad*step) + 1e-14) {
        result$par <- candidate;result$value <- value;accepted <- TRUE;break
      }
      scale <- scale/2
    }
    if (!accepted) break
  }
  coefficients <- rbind(matrix(result$par, k - 1L, q), 0) %*% t(transform)
  log_probs <- choir_log_softmax(coefficients %*% t(original_design), list(seq_len(k)))
  gradient <- max(abs((exp(log_probs) - z) %*% original_design / n))
  if (!is.finite(result$value) || any(!is.finite(result$par)) ||
      !is.finite(gradient) || gradient > max(1e-6, tol))
    stop("Direct categorical reconstruction failed its likelihood gradient check: ", gradient)
  coefficients <- sweep(coefficients, 2L, colMeans(coefficients), "-")
  list(mu = coefficients[, 1L], B = coefficients[, -1L, drop = FALSE],
       gradient = gradient, convergence = result$convergence)
}
