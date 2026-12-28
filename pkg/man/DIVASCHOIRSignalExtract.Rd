\name{DIVASCHOIRSignalExtract}
\alias{DIVASCHOIRSignalExtract}
\title{Categorical signal extraction for DIVAS-CHOIR}
\usage{
DIVASCHOIRSignalExtract(datablock, nsim = 400, iplot = FALSE,
  cull = 0.5,
  seed = NULL, fixed_rank = NULL,
  cull_rank = FALSE, method = c("mca", "nuclear_norm", "rank_constrained_nuclear_norm"), lambda_grid = NULL,
  simulate_null = TRUE, bootstrap_tol = 1e-7, null_nsim = 1000L,
  rank_grid = NULL, cull_loadings = FALSE)
}
\arguments{
\item{simulate_null}{Compute null-angle diagnostics; required when rank culling is enabled.}
\item{bootstrap_tol}{Positive nuclear refit convergence tolerance. Original/CV fits use 1e-7. Rank-constrained null and bootstrap refits can use up to 5000 iterations.}
\item{null_nsim}{Positive integer number of categorical null simulations, independent of nsim bootstrap samples. Defaults to 1000.}
\item{datablock}{A list of raw categorical data frames (subjects by variables), or tagged matrices prepared for the selected method. The extractor prepares original and bootstrap inputs.}
\item{nsim}{Number of bootstrap samples.}
\item{iplot}{Whether to plot singular values.}
\item{cull}{Multiplier applied to the fifth percentile of the simulated categorical null angles for rank culling. Defaults to 0.5 for all categorical methods.}
\item{seed}{Optional random seed.}
\item{fixed_rank}{Optional initial latent signal rank, either shared or one value per block, before culling. Nuclear fits are truncated to the leading singular components at this rank. Rank-constrained nuclear norm treats this value as a fixed maximum rank (zero is allowed).}
\item{method}{Estimator used for observed, null and bootstrap data: "mca", "nuclear_norm", or "rank_constrained_nuclear_norm". Nuclear norm fits multinomial likelihood with a nuclear-norm penalty on centered eta. Five-fold response CV selects lambda. The selected lambda stays fixed in null and bootstrap fits; their fitted ranks may differ. Rank-constrained nuclear norm uses proximal gradient fitting with an explicit rank constraint and joint rank/penalty CV unless fixed_rank is supplied.}
\item{lambda_grid}{Optional finite nonnegative penalties in absolute units for nuclear five-fold response CV selection. NULL uses factors 1.05, 0.75, 0.45, 0.25, and 0.1 times the intercept-only score spectral norm (computed separately within each training fold for rank-constrained nuclear norm). Ignored for MCA.}
\item{rank_grid}{Optional nonnegative integer rank caps for rank-constrained nuclear-norm CV. Caps are reduced to the feasible rank of each block. NULL initially searches 0 through min(10, feasible rank) and expands a binding upper boundary. Ignored when fixed_rank is supplied or when using another estimator.}
\item{cull_rank}{Apply rank culling using simulated categorical null angles. Defaults to FALSE, retaining all initial signal directions. No direction is forced to remain. If none pass, return rank zero, empty bases and caches, and 90-degree angle placeholders.}
\item{cull_loadings}{When rank culling is enabled, also require the loading perturbation angle to be below the same fraction of its own null bound. Defaults to FALSE (score-only culling). A degenerate loading null bound of approximately zero is uninformative and is not used to cull.}
}
\value{
A list containing categorical signal bases, ranks, singular values, bootstrap angle bounds, and \code{nullAngleCaches}, plus \code{estimation} with method, rank and penalty diagnostics. Each null cache contains null_nsim sample-space (\code{subject}) and category-space (\code{feature}) angles in degrees when calibration is performed.
}
\description{
Computes categorical signal spaces and bootstrap angle bounds with method-specific preparation: centered/scaled indicators for MCA, unchanged one-hot data and latent centering for nuclear likelihood.
}
\details{
Nuclear selection uses five-fold response cross-validation. All category
indicators of a held-out subject-variable outcome are excluded together.
The same folds (seed 20261019) are used at every candidate, preserving
the caller's random state. The original nuclear-norm method warm-starts fits
along decreasing penalties.
Each candidate needs five fits; the winner is then refitted on all observations.
The criterion is average held-out negative log probability. For the original
nuclear-norm method a nonconverged fit stops the run; increase the iteration
limit before retrying.
Ties favor the larger penalty. For rank-constrained nuclear norm, folds are
stratified by category and preserve training responses for every subject.
Singleton responses are retained in training and excluded from scoring.
Default penalty multipliers are calibrated on training data and rescaled on all
observations for the final fit. The CV diagnostic table records the rank cap,
penalty, held-out loss and convergence per candidate; nonconverged candidates
are excluded with a warning. Numerical ties favor a smaller rank cap, then
the larger penalty. Proximal fits start from the intercept-only model.
The selected penalty is fixed in all null and bootstrap fits. Rank-zero observed
fits return empty signal spaces. Missing bootstrap directions receive a
90-degree perturbation bound and zero projection-cache columns. Zero-rank null
fits have undefined (NA) angles; null-angle culling is unavailable if no valid
calibration remains. Diagnostics record the actual refit ranks and valid null draws.
For rank-constrained nuclear norm, signal bootstrap refits fix the selected
penalty and constrain the maximum rank to the realized initial rank, rather
than the CV-selected rank cap. After culling, refits constrain the maximum rank
to the retained rank. The intercept is re-estimated during both signal
bootstrap stages, and the fitted rank may shrink further. Cross-validation
is not repeated. The estimation diagnostics include the rank caps and fixed
penalty used for these stages.

The null model uses the observed empirical category marginals. Its intercept is
the within-variable centered log of those probabilities, so softmax recovers the
marginals exactly. Nuclear null fits hold this observed-data intercept fixed and
optimize only eta at the selected penalty; observed and bootstrap fits estimate
their intercepts freely. Compare each of
null_nsim null draws' leading directions to the fixed signal subspaces
estimated from the observed block before rank culling, using the orthogonal
projection length. The reference spaces are the observed right singular
vectors for subjects and left singular vectors for categories. For nuclear
norm, only nonzero fitted null directions are used.
}
