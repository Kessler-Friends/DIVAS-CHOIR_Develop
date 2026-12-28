#' Data integration via analysis of subspaces
#'
#' Main function for DIVAS analysis. Given a list of data blocks with matched columns (samples), will return identified joint
#' structure with diagnostic plots.
#'
#' @param datablock A list of matrices with the same number of columns (samples).
#' @param nsim Number of bootstrap resamples for inferring angle bounds.
#' @param iprint Whether to print diagnostic figures.
#' @param colCent Whether to column centre the input data blocks.
#' @param rowCent Whether to row centre the input data blocks.
#' @param figdir If not NULL, then diagnostic plots will be saved to this directory.
#' @param seed Optional. An integer to set the seed for the random number generator to ensure reproducibility of the bootstrap analysis. Default is `NULL`.
#' @param ReturnDetail Logical. If FALSE (default), return a compact result list focusing on the most user-relevant elements to save storage space. If TRUE, return the full detailed result structure.
#'
#' @param continuous_datablock Optional alias for datablock, for calls using the categorical interface.
#' @param categorical_datablock A list of categorical matrices or data.frames. Data.frames have samples as rows and categorical variables as columns; matrices have categories as rows and samples as columns.
#' @param categorical_rank Optional latent signal rank. Nuclear fits retain this many
#'   leading singular components after selecting lambda by five-fold response CV;
#'   rank-constrained nuclear norm uses this value as a fixed maximum rank (including zero).
#' @param categorical_cull Apply rank culling using simulated categorical null angles. Defaults to FALSE, retaining the initial categorical rank.
#' @param categorical_method Either mca, nuclear_norm, or rank_constrained_nuclear_norm.
#'   Nuclear norm selects lambda by five-fold response CV, fixing lambda and
#'   truncating to the requested rank in refits. Rank-constrained nuclear norm
#'   uses an explicit rank constraint and proximal gradient fitting with joint
#'   rank/penalty selection by five-fold response CV.
#' @param categorical_lambda_grid Optional finite nonnegative nuclear penalties
#'   to score by five-fold response CV. NULL uses factors 1.05, 0.75, 0.45, 0.25, and 0.1 times
#'   the intercept-only score spectral norm (computed per training fold for
#'   rank-constrained nuclear norm). Ignored for MCA.
#' @param categorical_rank_grid Optional nonnegative integer rank caps for
#'   rank-constrained nuclear-norm CV. NULL searches 0 through min(10, feasible rank)
#'   and expands a binding upper boundary. Caps above the feasible rank are reduced.
#'   Ignored if categorical_rank is supplied or another estimator is used.
#' @param categorical_simulate_null Compute categorical null diagnostics; required for culling.
#' @param categorical_bootstrap_tol Nuclear refit tolerance; original/CV fits retain 1e-7.
#' @param categorical_null_nsim Number of categorical null simulations (default 1000),
#'   separate from nsim bootstrap samples.
#' @param categorical_cull_fraction Multiplier of the categorical null-angle bound,
#'   in (0, 1]. Defaults to 0.5 for all categorical methods.
#' @param categorical_cull_loadings If categorical culling is enabled, also
#'   require the loading-space perturbation to pass its relative null-angle
#'   cutoff when informative. Defaults to FALSE (score-only culling).
#' @param joint_loading_constraint Include loading-space feasibility constraints
#'   for both continuous and categorical blocks in joint estimation (default TRUE).
#'   Uses the preprocessed continuous/MCA observations and a categorical
#'   loading representation for multinomial estimators. FALSE retains the legacy search.
#' @param categorical_joint_loading_representation For multinomial estimators,
#'   "latent_utility" (default) uses a conditional Gumbel utility draw centered
#'   across subjects and within each variable's categories. "centered_indicator"
#'   retains the experimental probability-scale proxy. Ignored for MCA.
#' @param categorical_joint_loading_seed Optional independent seed for latent
#'   loading draws, defaulting to seed. Each block uses a distinct derived seed;
#'   NULL with seed=NULL uses the current random stream. Does not affect signal fitting.
#' @importFrom MASS ginv
#' @return A list containing DIVAS integration results. Most important ones include
#'   \describe{
#'     \item{matBlocks}{List of scores representing shared and partially shared joint structures.}
#'     \item{matLoadings}{List of loadings linking features in each data block with scores.}
#'     \item{keyIdxMap}{Mapping between indices of the previous lists and data blocks.}
#'     \item{Scores}{A comprehensive matrix with samples as rows and all component scores as columns. Column names follow the pattern "Block1+Block2-Y" for joint structures (e.g., "RNA+PRO-1") and "BlockName-Individual-Y" for individual structures. (Renamed from sampleScoreMatrix for clarity)}
#'     \item{scoresList}{List of recalculated scores computed as X^T * Loadings for each data block, offering an alternative to the original scores. (Renamed from Scores for clarity)}
#'     \item{Loadings}{List of inverse loadings matrices for each data block. Each element is a features × components matrix, where rows are features and columns are components (e.g., "RNA+PRO+MIC-1", "RNA-1", etc.). Provides better biological interpretability than original matLoadings.}
#'     \item{LoadingsNames}{A list of character vectors per data block, each listing available component names in Loadings[[block]].}
#'   }
#'   The compact result contains Scores, scoresList, Loadings, and LoadingsNames.
#'   Set ReturnDetail = TRUE to include the internal results and diagnostic_plots.
#'   See Details for more explanations.
#'
#' @details
#' Categorical reconstruction fits unpenalized multinomial likelihood on all fixed
#' retained score directions. Categorical Loadings are category coefficients, and
#' scoresList contains fixed centered scores. categoricalReconstruction includes
#' intercepts, component logits, probabilities, residuals and solver diagnostics.
#' Continuous blocks retain least-squares reconstruction and inverse loadings.
#' DIVASmain returns a list containing all important information returned from the DIVAS algorithm.
#' For users, the most important ones are scores (matBlocks), loadings (matLoadings) and an index
#' book (keyIdxMap) explaining what joint structures each score or loading matrix correpsond to.
#'
#' matBlocks is a list containing scores. Each element of matBlocks is indexed by a number.
#' For example, suppose one of the indices is "7", then keyIdxMap[["7"]] contains indices of data blocks
#' corresponding to the index 7. That is, matBlocks[["7"]] contains the scores for all samples
#' representing the joint structures of data blocks in keyIdxMap[["7"]].
#'
#' @references
#' Prothero, J., Jiang, M., Hannig, J., Tran-Dinh, Q., Ackerman, A. and Marron, J. S. (2024).
#' Data integration via analysis of subspaces (DIVAS). Test.
#'
#'
#' @export
DIVASmain <- function(
    datablock = NULL, nsim = 400, iprint = TRUE, colCent = FALSE, rowCent = FALSE,
    figdir = NULL, seed = NULL, ReturnDetail = FALSE,
    categorical_datablock = NULL, categorical_rank = NULL,
    categorical_cull = FALSE, continuous_datablock = NULL,
    categorical_method = c("mca", "nuclear_norm", "rank_constrained_nuclear_norm"), categorical_lambda_grid = NULL,
    categorical_simulate_null = TRUE, categorical_bootstrap_tol = 1e-7,
    categorical_null_nsim = 1000L,
    categorical_cull_fraction = 0.5,
    categorical_rank_grid = NULL,
    categorical_cull_loadings = FALSE,
    joint_loading_constraint = TRUE,
    categorical_joint_loading_representation = c("latent_utility", "centered_indicator"),
    categorical_joint_loading_seed = NULL
  ){
  categorical_method <- match.arg(categorical_method)
  categorical_joint_loading_representation <- match.arg(categorical_joint_loading_representation)
  if (!is.null(categorical_joint_loading_seed) &&
      (!is.numeric(categorical_joint_loading_seed) || length(categorical_joint_loading_seed) != 1L ||
       !is.finite(categorical_joint_loading_seed) ||
       categorical_joint_loading_seed != trunc(categorical_joint_loading_seed) ||
       abs(categorical_joint_loading_seed) > .Machine$integer.max)) {
    stop("categorical_joint_loading_seed must be NULL or a finite integer seed.")
  }
  if (!is.logical(joint_loading_constraint) || length(joint_loading_constraint) != 1L ||
      is.na(joint_loading_constraint)) {
    stop("joint_loading_constraint must be TRUE or FALSE.")
  }
  if (!is.logical(categorical_cull_loadings) || length(categorical_cull_loadings) != 1L ||
      is.na(categorical_cull_loadings)) {
    stop("categorical_cull_loadings must be TRUE or FALSE.")
  }
  if (!is.numeric(categorical_cull_fraction) || length(categorical_cull_fraction) != 1L ||
      !is.finite(categorical_cull_fraction) || categorical_cull_fraction <= 0 ||
      categorical_cull_fraction > 1) {
    stop("categorical_cull_fraction must be a number in (0, 1].")
  }
  if (!is.null(continuous_datablock)) {
    if (!is.null(datablock)) {
      stop("Supply only one of `datablock` and `continuous_datablock`.")
    }
    datablock <- continuous_datablock
  }
  datablock <- if (is.null(datablock)) list() else datablock
  categorical_datablock <- if (is.null(categorical_datablock)) list() else categorical_datablock
  # Initialize parameters
  nb <- length(datablock)
  dataname <- names(datablock)
  if(is.null(dataname) && nb > 0){
    warning("Input datablock is unnamed, generic names for data blocks generated.")
    dataname <- paste0("Datablock", 1:nb)
  }

  if (any(vapply(datablock, function(i) {
    !is.matrix(i)
  }, logical(1)))) {
    stop("datablock must be a list of matrices")
  }

  if (nb + length(categorical_datablock) == 0) {
    stop("Supply at least one continuous or categorical data block.")
  }

  # Initialize categorical parameters
  categorical_nb <- length(categorical_datablock)
  categorical_dataname <- names(categorical_datablock)
  if(is.null(categorical_dataname) && categorical_nb > 0){
    warning("Input categorical_datablock is unnamed, generic names for categorical data blocks generated.")
    categorical_dataname <- paste0("CategoricalDatablock", 1:categorical_nb)
  }

  # Some tuning parameters for algorithms
  theta0 <- 45
  optArgin <- list(0.5, 1000, 1.05, 50, 1e-3, 1e-3)
  filterPerc <- 1 - (2 / (1 + sqrt(5))) # "Golden Ratio"
  noisepercentile <- rep(0.5, nb)


  rowSpaces <- vector("list", nb)
  # datablockc <- vector("list", nb)
  for (ib in seq_len(nb)) {
    rowSpaces[[ib]] <- 0
    datablock[[ib]] <- MatCenterJP(datablock[[ib]], colCent, rowCent)
  }

  categorical_responses <- categorical_datablock

  # Prepare observed categorical blocks alongside the continuous blocks above.
  # Bootstrap draws are still prepared within categorical signal extraction.
  if (categorical_nb > 0) {
    categorical_datablock <- lapply(categorical_datablock, function(block)
      MatCenterDIVASCHOIR(block, method = categorical_method))
  }

  # Step 1: Estimate signal space and perturbation angle
  if (nb > 0) {
    Phase1_continuous <- DJIVESignalExtractJP(
      datablock = datablock, nsim = nsim,
      iplot = FALSE, colCent = colCent, rowCent = rowCent, cull = filterPerc, noisepercentile = noisepercentile,
      seed = seed
    )
  } else {
    Phase1_continuous <- list(
      VBars = list(), UBars = list(), phiBars = numeric(), psiBars = numeric(),
      EHats = list(), rBars = numeric(), singVals = list(), singValsHat = list(),
      rSteps = list(), VVHatCacheBars = list(), UUHatCacheBars = list()
    )
  }

  # Step 1: Estimate categorical signal space
  if (categorical_nb > 0) {
    Phase1_categorical <- DIVASCHOIRSignalExtract(
      datablock = categorical_datablock,
      nsim = nsim,
      iplot = FALSE,
      cull = categorical_cull_fraction,
      seed = seed,
      fixed_rank = categorical_rank,
      cull_rank = categorical_cull,
      method = categorical_method,
      lambda_grid = categorical_lambda_grid,
      simulate_null = categorical_simulate_null, bootstrap_tol = categorical_bootstrap_tol,
      null_nsim = categorical_null_nsim, rank_grid = categorical_rank_grid,
      cull_loadings = categorical_cull_loadings
    )
    categorical_datablock <- Phase1_categorical$preparedBlocks
  } else {
    Phase1_categorical <- list(
      VBars = list(), UBars = list(), phiBars = numeric(), psiBars = numeric(),
      EHats = list(), rBars = numeric(), singVals = list(), singValsHat = list(),
      rSteps = list(), VVHatCacheBars = list(), UUHatCacheBars = list()
    )
  }

  Phase1 <- list(
    VBars = c(Phase1_continuous$VBars, Phase1_categorical$VBars),
    UBars = c(Phase1_continuous$UBars, Phase1_categorical$UBars),
    phiBars = c(Phase1_continuous$phiBars, Phase1_categorical$phiBars),
    psiBars = c(Phase1_continuous$psiBars, Phase1_categorical$psiBars),
    EHats = c(Phase1_continuous$EHats, Phase1_categorical$EHats),
    rBars = c(Phase1_continuous$rBars, Phase1_categorical$rBars),
    singVals = c(Phase1_continuous$singVals, Phase1_categorical$singVals),
    singValsHat = c(Phase1_continuous$singValsHat, Phase1_categorical$singValsHat),
    rSteps = c(Phase1_continuous$rSteps, Phase1_categorical$rSteps),
    VVHatCacheBars = c(Phase1_continuous$VVHatCacheBars, Phase1_categorical$VVHatCacheBars),
    UUHatCacheBars = c(Phase1_continuous$UUHatCacheBars, Phase1_categorical$UUHatCacheBars)
  )

  # Continue the original DIVAS pipeline with both types of signal spaces.
  continuous_nb <- nb
  categorical_analysis <- if (categorical_nb > 0) Phase1_categorical$analysisBlocks else list()
  # The joint constraint must use observed data, not the fitted low-rank
  # natural-parameter matrix whose image already lies in the estimated space.
  # For multinomial blocks the default is one fixed conditional Gumbel draw
  # on the fitted logit scale; reuse the same matrix for every candidate.
  latent_seed <- if (is.null(categorical_joint_loading_seed)) seed else categorical_joint_loading_seed
  categorical_loading_seeds <- rep(NA_integer_, categorical_nb)
  categorical_loading_blocks <- if (joint_loading_constraint) lapply(seq_len(categorical_nb), function(ib) {
    if (Phase1_categorical$rBars[ib] == 0L) return(NULL)
    x <- categorical_datablock[[ib]]
    if (categorical_method == "mca") return(x)
    if (categorical_joint_loading_representation == "centered_indicator")
      return(sweep(x, 1L, rowMeans(x), "-"))
    block_seed <- if (is.null(latent_seed)) NULL else
      as.integer((as.double(latent_seed) + ib - 1) %% .Machine$integer.max)
    if (!is.null(block_seed)) categorical_loading_seeds[ib] <<- block_seed
    choir_latent_loading_matrix(x, categorical_analysis[[ib]],
      Phase1_categorical$estimation[[ib]]$mu,
      attr(x, "divaschoir_setup")$groups, seed = block_seed)
  }) else list()
  if (joint_loading_constraint) names(categorical_loading_blocks) <- categorical_dataname
  names(categorical_loading_seeds) <- categorical_dataname
  loading_datablock <- if (joint_loading_constraint) c(datablock, categorical_loading_blocks) else NULL
  datablock <- c(datablock, categorical_analysis)
  dataname <- c(dataname, categorical_dataname)
  nb <- length(datablock)
  n <- ncol(datablock[[1]]) # Get number of samples

  # ---- Extract sample IDs from column names ----
  # Assumes all data blocks have the same samples in the same order
  sample_ids <- colnames(datablock[[1]])

  # VBars <- Phase1[[1]]
  # UBars <- Phase1[[2]]
  # phiBars <- Phase1[[3]]
  # psiBars <- Phase1[[4]]
  # rBars <- Phase1[[6]]
  # VVHatCacheBars <- Phase1[[10]]
  # UUHatCacheBars <- Phase1[[11]]


  # Step 2: Estimate joint and partially joint structure
  Phase2 <- DJIVEJointStrucEstimateJP(
    VBars = Phase1$VBars, UBars = Phase1$UBars, phiBars =  Phase1$phiBars, psiBars =  Phase1$psiBars,
    rBars = Phase1$rBars, dataname = dataname, iprint = iprint, figdir = figdir,
    loading_datablock = loading_datablock
  )

  # outMap <- Phase2[[1]]
  # keyIdxMap <- Phase2[[2]]
  # jointBlockOrder <- Phase2[[4]]

  # Step 3: Reconstruct DJIVE decomposition
  outstruct <- DJIVEReconstructMJ(
    datablock = datablock, dataname =  dataname, outMap =  Phase2$outMap,
    keyIdxMap =  Phase2$keyIdxMap, jointBlockOrder =  Phase2$jointBlockOrder, doubleCenter =  0,
    categorical_blocks = c(rep(list(NULL), continuous_nb), categorical_responses)
  )

  outstruct$rBars <- Phase1$rBars
  outstruct$phiBars <- Phase1$phiBars
  outstruct$psiBars <- Phase1$psiBars
  outstruct$VBars <- Phase1$VBars
  outstruct$UBars <- Phase1$UBars
  outstruct$VVHatCacheBars <- Phase1$VVHatCacheBars
  outstruct$UUHatCacheBars <- Phase1$UUHatCacheBars
  outstruct$Phase1_continuous <- Phase1_continuous
  outstruct$Phase1_categorical <- Phase1_categorical
  outstruct$categorical_method <- categorical_method
  outstruct$Phase1_combined <- Phase1
  outstruct$jointBasisMapRaw <- Phase2$outMap
  outstruct$joint_loading_constraint <- joint_loading_constraint
  outstruct$joint_loading_angles <- Phase2$loadingAnglesMap
  outstruct$categorical_joint_loading_representation <- categorical_joint_loading_representation
  outstruct$categorical_joint_loading_seeds <- categorical_loading_seeds
  outstruct$categorical_joint_loading_blocks <- categorical_loading_blocks

  # Automatically generate keymapname from keymapid
  ids <- as.integer(names(outstruct$keyIdxMap))
  num_blocks <- length(dataname)

  keymapname <- sapply(ids, function(id) {
    binary_str <- R.utils::intToBin(id)
    padded_binary_str <- sprintf(paste0("%0", num_blocks, "s"), binary_str)
    binary_chars <- strsplit(padded_binary_str, "")[[1]]
    selected_indices <- which(rev(binary_chars) == '1')
    selected_names <- dataname[selected_indices]
    paste(selected_names, collapse = "+")
  })

  names(keymapname) <- names(outstruct$keyIdxMap)
  outstruct$keymapname <- keymapname
  outstruct$combined_datablock <- datablock
  outstruct$combined_dataname <- dataname
  outstruct$categorical_datablock <- categorical_datablock
  outstruct$categorical_dataname <- categorical_dataname

  diagnostic_plots <- if (any(Phase1$rBars > 0)) tryCatch(
    DJIVEAngleDiagnosticJP(
      datablock = datablock,
      dataname = dataname,
      outstruct = outstruct,
      randseed = if (is.null(seed)) 1 else seed,
      titlestr = "DIVAS diagnostics"
    ),
    error = function(e) {
      warning("Failed to generate DIVAS diagnostic plots: ", conditionMessage(e))
      NULL
    }
  ) else NULL

  outstruct$diagnostic_plots <- diagnostic_plots
  if (!is.null(diagnostic_plots) && !is.null(figdir)) {
    dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
    ggplot2::ggsave(
      filename = file.path(figdir, "rank_breakdown.png"),
      plot = diagnostic_plots$rank,
      width = 12,
      height = 6,
      dpi = 300
    )
    ggplot2::ggsave(
      filename = file.path(figdir, "joint_structure_score_diagnostics.png"),
      plot = diagnostic_plots$score,
      width = 12,
      height = 8,
      dpi = 300
    )
    ggplot2::ggsave(
      filename = file.path(figdir, "joint_structure_loading_diagnostics.png"),
      plot = diagnostic_plots$loading,
      width = 12,
      height = 8,
      dpi = 300
    )
  }

  # ---- Attach sample IDs to results ----
  if (!is.null(sample_ids)) {
    if (iprint) {
      cat("Attaching sample IDs to score matrices (jointBasisMap and indivBasisMap)...\n")
    }
    # For joint structures
    if (length(outstruct$jointBasisMap) > 0) {
      outstruct$jointBasisMap <- lapply(outstruct$jointBasisMap, function(mat) {
        if (!is.null(mat)) rownames(mat) <- sample_ids
        return(mat)
      })
    }
    # For individual structures
    if (length(outstruct$indivBasisMap) > 0) {
      outstruct$indivBasisMap <- lapply(outstruct$indivBasisMap, function(mat) {
        if (!is.null(mat)) rownames(mat) <- sample_ids
        return(mat)
      })
    }
  }

  # ---- Create comprehensive sample-score matrix ----
  if (iprint) {
    cat("Creating comprehensive sample-score matrix...\n")
  }

  # Initialize list to store all score columns
  score_columns <- list()
  column_names <- c()

  # Process joint structures (sorted by number of blocks, descending)
  if (length(outstruct$jointBasisMap) > 0) {
    # Get joint structure information
    joint_info <- data.frame(
      id = names(outstruct$jointBasisMap),
      stringsAsFactors = FALSE
    )

    # Calculate number of blocks for each joint structure
    joint_info$num_blocks <- sapply(joint_info$id, function(id) {
      length(outstruct$keyIdxMap[[id]])
    })

    # Sort by number of blocks (descending) then by id
    joint_info <- joint_info[order(-joint_info$num_blocks, joint_info$id), ]

    # Process each joint structure
    for (i in seq_len(nrow(joint_info))) {
      id <- joint_info$id[i]
      num_blocks <- joint_info$num_blocks[i]
      mat <- outstruct$jointBasisMap[[id]]

      if (!is.null(mat) && ncol(mat) > 0) {
        # Determine if this is a true joint structure (>1 block) or individual structure
        if (num_blocks > 1) {
          # True joint structure: use actual block names like "RNA+PRO+MIC-1", "RNA+PRO-1", etc.
          block_indices <- outstruct$keyIdxMap[[id]]
          block_names <- dataname[block_indices]
          joint_name <- paste(block_names, collapse = "+")

          for (rank_idx in seq_len(ncol(mat))) {
            col_name <- paste0(joint_name, "-", rank_idx)
            column_names <- c(column_names, col_name)
            score_columns[[col_name]] <- mat[, rank_idx]
          }
        } else {
          # Individual structure stored in jointBasisMap: "RNA-Individual-1", etc.
          block_idx <- outstruct$keyIdxMap[[id]][1]
          block_name <- dataname[block_idx]

          for (rank_idx in seq_len(ncol(mat))) {
            col_name <- paste0(block_name, "-Individual-", rank_idx)
            column_names <- c(column_names, col_name)
            score_columns[[col_name]] <- mat[, rank_idx]
          }
        }
      }
    }
  }

  # Process individual structures (if they exist separately)
  if (length(outstruct$indivBasisMap) > 0) {
    for (id in names(outstruct$indivBasisMap)) {
      mat <- outstruct$indivBasisMap[[id]]

      if (!is.null(mat) && ncol(mat) > 0) {
        # Get block name for individual structure
        block_idx <- outstruct$keyIdxMap[[id]][1]  # Individual structures have only one block
        block_name <- dataname[block_idx]

        # Create column names like "RNA-Individual-1", "PRO-Individual-2", etc.
        for (rank_idx in seq_len(ncol(mat))) {
          col_name <- paste0(block_name, "-Individual-", rank_idx)
          column_names <- c(column_names, col_name)
          score_columns[[col_name]] <- mat[, rank_idx]
        }
      }
    }
  }

  # Create the comprehensive matrix
  if (length(score_columns) > 0) {
    # Combine all score columns into a matrix
    sample_score_matrix <- do.call(cbind, score_columns)

    # Debug information
    if (iprint) {
      cat("Debug: score_columns length:", length(score_columns), "\n")
      cat("Debug: column_names length:", length(column_names), "\n")
      cat("Debug: matrix dimensions:", dim(sample_score_matrix), "\n")
    }

    # Ensure column names match matrix dimensions
    if (ncol(sample_score_matrix) == length(column_names)) {
      colnames(sample_score_matrix) <- column_names
    } else {
      if (iprint) {
        cat("Warning: Column names length (", length(column_names),
            ") does not match matrix columns (", ncol(sample_score_matrix), ")\n")
      }
      # Generate generic column names if there's a mismatch
      colnames(sample_score_matrix) <- paste0("Component_", seq_len(ncol(sample_score_matrix)))
    }

    # Set row names to sample IDs if available
    if (!is.null(sample_ids)) {
      rownames(sample_score_matrix) <- sample_ids
    }

    # Add to output structure
    outstruct$sampleScoreMatrix <- sample_score_matrix

    if (iprint) {
      cat("Sample-score matrix created with dimensions:", dim(sample_score_matrix), "\n")
      cat("Columns:", paste(colnames(sample_score_matrix), collapse = ", "), "\n")
    }
  } else {
    outstruct$sampleScoreMatrix <- NULL
    if (iprint) {
      cat("No score matrices found to create sample-score matrix.\n")
    }
  }

  # ---- Compute inverse loadings and recalculated scores ----
  if (iprint) {
    cat("Computing inverse loadings and recalculated scores...\n")
  }

  # Initialize output structures
  outstruct$Loadings <- vector("list", nb)
  outstruct$scoresList <- vector("list", nb)
  outstruct$LoadingsNames <- vector("list", nb)
  outstruct$names_vec <- vector("list", nb)
  names(outstruct$Loadings) <- dataname
  names(outstruct$scoresList) <- dataname
  names(outstruct$LoadingsNames) <- dataname
  names(outstruct$names_vec) <- dataname

  # Helper function: computLoadings (exactly from CaseCOVID.Rmd)
  computLoadings <- function(divasRes, omic_block = 1) {

    # Step 1: Concatenate all loadings for the specified omic block
    all_loadings_list <- divasRes$matLoadings[[omic_block]]
    # Remove any NULL components
    valid_loadings <- Filter(function(mat) !is.null(mat) && ncol(as.matrix(mat)) > 0,
                             all_loadings_list)
    newNames <- names(valid_loadings)
    newNames <- divasRes$keymapname[newNames]
    names(valid_loadings) <- newNames

    if (length(valid_loadings) == 0) {
      stop("No valid loadings found for this omic block")
    }
    # Step 2: Horizontally concatenate all loadings: [L_i,k]_{i|k∈i}
    L_concatenated <- do.call(cbind, valid_loadings)

    # Step 3: Compute generalized inverse of concatenated loadings
    L_concat_pinv_T <- t(ginv(L_concatenated))
    loading_norms <- sqrt(colSums(L_concat_pinv_T^2))
    loading_norms[loading_norms == 0] <- 1
    L_concat_pinv_T <- scale(L_concat_pinv_T, center = FALSE, scale = loading_norms)


    # Step 4: Add rownames and column names
    rownames(L_concat_pinv_T) <- rownames(L_concatenated)

    # Create column names based on data block combinations and component indices
    col_names <- c()
    for (i in seq_along(valid_loadings)) {
      loading_name <- names(valid_loadings)[i]  # This is the keymapname (e.g., "RNA+Protein")
      n_components <- ncol(as.matrix(valid_loadings[[i]]))

      # Generate column names like "RNA+Protein-1", "RNA+Protein-2", etc.
      component_names <- paste0(loading_name, "-", seq_len(n_components))
      col_names <- c(col_names, component_names)
    }
    # Set column names
    colnames(L_concat_pinv_T) <- col_names

    return(L_concat_pinv_T)
  }

  # Process each data block using computLoadings
  for (block_idx in seq_len(nb)) {
    if (iprint) {
      cat("Processing block", block_idx, ":", dataname[block_idx], "...\n")
    }

    # Categorical coefficients map fixed scores to logits; do not invert them.
    if (block_idx > continuous_nb) {
      reconstruction <- outstruct$categoricalReconstruction[[block_idx]]
      maps <- reconstruction$matLoadingMap
      component_names <- unlist(lapply(names(maps), function(key)
        paste0(outstruct$keymapname[[key]], "-", seq_len(ncol(maps[[key]])))))
      coefficients <- if (length(maps)) do.call(cbind, maps) else
        matrix(0, nrow(reconstruction$eta), 0L)
      dimnames(coefficients) <- list(rownames(reconstruction$eta), component_names)
      fixed_scores <- reconstruction$basis
      dimnames(fixed_scores) <- list(sample_ids, component_names)
      outstruct$Loadings[[block_idx]] <- coefficients
      outstruct$scoresList[[block_idx]] <- fixed_scores
      outstruct$LoadingsNames[[block_idx]] <- component_names
      outstruct$names_vec[[block_idx]] <- component_names
      next
    }

    # MASS is imported, so we can use it directly

    # Use computLoadings function
    tryCatch({
      newLoadings <- computLoadings(outstruct, omic_block = block_idx)

      # Store the inverse loadings as a matrix per block:
      # - Each block: features × components matrix
      # - More intuitive structure than nested lists
      outstruct$Loadings[[block_idx]] <- newLoadings
      outstruct$LoadingsNames[[block_idx]] <- colnames(newLoadings)
      outstruct$names_vec[[block_idx]] <- colnames(newLoadings)

      # Compute recalculated scores following CaseCOVID.Rmd:
      # Shat <- crossprod(XtrainCent, newLoadings)
      X_block <- as.matrix(datablock[[block_idx]])
      if (!is.null(sample_ids)) {
        X_block <- X_block[, sample_ids, drop = FALSE]
      }

      # Categorical blocks already use the centered MCA representation.
      X_block_cent <- if (block_idx <= continuous_nb) {
        X_block - rowMeans(X_block)
      } else {
        X_block
      }
      S_recalc <- crossprod(X_block_cent, newLoadings)

      score_norms <- sqrt(colSums(S_recalc^2))
      score_norms[score_norms == 0] <- 1
      S_recalc <- sweep(S_recalc, 2, score_norms, "/")

      # Add sample names as rownames and column names
      if (!is.null(sample_ids)) {
        rownames(S_recalc) <- sample_ids
      }
      colnames(S_recalc) <- colnames(newLoadings)

      # Store the recalculated scores
      outstruct$scoresList[[block_idx]] <- S_recalc

      if (iprint) {
        cat("  Inverse loadings computed with dimensions:", dim(newLoadings), "\n")
        cat("  Recalculated scores computed with dimensions:", dim(S_recalc), "\n")
      }
    }, error = function(e) {
      if (iprint) {
        cat("  Error processing block", block_idx, ":", e$message, "\n")
      }
      outstruct$Loadings[block_idx] <<- list(NULL)
      outstruct$scoresList[block_idx] <<- list(NULL)
    })
  }

  if (iprint) {
    cat("DIVAS is complete.\n")
  }


  if (!ReturnDetail) {
    # Compact result with updated naming and order per user requirements
    compact <- list(
      Scores = outstruct$sampleScoreMatrix,  # first: rename sampleScoreMatrix to Scores
      scoresList = outstruct$scoresList,     # second: directly use scoresList (no renaming needed)
      Loadings = outstruct$Loadings,         # third: keep Loadings as matrix format
      LoadingsNames = outstruct$LoadingsNames # fourth: keep LoadingsNames (remove names_vec)
    )
    if (categorical_nb > 0L) compact$categoricalReconstruction <- outstruct$categoricalReconstruction
    return(compact)
  } else {
    # Full details with updated naming and priority order
    prioritized <- list(
      Scores = outstruct$sampleScoreMatrix,  # first: rename sampleScoreMatrix to Scores
      scoresList = outstruct$scoresList,     # second: directly use scoresList (no renaming needed)
      Loadings = outstruct$Loadings,         # third: keep Loadings as matrix format
      LoadingsNames = outstruct$LoadingsNames # fourth: keep LoadingsNames
    )
    # Append the rest of the fields preserving originals (excluding renamed and duplicate ones)
    remaining_names <- setdiff(names(outstruct), c("sampleScoreMatrix", "scoresList", "Loadings", "LoadingsNames", "names_vec", "jointBasisMap"))
    for (nm in remaining_names) {
      prioritized[[nm]] <- outstruct[[nm]]
    }
    return(prioritized)
  }
}
