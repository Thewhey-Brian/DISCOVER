#' Run mixture model with XICOR analysis
#'
#' Performs mixture model (k=2) clustering followed by XICOR correlation analysis
#' for each cluster. Uses parallel processing for efficiency.
#'
#' @param regression_data Data frame from prepare_regression_data() with columns:
#'   Gene, \{cell\}_rna, \{cell\}_atac, ZSTAT, mean_expression
#' @param sig_cells Character vector of cell IDs to analyze. If NULL, analyzes all cells.
#' @param n_workers Integer number of parallel workers (default: availableCores() - 4)
#' @param progress Logical, show progress bar (default: TRUE)
#'
#' @return Data frame with columns:
#'   Cell, cluster (1 or 2), genes (comma-separated),
#'   rna, rna_se, rna_p, atac, atac_se, atac_p,
#'   rna_atac, rna_atac_se, rna_atac_p
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # Prepare data
#' reg_data <- prepare_regression_data(rna_mtx, atac_gene_mtx, twas_res)
#'
#' # Run analysis on all cells
#' results <- run_mixture_xicor(reg_data, n_workers = 8)
#'
#' # Or run on specific cells
#' sig_cells <- c("cell_1", "cell_2", "cell_3")
#' results <- run_mixture_xicor(reg_data, sig_cells = sig_cells)
#' }
run_mixture_xicor <- function(regression_data,
                               sig_cells = NULL,
                               n_workers = NULL,
                               progress = TRUE) {

  # Extract all cell IDs if not provided
  if (is.null(sig_cells)) {
    all_cells <- unique(gsub("(_rna|_atac)", "",
                             colnames(regression_data)[1:(length(colnames(regression_data)) / 2 - 1)]))
    sig_cells <- all_cells
  }

  # Subset regression data to include only sig_cells
  all_rna_cols <- paste0(sig_cells, "_rna")
  all_atac_cols <- paste0(sig_cells, "_atac")
  cols_to_keep <- c("ZSTAT", "mean_expression", all_rna_cols, all_atac_cols)

  # Make sure all identified columns actually exist
  cols_to_keep <- cols_to_keep[cols_to_keep %in% colnames(regression_data)]
  reg_data_subset <- regression_data[, cols_to_keep]

  # Set up parallel backend
  .setup_parallel(n_workers, progress)

  # Pre-slice data for parallel workers
  cell_dfs <- .prepare_cell_dataframes(reg_data_subset, sig_cells, progress)

  # Run parallel analysis
  if (progress) {
    message("Running mixture + XICOR analysis...")
  }

  coef_res_xicor <- progressr::with_progress({
    p <- progressr::progressor(steps = length(cell_dfs))
    furrr::future_map_dfr(
      cell_dfs,
      function(df) {
        p()
        .analyze_one_cell(df)
      },
      .options = furrr::furrr_options(
        globals  = list(p = p),
        packages = c("flexmix", "XICOR", "dplyr", "IRanges"),
        seed     = TRUE
      ),
      .progress = FALSE
    )
  })

  return(coef_res_xicor)
}


#' Set up parallel backend (internal)
#'
#' @param n_workers Number of workers
#' @param progress Show progress
#' @keywords internal
.setup_parallel <- function(n_workers = NULL, progress = TRUE) {

  # Determine number of workers
  if (is.null(n_workers)) {
    n_workers <- max(1, parallelly::availableCores() - 4)
  }

  # Set up future plan
  if (n_workers > 1) {
    future::plan(future::multisession, workers = n_workers)
  } else {
    future::plan(future::sequential)
  }

  # Set globals size limit
  options(future.globals.maxSize = 4 * 1024^3) # 4GB

  # Enable progress reporting
  if (progress) {
    options(progressr.enable = TRUE)
    progressr::handlers(progressr::handler_cli())
  }
}


#' Prepare cell-specific data frames for parallel processing (internal)
#'
#' Pre-slices regression data into per-cell data frames to reduce memory transfer
#' to parallel workers.
#'
#' @param reg_data_subset Subset of regression data
#' @param sig_cells Vector of cell IDs
#' @param progress Show progress
#' @return Named list of data frames, one per cell
#' @keywords internal
.prepare_cell_dataframes <- function(reg_data_subset, sig_cells, progress = TRUE) {

  cn <- colnames(reg_data_subset)

  # Precompute indices for each cell's RNA+ATAC columns
  cell_idx <- lapply(sig_cells, function(cell) {
    idx <- match(c(paste0(cell, "_rna"), paste0(cell, "_atac")), cn)
    if (anyNA(idx)) {
      stop(sprintf("Missing columns for cell '%s': %s",
                   cell,
                   paste(c(paste0(cell, "_rna"), paste0(cell, "_atac"))[is.na(idx)],
                         collapse = ", ")))
    }
    idx
  })

  # Pull common columns once
  zstat <- reg_data_subset[, "ZSTAT"]
  mean_expr <- reg_data_subset[, "mean_expression"]
  rn <- rownames(reg_data_subset)

  # Build per-cell small data frames
  if (progress) {
    message("Preparing cell-specific data frames...")
  }

  cell_dfs <- progressr::with_progress({
    p <- progressr::progressor(steps = length(sig_cells))
    setNames(
      lapply(seq_along(sig_cells), function(i) {
        if (progress) p(message = sig_cells[[i]])
        idx <- cell_idx[[i]]

        # Grab the two varying columns by integer index (fast)
        rna  <- reg_data_subset[, idx[1]]
        atac <- reg_data_subset[, idx[2]]

        # Build a compact df; reuse common vectors
        df <- data.frame(
          rna             = rna,
          atac            = atac,
          ZSTAT           = zstat,
          mean_expression = mean_expr,
          stringsAsFactors = FALSE,
          row.names = rn
        )

        # Carry the cell name as an attribute
        attr(df, "cell") <- sig_cells[[i]]
        df
      }),
      sig_cells
    )
  })

  return(cell_dfs)
}


#' Analyze one cell with mixture model + XICOR (internal)
#'
#' Worker function that performs mixture model clustering and XICOR correlation
#' analysis for a single cell.
#'
#' @param reg_data_cell Data frame for one cell (from .prepare_cell_dataframes)
#' @return Data frame with results for two clusters
#' @keywords internal
.analyze_one_cell <- function(reg_data_cell) {

  # Filter out infinite ZSTAT values
  reg_data_cell <- reg_data_cell %>%
    dplyr::filter(!is.infinite(ZSTAT))

  cell <- attr(reg_data_cell, "cell")

  # Fit mixture model with k=2
  formula_str <- "ZSTAT ~ rna * atac + mean_expression"
  model <- tryCatch(
    flexmix::flexmix(as.formula(formula_str), data = reg_data_cell, k = 2),
    error = function(e) {
      message("Error for mixture regression with cell ", cell, ": ", e$message)
      return(NULL)
    }
  )

  if (is.null(model)) return(NULL)

  # Per-cluster XICOR correlations
  out <- vector("list", 2)

  for (j in 1:2) {
    idx <- flexmix::clusters(model) == j
    if (!any(idx)) next

    sub <- reg_data_cell[idx, , drop = FALSE]
    sub$Gene <- rownames(sub)

    if (nrow(sub) < 2) next

    # Calculate XICOR for RNA, ATAC, and interaction
    rnax  <- XICOR::xicor(y = sub$ZSTAT, x = sub$rna, pvalue = TRUE)
    atacx <- XICOR::xicor(y = sub$ZSTAT, x = sub$atac, pvalue = TRUE)
    intx  <- XICOR::xicor(y = sub$ZSTAT, x = sub$rna * sub$atac, pvalue = TRUE)

    out[[j]] <- data.frame(
      Cell = cell,
      cluster = j,
      rna = rnax$xi,
      rna_se = rnax$sd,
      rna_p = rnax$pval,
      atac = atacx$xi,
      atac_se = atacx$sd,
      atac_p = atacx$pval,
      rna_atac = intx$xi,
      rna_atac_se = intx$sd,
      rna_atac_p = intx$pval,
      genes = paste(sub$Gene, collapse = ","),
      stringsAsFactors = FALSE
    )
  }

  dplyr::bind_rows(out)
}


#' Run GLM regression screen (Stage 1)
#'
#' Performs a fast parallel GLM regression for each cell to identify cells with
#' significant RNA-ATAC interaction effects on TWAS Z-statistics. Intended as a
#' screening step before the more expensive mixture + XICOR analysis.
#'
#' Formula per cell: \code{ZSTAT ~ rna * atac + mean_expression}
#'
#' @param regression_data Data frame from \code{\link{prepare_regression_data}()} with columns:
#'   Gene, \{cell\}_rna, \{cell\}_atac, ZSTAT, mean_expression
#' @param sig_cells Character vector of cell IDs to screen. If NULL, screens all cells.
#' @param n_workers Integer number of parallel workers (default: availableCores() - 4)
#' @param progress Logical, show progress bar (default: TRUE)
#'
#' @return Data frame with one row per cell and columns:
#'   Cell, intercept, intercept_p, rna, rna_se, rna_p,
#'   atac, atac_se, atac_p, mean, mean_se, mean_p,
#'   rna_atac, rna_atac_se, rna_atac_p
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # Stage 1: GLM screen on all cells
#' reg_data <- prepare_regression_data(rna_mtx, atac_gene_mtx, twas_res)
#' glm_res  <- run_glm_regression(reg_data, n_workers = 8)
#'
#' # Filter to significant cells and run Stage 2
#' sig_cells <- filter_significant_cells(glm_res, p_col = "rna_atac_p", threshold = 0.05)
#' mix_res   <- run_mixture_xicor(reg_data, sig_cells = sig_cells)
#' }
run_glm_regression <- function(regression_data,
                                sig_cells = NULL,
                                n_workers = NULL,
                                progress = TRUE) {

  # Extract all cell IDs if not provided
  if (is.null(sig_cells)) {
    sig_cells <- unique(gsub("_rna$", "",
                             grep("_rna$", colnames(regression_data), value = TRUE)))
  }

  # Subset regression data to relevant columns
  all_rna_cols  <- paste0(sig_cells, "_rna")
  all_atac_cols <- paste0(sig_cells, "_atac")
  cols_to_keep  <- c("ZSTAT", "mean_expression", all_rna_cols, all_atac_cols)
  cols_to_keep  <- cols_to_keep[cols_to_keep %in% colnames(regression_data)]
  reg_data_subset <- regression_data[, cols_to_keep]

  # Set up parallel backend
  .setup_parallel(n_workers, progress)

  # Pre-slice data for parallel workers
  cell_dfs <- .prepare_cell_dataframes(reg_data_subset, sig_cells, progress)

  # Run parallel GLM
  if (progress) {
    message("Running GLM regression screen...")
  }

  glm_res <- progressr::with_progress({
    p <- progressr::progressor(steps = length(cell_dfs))
    furrr::future_map_dfr(
      cell_dfs,
      function(df) {
        p()
        .glm_one_cell(df)
      },
      .options = furrr::furrr_options(
        globals  = list(p = p),
        packages = c("dplyr", "stats"),
        seed     = TRUE
      ),
      .progress = FALSE
    )
  })

  return(glm_res)
}


#' GLM worker for one cell (internal)
#'
#' Fits a Gaussian GLM for a single cell's pre-sliced data frame and returns
#' a one-row summary of coefficients and p-values.
#'
#' @param reg_data_cell Data frame for one cell (from .prepare_cell_dataframes)
#' @return One-row data frame with GLM coefficients and p-values
#' @keywords internal
.glm_one_cell <- function(reg_data_cell) {

  # Filter out infinite ZSTAT values
  reg_data_cell <- reg_data_cell %>%
    dplyr::filter(!is.infinite(ZSTAT))

  cell <- attr(reg_data_cell, "cell")

  # Fit Gaussian GLM (same formula as mixture model, but no clustering)
  model <- tryCatch(
    stats::glm(ZSTAT ~ rna * atac + mean_expression,
               data   = reg_data_cell,
               family = stats::gaussian(link = "identity")),
    error = function(e) {
      message("Error for GLM with cell ", cell, ": ", e$message)
      return(NULL)
    }
  )

  if (is.null(model)) return(NULL)

  coef <- summary(model)$coefficients

  data.frame(
    Cell         = cell,
    intercept    = coef["(Intercept)", "Estimate"],
    intercept_p  = coef["(Intercept)", "Pr(>|t|)"],
    rna          = ifelse("rna"             %in% rownames(coef), coef["rna",             "Estimate"],   NA_real_),
    rna_se       = ifelse("rna"             %in% rownames(coef), coef["rna",             "Std. Error"], NA_real_),
    rna_p        = ifelse("rna"             %in% rownames(coef), coef["rna",             "Pr(>|t|)"],   NA_real_),
    atac         = ifelse("atac"            %in% rownames(coef), coef["atac",            "Estimate"],   NA_real_),
    atac_se      = ifelse("atac"            %in% rownames(coef), coef["atac",            "Std. Error"], NA_real_),
    atac_p       = ifelse("atac"            %in% rownames(coef), coef["atac",            "Pr(>|t|)"],   NA_real_),
    mean         = ifelse("mean_expression" %in% rownames(coef), coef["mean_expression", "Estimate"],   NA_real_),
    mean_se      = ifelse("mean_expression" %in% rownames(coef), coef["mean_expression", "Std. Error"], NA_real_),
    mean_p       = ifelse("mean_expression" %in% rownames(coef), coef["mean_expression", "Pr(>|t|)"],   NA_real_),
    rna_atac     = ifelse("rna:atac"        %in% rownames(coef), coef["rna:atac",        "Estimate"],   NA_real_),
    rna_atac_se  = ifelse("rna:atac"        %in% rownames(coef), coef["rna:atac",        "Std. Error"], NA_real_),
    rna_atac_p   = ifelse("rna:atac"        %in% rownames(coef), coef["rna:atac",        "Pr(>|t|)"],   NA_real_),
    stringsAsFactors = FALSE
  )
}
