% Please edit documentation in R/core_functions.R
\name{run_glm_regression}
\alias{run_glm_regression}
\title{Run GLM regression screen (Stage 1)}
\usage{
run_glm_regression(
  regression_data,
  sig_cells = NULL,
  n_workers = NULL,
  progress = TRUE
)
}
\arguments{
\item{regression_data}{Data frame from \code{\link{prepare_regression_data}()} with columns:
Gene, \{cell\}_rna, \{cell\}_atac, ZSTAT, mean_expression}

\item{sig_cells}{Character vector of cell IDs to screen. If NULL, screens all cells.}

\item{n_workers}{Integer number of parallel workers (default: availableCores() - 4)}

\item{progress}{Logical, show progress bar (default: TRUE)}
}
\value{
Data frame with one row per cell and columns:
  Cell, intercept, intercept_p, rna, rna_se, rna_p,
  atac, atac_se, atac_p, mean, mean_se, mean_p,
  rna_atac, rna_atac_se, rna_atac_p
}
\description{
Performs a fast parallel GLM regression for each cell to identify cells with
significant RNA-ATAC interaction effects on TWAS Z-statistics. Intended as a
screening step (Stage 1) before the more expensive mixture + XICOR analysis
(\code{\link{run_mixture_xicor}}).

Formula per cell: \code{ZSTAT ~ rna * atac + mean_expression}
}
\examples{
\dontrun{
# Stage 1: screen all cells with GLM
reg_data  <- prepare_regression_data(rna_mtx, atac_gene_mtx, twas_res)
glm_res   <- run_glm_regression(reg_data, n_workers = 8)

# Filter to significant cells
sig_cells <- filter_significant_cells(glm_res, p_col = "rna_atac_p", threshold = 0.05)

# Stage 2: mixture + XICOR on significant cells only
mix_res <- run_mixture_xicor(reg_data, sig_cells = sig_cells)
}
}
