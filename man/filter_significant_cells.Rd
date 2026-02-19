% Please edit documentation in R/helper_functions.R
\name{filter_significant_cells}
\alias{filter_significant_cells}
\title{Filter significant cells from GLM results}
\usage{
filter_significant_cells(glm_results, p_col = "rna_atac_p", threshold = 0.05)
}
\arguments{
\item{glm_results}{Data frame returned by \code{\link{run_glm_regression}()}}

\item{p_col}{Character string naming the p-value column to filter on
(default: \code{"rna_atac_p"})}

\item{threshold}{Numeric p-value cutoff; cells with p < threshold are retained
(default: 0.05)}
}
\value{
Character vector of significant cell IDs
}
\description{
Extracts cell IDs whose GLM p-value falls below a threshold. Typically applied
to the output of \code{\link{run_glm_regression}()} to select cells for the
more expensive Stage 2 mixture + XICOR analysis.
}
\examples{
\dontrun{
glm_res   <- run_glm_regression(reg_data)
sig_cells <- filter_significant_cells(glm_res, p_col = "rna_atac_p", threshold = 0.05)
mix_res   <- run_mixture_xicor(reg_data, sig_cells = sig_cells)
}
}
