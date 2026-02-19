#' DISCOVER: Single-Cell Multiome Integration with GWAS/TWAS Results
#'
#' DISCOVER integrates single-cell multiome data (RNA-seq + ATAC-seq) with GWAS/TWAS
#' results using mixture models and XICOR correlation analysis to identify
#' cell-specific regulatory mechanisms underlying complex diseases.
#'
#' @section Main Functions:
#' \itemize{
#'   \item \code{\link{annotate_peaks}}: Annotate ATAC peaks with gene symbols
#'   \item \code{\link{aggregate_peaks_to_genes}}: Aggregate ATAC peaks to gene level
#'   \item \code{\link{prepare_regression_data}}: Prepare data for analysis
#'   \item \code{\link{convert_twas_pvalue}}: Convert TWAS p-values to Z-statistics
#'   \item \code{\link{run_mixture_xicor}}: Run mixture model + XICOR analysis
#' }
#'
#' @docType package
#' @name DISCOVER-package
#' @aliases DISCOVER
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom dplyr %>%
#' @importFrom dplyr filter
#' @importFrom dplyr select
#' @importFrom dplyr mutate
#' @importFrom dplyr group_by
#' @importFrom dplyr slice_head
#' @importFrom dplyr ungroup
#' @importFrom dplyr left_join
#' @importFrom dplyr pull
#' @importFrom dplyr rename
#' @importFrom dplyr bind_rows
#' @importFrom Matrix Matrix
#' @importFrom Matrix colSums
#' @importFrom Matrix rowMeans
#' @importFrom flexmix flexmix
#' @importFrom flexmix clusters
#' @importFrom XICOR xicor
#' @importFrom future plan
#' @importFrom furrr future_map_dfr
#' @importFrom furrr furrr_options
#' @importFrom progressr progressor
#' @importFrom progressr with_progress
#' @importFrom progressr handlers
#' @importFrom progressr handler_cli
#' @importFrom stats qnorm
#' @importFrom stats as.formula
#' @importFrom stats end
#' @importFrom stats start
#' @importFrom IRanges IRanges
#' @importFrom tibble rownames_to_column
## usethis namespace: end

# Avoid R CMD check notes for non-standard evaluation
utils::globalVariables(c(
  "ZSTAT", "Gene", "TWAS.P", "TWAS.Z",
  "chrom", "start", "end", "gene", "peak",
  "seqnames", "SYMBOL"
))
NULL
