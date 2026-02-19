#' Annotate ATAC peaks with gene symbols
#'
#' @param peaks GRanges object containing ATAC-seq peaks
#' @param genome Character string specifying genome build ("hg38" or "mm10")
#'
#' @return Data frame with columns: chrom, start, end, gene
#' @export
#'
#' @examples
#' \dontrun{
#' library(Seurat)
#' library(Signac)
#' seurat_obj <- readRDS("lung_sc.rds")
#' peaks_gr <- granges(seurat_obj[['ATAC']])
#' peak_anno <- annotate_peaks(peaks_gr, genome = "hg38")
#' }
annotate_peaks <- function(peaks, genome = "hg38") {

  # Load required libraries
  if (!requireNamespace("ChIPseeker", quietly = TRUE)) {
    stop("Package 'ChIPseeker' is required. Please install it from Bioconductor.")
  }
  if (!requireNamespace("GenomicRanges", quietly = TRUE)) {
    stop("Package 'GenomicRanges' is required. Please install it from Bioconductor.")
  }

  # Select appropriate TxDb based on genome
  if (genome == "hg38") {
    if (!requireNamespace("TxDb.Hsapiens.UCSC.hg38.knownGene", quietly = TRUE)) {
      stop("Package 'TxDb.Hsapiens.UCSC.hg38.knownGene' is required for hg38.")
    }
    if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
      stop("Package 'org.Hs.eg.db' is required for hg38.")
    }
    txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
    annodb <- "org.Hs.eg.db"
  } else if (genome == "mm10") {
    if (!requireNamespace("TxDb.Mmusculus.UCSC.mm10.knownGene", quietly = TRUE)) {
      stop("Package 'TxDb.Mmusculus.UCSC.mm10.knownGene' is required for mm10.")
    }
    if (!requireNamespace("org.Mm.eg.db", quietly = TRUE)) {
      stop("Package 'org.Mm.eg.db' is required for mm10.")
    }
    txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene::TxDb.Mmusculus.UCSC.mm10.knownGene
    annodb <- "org.Mm.eg.db"
  } else {
    stop("Genome must be either 'hg38' or 'mm10'")
  }

  # Annotate peaks
  all_peak_anno <- ChIPseeker::annotatePeak(peaks, TxDb = txdb, annoDb = annodb)

  # Convert to data frame and select relevant columns
  anno_peaks <- as.data.frame(all_peak_anno) %>%
    dplyr::rename(chrom = seqnames, start = start, end = end, gene = SYMBOL) %>%
    dplyr::select(chrom, start, end, gene)

  return(anno_peaks)
}


#' Aggregate ATAC peaks to gene level
#'
#' @param atac_matrix Sparse matrix with peaks as rows and cells as columns
#' @param peak_annotation Data frame with columns: chrom, start, end, gene (from annotate_peaks)
#'
#' @return Sparse matrix with genes as rows and cells as columns
#' @export
#'
#' @examples
#' \dontrun{
#' atac_gene_matrix <- aggregate_peaks_to_genes(atac_matrix, peak_anno)
#' }
aggregate_peaks_to_genes <- function(atac_matrix, peak_annotation) {

  # Create peak identifiers in annotation
  row_selected <- peak_annotation %>%
    dplyr::mutate(peak = paste0(chrom, "-", start, "-", end)) %>%
    dplyr::select(peak, gene)

  # Subset ATAC matrix to annotated peaks
  atac_mtx_select <- atac_matrix[rownames(atac_matrix) %in% row_selected$peak, ]

  # Initialize gene-level matrix
  atac_mtx_genes <- Matrix::Matrix(0, ncol = ncol(atac_mtx_select), sparse = TRUE)
  colnames(atac_mtx_genes) <- colnames(atac_mtx_select)

  # Aggregate peaks to genes
  unique_genes <- unique(row_selected$gene)

  for (gene in unique_genes) {
    # Get peaks for this gene
    peaks <- row_selected %>%
      dplyr::filter(gene == !!gene) %>%
      dplyr::pull(peak)

    # Create temporary matrix for this gene
    tem_mtx <- Matrix::Matrix(0, ncol = ncol(atac_mtx_select), sparse = TRUE)
    colnames(tem_mtx) <- colnames(atac_mtx_select)

    # Aggregate peak signals
    if (length(peaks) == 1) {
      tem_mtx[1, ] <- atac_mtx_select[peaks, ]
    } else {
      tem_mtx[1, ] <- Matrix::colSums(atac_mtx_select[peaks, ], na.rm = TRUE)
    }

    rownames(tem_mtx) <- gene
    atac_mtx_genes <- rbind(atac_mtx_genes, tem_mtx)
  }

  return(atac_mtx_genes)
}


#' Filter significant cells from GLM results
#'
#' Extracts cell IDs whose GLM p-value falls below a threshold. Typically applied
#' to the output of \code{\link{run_glm_regression}()} to select cells for the
#' more expensive Stage 2 mixture + XICOR analysis.
#'
#' @param glm_results Data frame returned by \code{\link{run_glm_regression}()}
#' @param p_col Character string naming the p-value column to filter on
#'   (default: \code{"rna_atac_p"})
#' @param threshold Numeric p-value cutoff; cells with p < threshold are retained
#'   (default: 0.05)
#'
#' @return Character vector of significant cell IDs
#' @export
#'
#' @examples
#' \dontrun{
#' glm_res   <- run_glm_regression(reg_data)
#' sig_cells <- filter_significant_cells(glm_res, p_col = "rna_atac_p", threshold = 0.05)
#' mix_res   <- run_mixture_xicor(reg_data, sig_cells = sig_cells)
#' }
filter_significant_cells <- function(glm_results,
                                     p_col     = "rna_atac_p",
                                     threshold = 0.05) {

  if (!p_col %in% colnames(glm_results)) {
    stop(paste("Column", p_col, "not found in glm_results"))
  }

  glm_results %>%
    dplyr::filter(!is.na(!!rlang::sym(p_col))) %>%
    dplyr::filter(!!rlang::sym(p_col) < threshold) %>%
    dplyr::pull(Cell)
}


#' Convert TWAS p-values to Z-statistics
#'
#' @param twas_pvalues Numeric vector of TWAS p-values
#'
#' @return Numeric vector of Z-statistics
#' @export
#'
#' @examples
#' pvals <- c(0.05, 0.01, 0.001)
#' zstats <- convert_twas_pvalue(pvals)
convert_twas_pvalue <- function(twas_pvalues) {
  zstat <- stats::qnorm(twas_pvalues / 2, lower.tail = FALSE)
  return(zstat)
}


#' Prepare regression data for DISCOVER analysis
#'
#' @param rna_matrix Sparse matrix with genes as rows and cells as columns (RNA expression)
#' @param atac_matrix Sparse matrix with genes as rows and cells as columns (gene-level ATAC)
#' @param twas_results Data frame with columns: Gene (or ID), and either TWAS.P or TWAS.Z
#' @param gene_col Character string specifying the gene column name in twas_results (default: "ID")
#'
#' @return Data frame with columns: Gene, \{cell\}_rna, \{cell\}_atac, ZSTAT, mean_expression
#' @export
#'
#' @examples
#' \dontrun{
#' reg_data <- prepare_regression_data(
#'   rna_matrix = rna_mtx,
#'   atac_matrix = atac_gene_mtx,
#'   twas_results = twas_res,
#'   gene_col = "ID"
#' )
#' }
prepare_regression_data <- function(rna_matrix, atac_matrix, twas_results, gene_col = "ID") {

  # Ensure gene column exists
  if (!gene_col %in% colnames(twas_results)) {
    stop(paste("Column", gene_col, "not found in twas_results"))
  }

  # Rename gene column to "Gene" for consistency
  if (gene_col != "Gene") {
    twas_results <- twas_results %>%
      dplyr::mutate(Gene = !!rlang::sym(gene_col))
  }

  # Convert TWAS p-values to Z-statistics if needed
  if ("TWAS.P" %in% colnames(twas_results) && !"ZSTAT" %in% colnames(twas_results)) {
    twas_results <- twas_results %>%
      dplyr::mutate(ZSTAT = convert_twas_pvalue(TWAS.P))
  } else if ("TWAS.Z" %in% colnames(twas_results) && !"ZSTAT" %in% colnames(twas_results)) {
    twas_results <- twas_results %>%
      dplyr::mutate(ZSTAT = TWAS.Z)
  }

  # Filter to common genes and handle duplicates
  twas_res_subset <- twas_results %>%
    dplyr::filter(Gene %in% rownames(rna_matrix)) %>%
    dplyr::select(Gene, ZSTAT) %>%
    dplyr::filter(!is.na(ZSTAT)) %>%
    dplyr::group_by(Gene) %>%
    dplyr::slice_head(n = 1) %>%
    dplyr::ungroup()

  # Subset RNA matrix to TWAS genes
  gene_indices <- which(rownames(rna_matrix) %in% twas_res_subset$Gene)
  rna_mtx_twas <- rna_matrix[gene_indices, ]

  # Calculate mean expression
  mean_expression <- Matrix::rowMeans(rna_mtx_twas, na.rm = TRUE)
  rna_mtx_twas <- cbind(rna_mtx_twas, mean_expression)

  # Add ZSTAT to RNA matrix
  twas_res_subset <- twas_res_subset[twas_res_subset$Gene %in% rownames(rna_mtx_twas), ]
  zstat_vector <- twas_res_subset$ZSTAT[match(rownames(rna_mtx_twas), twas_res_subset$Gene)]
  rna_mtx_twas <- cbind(rna_mtx_twas, ZSTAT = zstat_vector)

  # Subset ATAC matrix to same genes
  atac_mtx_twas <- atac_matrix[rownames(atac_matrix) %in% rownames(rna_mtx_twas), ]

  # Merge RNA and ATAC data
  reg_data <- atac_mtx_twas %>%
    as.data.frame() %>%
    tibble::rownames_to_column("Gene") %>%
    dplyr::left_join(
      rna_mtx_twas %>%
        as.data.frame() %>%
        tibble::rownames_to_column("Gene"),
      by = "Gene",
      suffix = c("_atac", "_rna")
    ) %>%
    dplyr::filter(!is.na(ZSTAT))

  # Convert "-" to "_" in column names for formula compatibility
  colnames(reg_data) <- gsub("-", "_", colnames(reg_data))

  return(reg_data)
}
