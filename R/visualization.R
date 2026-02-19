#' Plot DISCOVER results on a dimensionality reduction embedding
#'
#' Colors cells by \code{-log10(p-value)} from either the GLM screen
#' (\code{\link{run_glm_regression}}) or the mixture + XICOR analysis
#' (\code{\link{run_mixture_xicor}}) overlaid on UMAP, tSNE, or any other
#' 2-D embedding.
#'
#' @param coords Data frame with a \code{Cell} column and two numeric coordinate
#'   columns (e.g. \code{UMAP_1}/\code{UMAP_2}, \code{tsne_1}/\code{tsne_2}).
#'   Rownames are also accepted as the cell identifier if a \code{Cell} column
#'   is absent.
#' @param results Data frame with a \code{Cell} column and a p-value column
#'   (e.g. output of \code{run_glm_regression()} or \code{run_mixture_xicor()}).
#'   For mixture results with two cluster rows per cell, the row with the
#'   smallest p-value is used automatically.
#' @param p_col Character string naming the p-value column in \code{results}
#'   (default: \code{"rna_atac_p"}).
#' @param x_col Character string naming the x-axis coordinate column in
#'   \code{coords}. If \code{NULL} (default), auto-detected from common names
#'   (\code{UMAP_1}, \code{umap_1}, \code{tsne_1}, \code{tSNE_1}, etc.).
#' @param y_col Character string naming the y-axis coordinate column in
#'   \code{coords}. Auto-detected if \code{NULL}.
#' @param title Plot title (default: \code{"DISCOVER Results"}).
#' @param cap_quantile Quantile used to cap extreme \code{-log10(p)} values to
#'   prevent outliers from dominating the colour scale (default: \code{0.999}).
#' @param midpoint Midpoint for the diverging colour scale in \code{-log10(p)}
#'   units (default: \code{1.3}, which corresponds to p = 0.05).
#' @param low_color Colour for low \code{-log10(p)} values (default:
#'   \code{"lightblue"}).
#' @param high_color Colour for high \code{-log10(p)} values (default:
#'   \code{"red"}).
#' @param point_size Numeric point size passed to \code{geom_point}
#'   (default: \code{1.2}).
#' @param point_alpha Numeric alpha for cells with a matched p-value
#'   (default: \code{0.7}).
#'
#' @return A \code{ggplot2} object. Use \code{ggsave()} to save to a file.
#' @export
#'
#' @examples
#' \dontrun{
#' # ---- Full two-stage workflow ----
#' reg_data  <- prepare_regression_data(rna_mtx, atac_gene_mtx, twas_res)
#' glm_res   <- run_glm_regression(reg_data)
#' sig_cells <- filter_significant_cells(glm_res)
#' mix_res   <- run_mixture_xicor(reg_data, sig_cells = sig_cells)
#'
#' # ---- UMAP from a Seurat object ----
#' umap_coords <- as.data.frame(Embeddings(seurat_obj, "umap"))
#' umap_coords$Cell <- gsub("-", "_", rownames(umap_coords))
#'
#' # Stage 1 results on UMAP
#' p1 <- plot_discover_results(umap_coords, glm_res,
#'                             title = "GLM: RNA-ATAC interaction p-value")
#' ggsave("umap_glm_rna_atac_p.pdf", p1, width = 9, height = 6)
#'
#' # Stage 2 results on UMAP (best cluster per cell selected automatically)
#' p2 <- plot_discover_results(umap_coords, mix_res,
#'                             title = "Mixture XICOR: RNA-ATAC p-value")
#' ggsave("umap_mix_rna_atac_p.pdf", p2, width = 9, height = 6)
#' }
plot_discover_results <- function(coords,
                                  results,
                                  p_col        = "rna_atac_p",
                                  x_col        = NULL,
                                  y_col        = NULL,
                                  title        = "DISCOVER Results",
                                  cap_quantile = 0.999,
                                  midpoint     = 1.3,
                                  low_color    = "lightblue",
                                  high_color   = "red",
                                  point_size   = 1.2,
                                  point_alpha  = 0.7) {

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting. Please install it.")
  }

  # Validate p_col
  if (!p_col %in% colnames(results)) {
    stop(paste("Column", p_col, "not found in results"))
  }

  # Ensure coords has a Cell column (fall back to rownames)
  if (!"Cell" %in% colnames(coords)) {
    if (!is.null(rownames(coords))) {
      coords$Cell <- rownames(coords)
    } else {
      stop("'coords' must have a 'Cell' column or rownames identifying each cell.")
    }
  }

  # Auto-detect x/y columns
  x_col <- .detect_coord_col(coords, x_col, axis = "x")
  y_col <- .detect_coord_col(coords, y_col, axis = "y")

  # For mixture results: keep only the row with smallest p per cell
  results_min <- results %>%
    dplyr::group_by(Cell) %>%
    dplyr::arrange(!!rlang::sym(p_col)) %>%
    dplyr::slice_head(n = 1) %>%
    dplyr::ungroup() %>%
    dplyr::select(Cell, !!rlang::sym(p_col))

  # Join coordinates with p-values
  plt_data <- coords %>%
    dplyr::left_join(results_min, by = "Cell")

  # Compute -log10(p) and cap at quantile
  raw_log_p <- -log10(plt_data[[p_col]])
  cap_val   <- stats::quantile(raw_log_p, cap_quantile, na.rm = TRUE)
  plt_data$log_p <- ifelse(raw_log_p > cap_val, cap_val, raw_log_p)

  # Sort: unmatched cells (NA) plotted first so significant cells sit on top
  plt_data <- dplyr::arrange(plt_data,
                              dplyr::desc(is.na(plt_data$log_p)),
                              plt_data$log_p)

  ggplot2::ggplot(plt_data,
                  ggplot2::aes(
                    x     = .data[[x_col]],
                    y     = .data[[y_col]],
                    color = log_p,
                    alpha = ifelse(is.na(log_p), 0.15, point_alpha)
                  )) +
    ggplot2::geom_point(size = point_size) +
    ggplot2::scale_color_gradient2(
      low      = low_color,
      mid      = "white",
      high     = high_color,
      midpoint = midpoint,
      na.value = "grey80",
      name     = expression(-log[10](p))
    ) +
    ggplot2::scale_alpha_identity() +
    ggplot2::theme_bw() +
    ggplot2::labs(title = title, x = x_col, y = y_col)
}


# Internal: auto-detect x or y coordinate column name
.detect_coord_col <- function(coords, user_col, axis = "x") {

  if (!is.null(user_col)) {
    if (!user_col %in% colnames(coords)) {
      stop(paste("Column", user_col, "not found in coords"))
    }
    return(user_col)
  }

  patterns <- if (axis == "x") {
    c("UMAP_1", "umap_1", "umap1", "rnaUMAP_1",
      "tSNE_1", "tsne_1", "tsne1",
      "PC_1",   "pc_1",   "PC1")
  } else {
    c("UMAP_2", "umap_2", "umap2", "rnaUMAP_2",
      "tSNE_2", "tsne_2", "tsne2",
      "PC_2",   "pc_2",   "PC2")
  }

  hit <- patterns[patterns %in% colnames(coords)]
  if (length(hit) == 0) {
    stop(paste0(
      "Cannot auto-detect ", axis, "-axis column. ",
      "Please specify ", if (axis == "x") "x_col" else "y_col", "."
    ))
  }
  hit[1]
}
