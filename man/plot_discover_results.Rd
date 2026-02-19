% Please edit documentation in R/visualization.R
\name{plot_discover_results}
\alias{plot_discover_results}
\title{Plot DISCOVER results on a dimensionality reduction embedding}
\usage{
plot_discover_results(
  coords,
  results,
  p_col = "rna_atac_p",
  x_col = NULL,
  y_col = NULL,
  title = "DISCOVER Results",
  cap_quantile = 0.999,
  midpoint = 1.3,
  low_color = "lightblue",
  high_color = "red",
  point_size = 1.2,
  point_alpha = 0.7
)
}
\arguments{
\item{coords}{Data frame with a \code{Cell} column and two numeric coordinate
columns (e.g. \code{UMAP_1}/\code{UMAP_2}, \code{tsne_1}/\code{tsne_2}).
Rownames are accepted as the cell identifier if a \code{Cell} column is absent.}

\item{results}{Data frame with a \code{Cell} column and a p-value column
(output of \code{\link{run_glm_regression}()} or \code{\link{run_mixture_xicor}()}).
For mixture results with two cluster rows per cell, the row with the smallest
p-value is selected automatically.}

\item{p_col}{Character string naming the p-value column in \code{results}
(default: \code{"rna_atac_p"}).}

\item{x_col}{Character string naming the x-axis coordinate column. If \code{NULL}
(default), auto-detected from common names (\code{UMAP_1}, \code{umap_1},
\code{tsne_1}, \code{tSNE_1}, etc.).}

\item{y_col}{Character string naming the y-axis coordinate column. Auto-detected
if \code{NULL}.}

\item{title}{Plot title (default: \code{"DISCOVER Results"}).}

\item{cap_quantile}{Quantile used to cap extreme \code{-log10(p)} values
(default: \code{0.999}).}

\item{midpoint}{Midpoint for the diverging colour scale in \code{-log10(p)}
units (default: \code{1.3}, corresponding to p = 0.05).}

\item{low_color}{Colour for low \code{-log10(p)} values (default: \code{"lightblue"}).}

\item{high_color}{Colour for high \code{-log10(p)} values (default: \code{"red"}).}

\item{point_size}{Numeric point size (default: \code{1.2}).}

\item{point_alpha}{Numeric alpha for cells with a matched p-value (default: \code{0.7}).}
}
\value{
A \code{ggplot2} object. Use \code{ggsave()} to write to a file.
}
\description{
Colors cells by \code{-log10(p-value)} from either the GLM screen
(\code{\link{run_glm_regression}}) or the mixture + XICOR analysis
(\code{\link{run_mixture_xicor}}) on top of a UMAP, tSNE, or other 2-D embedding.
Cells with no matched result are plotted in grey at low opacity.
}
\examples{
\dontrun{
# Build regression data and run both stages
reg_data  <- prepare_regression_data(rna_mtx, atac_gene_mtx, twas_res)
glm_res   <- run_glm_regression(reg_data)
sig_cells <- filter_significant_cells(glm_res)
mix_res   <- run_mixture_xicor(reg_data, sig_cells = sig_cells)

# Extract UMAP coordinates from a Seurat object
umap_coords <- as.data.frame(Embeddings(seurat_obj, "umap"))
umap_coords$Cell <- gsub("-", "_", rownames(umap_coords))

# Stage 1 plot
p1 <- plot_discover_results(umap_coords, glm_res,
                            title = "GLM: RNA-ATAC interaction p-value")
ggsave("umap_glm.pdf", p1, width = 9, height = 6)

# Stage 2 plot
p2 <- plot_discover_results(umap_coords, mix_res,
                            title = "Mixture XICOR: RNA-ATAC p-value")
ggsave("umap_mixture.pdf", p2, width = 9, height = 6)

# Custom p-value column or axis names
p3 <- plot_discover_results(umap_coords, glm_res,
                            p_col = "rna_p",
                            x_col = "rnaUMAP_1", y_col = "rnaUMAP_2",
                            high_color = "orange")
}
}
