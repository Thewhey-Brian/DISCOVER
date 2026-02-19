# DISCOVER

**D**etect **I**ntegration of **S**ingle-**C**ell **O**mics and GWAS/**V**TWAS **R**esults

## Overview

DISCOVER is an R package for integrating single-cell multiome data (scRNA-seq + scATAC-seq)
with GWAS/TWAS results to identify **cell-specific regulatory mechanisms** underlying complex
diseases. It uses a two-stage approach:

1. **Stage 1 — GLM screen**: Fast parallel GLM (`ZSTAT ~ RNA × ATAC + mean_expression`) on
   every cell to find those with significant RNA-chromatin interaction effects.
2. **Stage 2 — Mixture + XICOR**: Mixture model (k=2) clustering followed by XICOR rank
   correlation within each cluster, run only on the significant cells from Stage 1.

---

## Installation

```r
# Install DISCOVER from GitHub
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("Thewhey-Brian/DISCOVER")

# Bioconductor dependencies (for peak annotation)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c(
  "ChIPseeker",
  "GenomicRanges",
  "TxDb.Hsapiens.UCSC.hg38.knownGene",   # human hg38
  "TxDb.Mmusculus.UCSC.mm10.knownGene",  # mouse mm10
  "org.Hs.eg.db",                         # human gene symbols
  "org.Mm.eg.db"                          # mouse gene symbols
))
```

---

## Quick Start with the Mini Dataset

A pre-processed lung cancer example dataset (`Pipeline_mixture_module_lung_data_mini.RData`)
is included in the repository. It contains a single object `reg_data`: a sparse matrix of
10,252 genes × 1,000 lung cells (both RNA and ATAC columns), with TWAS Z-statistics from a
lung cancer TWAS. It is the direct output of `prepare_regression_data()` and can be used
immediately with both analysis stages.

```r
library(DISCOVER)
library(Matrix)

# Load the bundled example dataset
data_path <- system.file("extdata", "Pipeline_mixture_module_lung_data_mini.RData",
                         package = "DISCOVER")
load(data_path)

# Convert sparse matrix to data frame (required by analysis functions)
# as.matrix() is needed first because reg_data is stored as a dgCMatrix
reg_data <- as.data.frame(as.matrix(reg_data))

# ── Stage 1: GLM screen on all 1,000 cells ─────────────────────────────────
glm_res <- run_glm_regression(reg_data, n_workers = 4)
head(glm_res[, c("Cell", "rna_p", "atac_p", "rna_atac_p")])

# ── Filter to significant cells ─────────────────────────────────────────────
sig_cells <- filter_significant_cells(glm_res, p_col = "rna_atac_p", threshold = 0.05)
cat(length(sig_cells), "significant cells found\n")

# ── Stage 2: Mixture model + XICOR on significant cells ────────────────────
mix_res <- run_mixture_xicor(reg_data, sig_cells = sig_cells, n_workers = 4)
head(mix_res[, c("Cell", "cluster", "rna_atac_p", "genes")])
```

### Visualising results on a UMAP

If you have UMAP coordinates for the same cells (e.g. from the Seurat object), you can
overlay the p-values directly:

```r
# umap_coords: data frame with columns Cell, UMAP_1, UMAP_2
# (Cell values must match column names in reg_data, i.e. with "-" → "_")

# Stage 1 results
p1 <- plot_discover_results(
  umap_coords, glm_res,
  title = "Stage 1 GLM: RNA-ATAC interaction p-value"
)

# Stage 2 results (best cluster per cell selected automatically)
p2 <- plot_discover_results(
  umap_coords, mix_res,
  title = "Stage 2 Mixture XICOR: RNA-ATAC p-value"
)

ggplot2::ggsave("umap_stage1.pdf", p1, width = 9, height = 6)
ggplot2::ggsave("umap_stage2.pdf", p2, width = 9, height = 6)
```

---

## Full Workflow (from raw data)

### Step 1 — Load single-cell multiome data

```r
library(DISCOVER)
library(Seurat)
library(Signac)

seurat_obj <- readRDS("path/to/seurat_object.rds")

rna_matrix  <- seurat_obj@assays$RNA@data        # genes × cells sparse matrix
atac_matrix <- seurat_obj@assays$ATAC@data       # peaks × cells sparse matrix
```

### Step 2 — Annotate ATAC peaks and aggregate to gene level

```r
# Annotate peaks with gene symbols (hg38 or mm10)
peaks_gr   <- granges(seurat_obj[["ATAC"]])
peak_anno  <- annotate_peaks(peaks_gr, genome = "hg38")

# Sum all peaks per gene → gene-level accessibility matrix
atac_gene_matrix <- aggregate_peaks_to_genes(atac_matrix, peak_anno)
```

### Step 3 — Load TWAS results and prepare regression data

TWAS results need at minimum a gene identifier column and either `TWAS.P` or `TWAS.Z`:

```
ID              TWAS.P
ENSG00000001    0.0003
ENSG00000002    0.04
```

```r
twas_results <- read.table("path/to/twas_results.dat", header = TRUE)

# Merge RNA, ATAC, and TWAS into one analysis-ready data frame
reg_data <- prepare_regression_data(
  rna_matrix   = rna_matrix,
  atac_matrix  = atac_gene_matrix,
  twas_results = twas_results,
  gene_col     = "ID"   # column name for the gene ID in twas_results
)
```

`reg_data` will have rows = genes and columns:
`Gene`, `{cell}_rna` (one per cell), `{cell}_atac` (one per cell), `ZSTAT`, `mean_expression`

### Step 4 — Stage 1: GLM screen

```r
glm_res <- run_glm_regression(reg_data, n_workers = 8)

# Filter to cells with significant RNA-ATAC interaction
sig_cells <- filter_significant_cells(glm_res, p_col = "rna_atac_p", threshold = 0.05)
```

### Step 5 — Stage 2: Mixture model + XICOR

```r
mix_res <- run_mixture_xicor(reg_data, sig_cells = sig_cells, n_workers = 8)
```

### Step 6 — Visualise

```r
umap_coords <- as.data.frame(Embeddings(seurat_obj, "umap"))
umap_coords$Cell <- gsub("-", "_", rownames(umap_coords))

p <- plot_discover_results(umap_coords, mix_res,
                            title = "RNA-ATAC interaction (mixture XICOR)")
ggplot2::ggsave("umap_results.pdf", p, width = 9, height = 6)
```

---

## Function Reference

### Data preparation

| Function | Description |
|---|---|
| `annotate_peaks(peaks, genome)` | Annotate a GRanges of ATAC peaks with gene symbols via ChIPseeker |
| `aggregate_peaks_to_genes(atac_matrix, peak_annotation)` | Sum peaks → gene-level accessibility |
| `convert_twas_pvalue(twas_pvalues)` | Convert TWAS p-values to Z-statistics |
| `prepare_regression_data(rna_matrix, atac_matrix, twas_results, gene_col)` | Merge all inputs into `reg_data` |

### Analysis

| Function | Description |
|---|---|
| `run_glm_regression(regression_data, sig_cells, n_workers, progress)` | Stage 1: parallel Gaussian GLM screen |
| `filter_significant_cells(glm_results, p_col, threshold)` | Extract cell IDs below a p-value threshold |
| `run_mixture_xicor(regression_data, sig_cells, n_workers, progress)` | Stage 2: FlexMix (k=2) + XICOR per cluster |

### Visualisation

| Function | Description |
|---|---|
| `plot_discover_results(coords, results, p_col, x_col, y_col, ...)` | Overlay −log10(p) on UMAP / tSNE embedding |

---

## Input Requirements

| Data | Format | Key columns |
|---|---|---|
| RNA matrix | Sparse matrix (genes × cells) | rownames = gene symbols |
| ATAC matrix | Sparse matrix (peaks × cells) | rownames = `chr-start-end` |
| TWAS results | Data frame | gene ID column + `TWAS.P` or `TWAS.Z` |
| UMAP/tSNE coords | Data frame | `Cell` + coordinate columns |

**Note:** Cell barcodes containing `-` are automatically converted to `_` during
`prepare_regression_data()` for formula compatibility. Ensure your coordinate data frame
uses the same convention (e.g. `gsub("-", "_", rownames(umap_coords))`).

---

## Output Format

### `run_glm_regression()` — one row per cell

| Column | Description |
|---|---|
| `Cell` | Cell barcode |
| `rna`, `rna_se`, `rna_p` | GLM coefficient for RNA |
| `atac`, `atac_se`, `atac_p` | GLM coefficient for ATAC |
| `mean`, `mean_se`, `mean_p` | GLM coefficient for mean expression |
| `rna_atac`, `rna_atac_se`, `rna_atac_p` | GLM coefficient for RNA×ATAC interaction |

### `run_mixture_xicor()` — two rows per cell (one per cluster)

| Column | Description |
|---|---|
| `Cell` | Cell barcode |
| `cluster` | Cluster assignment (1 or 2) |
| `rna`, `rna_se`, `rna_p` | XICOR correlation for RNA |
| `atac`, `atac_se`, `atac_p` | XICOR correlation for ATAC |
| `rna_atac`, `rna_atac_se`, `rna_atac_p` | XICOR correlation for RNA×ATAC interaction |
| `genes` | Comma-separated gene list for this cluster |

---

## Applications

DISCOVER has been applied to:
- **Lung cancer** — human lung tissue single-cell multiome + lung cancer GWAS/TWAS
- **Renal cell carcinoma (RCC)** — mouse kidney single-cell data + RCC GWAS/TWAS meta-analysis

---

## Citation

If you use DISCOVER in your research, please cite:

```
Guo, X., et al. (2025). DISCOVER: Integration of Single-Cell Multiome Data
with GWAS/TWAS Results to Identify Cell-Specific Disease Mechanisms.
[Journal], [Volume]([Issue]), [Pages].
```

---

## License

MIT License — see `LICENSE` for details.

## Author

Xinyu Guo, Johns Hopkins University (<xguo45@jhu.edu>)

## Support

Please use [GitHub Issues](https://github.com/Thewhey-Brian/DISCOVER/issues) to report bugs
or request features.
