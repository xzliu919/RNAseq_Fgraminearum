# =============================================================================
# Step 4 & 5: Differential Expression, Batch Correction & Time-Series Clustering
# =============================================================================
# Description:
#   This R script performs the following analyses on raw gene count data:
#     1. Data preparation, filtering, and TMM normalization
#     2. Differential expression analysis using edgeR (with batch correction)
#     3. Batch effect removal using limma::removeBatchEffect
#     4. Time-series clustering with Mfuzz (fuzzy c-means)
#
# Input:
#   - Raw count matrix:  results/all_samples_raw_counts.txt
#                         (from featureCounts, first annotation columns + count columns)
# Output:
#   - DEG results table (topTags)
#   - Batch-corrected logCPM matrix
#   - Mfuzz cluster assignments and plots (results/mfuzz_clusters.pdf)
#
# Requirements (R packages):
#   - edgeR, limma, Mfuzz
#   Install with: install.packages("BiocManager")
#                 BiocManager::install(c("edgeR", "limma"))
#                 BiocManager::install("Mfuzz")
#
# Usage:
#   Rscript scripts/04_dge_batch_correction_clustering.R
#
# Note:
#   - Edit the 'targets' data.frame to match your actual experimental design.
#   - Adjust the Mfuzz clustering 'c' parameter (number of clusters) as needed.
# =============================================================================

# ---------------------------------------------------------------------------
# 0. Load required packages
# ---------------------------------------------------------------------------
library(edgeR)
library(limma)
library(Mfuzz)

# ---------------------------------------------------------------------------
# 1. Data Preparation
# ---------------------------------------------------------------------------
# Read raw counts (skip comment lines with '#').
counts_file <- "results/all_samples_raw_counts.txt"
if (!file.exists(counts_file)) {
  counts_file <- "../results/all_samples_raw_counts.txt"
}
if (!file.exists(counts_file)) {
  stop("Count file not found. Run featureCounts first: bash scripts/03_featurecounts_quantification.sh")
}

cat("Reading:", counts_file, "\n")
counts_data <- read.table(counts_file,
                          header = TRUE, row.names = 1, comment.char = "#")

# Auto-detect count columns: featureCounts format has annotation columns
# (Chr, Start, End, Strand, Length) before the sample count columns.
anno_cols <- grep("^(Chr|Start|End|Strand|Length)$", colnames(counts_data))
count_start <- if (length(anno_cols) > 0) max(anno_cols) + 1 else 1
counts_data <- counts_data[, count_start:ncol(counts_data), drop = FALSE]

cat("Samples:", ncol(counts_data), "\n")
cat("Total genes:", nrow(counts_data), "\n")

# ---- EDIT THIS SECTION: match your sample metadata -------------------------
targets <- data.frame(
  Sample    = colnames(counts_data),
  Timepoint = factor(c("0h", "0h", "0h", "24h", "24h", "24h", "48h", "48h", "48h")),
  Batch     = factor(c("B1", "B2", "B1", "B1", "B2", "B1", "B1", "B2", "B1"))
)
# ---------------------------------------------------------------------------

# Build DGEList and filter lowly expressed genes.
y <- DGEList(counts = counts_data, group = targets$Timepoint)
keep <- filterByExpr(y, group = targets$Timepoint)
y <- y[keep, , keep.lib.sizes = FALSE]
cat("Genes after filtering:", sum(keep), "\n")

# TMM normalization
y <- calcNormFactors(y)

# ---------------------------------------------------------------------------
# 2. Differential Expression with edgeR (accounting for batch)
# ---------------------------------------------------------------------------
cat("\n=== Differential Expression Analysis ===\n")

# Design matrix includes Batch as a blocking factor:
design <- model.matrix(~ Batch + Timepoint, data = targets)
y <- estimateDisp(y, design)

# Quasi-likelihood negative binomial GLM fit
fit <- glmQLFit(y, design)

# Contrast: 48h vs 24h (adjust column name to match your design)
contrast_col <- grep("^Timepoint", colnames(design), value = TRUE)
if (length(contrast_col) == 0) {
  stop("No Timepoint column found in design matrix. Check targets definition.")
}
cat("Testing contrast:", contrast_col, "\n")

qlf <- glmQLFTest(fit, coef = contrast_col[1])
deg_results <- topTags(qlf, n = Inf)$table

# Filter: |log2FC| > 1 & adjusted p-value < 0.05
sig_degs <- deg_results[abs(deg_results$logFC) > 1 &
                        deg_results$FDR < 0.05, ]
sig_gene_ids <- rownames(sig_degs)
cat("Significant DEGs:", length(sig_gene_ids), "\n")

if (length(sig_gene_ids) > 0) {
  cat("\nTop 10 DEGs:\n")
  print(head(sig_degs[order(sig_degs$FDR), ], 10))

  # Save full DEG results
  write.csv(deg_results, "results/deg_results_all.csv", quote = FALSE)
  write.csv(sig_degs, "results/deg_results_significant.csv", quote = FALSE)
  cat("DEG results saved to results/deg_results_*.csv\n")
}

# ---------------------------------------------------------------------------
# 3. Batch Effect Correction (for visualization & clustering)
# ---------------------------------------------------------------------------
cat("\n=== Batch Effect Correction ===\n")
logcpm <- cpm(y, log = TRUE)
logcpm_corrected <- removeBatchEffect(
  logcpm,
  batch   = targets$Batch,
  design  = model.matrix(~ Timepoint, data = targets)
)
cat("Batch-corrected logCPM matrix:", dim(logcpm_corrected)[1], "x",
    dim(logcpm_corrected)[2], "\n")

# ---------------------------------------------------------------------------
# 4. Time-Series Clustering with Mfuzz
# ---------------------------------------------------------------------------
cat("\n=== Mfuzz Time-Series Clustering ===\n")

if (length(sig_gene_ids) < 4) {
  cat("Too few DEGs for clustering (< 4). Skipping Mfuzz.\n")
  quit(save = "no")
}

# Subset to significant DEGs with batch-corrected expression.
cluster_data <- logcpm_corrected[sig_gene_ids, ]

# Average replicates per time point.
time_levels <- levels(targets$Timepoint)
mean_exprs <- sapply(time_levels, function(lvl) {
  rowMeans(cluster_data[, targets$Timepoint == lvl, drop = FALSE])
})

# Build ExpressionSet object for Mfuzz.
eset <- new("ExpressionSet", exprs = as.matrix(mean_exprs))
eset <- standardise(eset)

# Estimate optimal fuzzifier m.
m_val <- mestimate(eset)
cat("Estimated fuzzifier m:", round(m_val, 4), "\n")

# Perform fuzzy c-means clustering.
c_clusters <- min(6, nrow(mean_exprs))
if (c_clusters < 2) {
  cat("Too few genes for clustering. Skipping Mfuzz.\n")
  quit(save = "no")
}

cl <- mfuzz(eset, c = c_clusters, m = m_val)
cat("Cluster sizes:", table(cl$cluster), "\n")

# Plot clusters manually (mfuzz.plot2 has known issues with empty PDF output).
cluster_vals <- sort(unique(cl$cluster))
n_clusters <- length(cluster_vals)
cluster_colors <- c("red", "blue", "green4", "orange", "purple", "cyan3")
time_labels <- colnames(mean_exprs)
expr_matrix <- exprs(eset)

pdf("results/mfuzz_clusters.pdf", width = 12, height = 10)
layout(matrix(1:min(n_clusters, 6), nrow = 2, byrow = TRUE))
par(mar = c(4, 4, 2, 1))

for (idx in seq_along(cluster_vals)) {
  k <- cluster_vals[idx]
  genes_in_cluster <- which(cl$cluster == k)
  n_genes <- length(genes_in_cluster)

  plot(1:ncol(expr_matrix), rep(0, ncol(expr_matrix)),
       type = "n", ylim = c(-2, 2),
       xlab = "Time point", ylab = "Standardized expression",
       main = paste("Cluster", k, "(", n_genes, "genes)"),
       xaxt = "n")
  axis(1, at = 1:ncol(expr_matrix), labels = time_labels)

  for (i in genes_in_cluster) {
    lines(1:ncol(expr_matrix), expr_matrix[i, ],
          col = adjustcolor(cluster_colors[k], alpha.f = 0.08))
  }

  # Cluster centroid
  centroid <- colMeans(expr_matrix[genes_in_cluster, , drop = FALSE])
  lines(1:ncol(expr_matrix), centroid, col = cluster_colors[k], lwd = 3)
}
dev.off()

# Save cluster membership
write.csv(cl$cluster, file = "results/mfuzz_clusters.csv")
cat("Mfuzz cluster memberships saved to results/mfuzz_clusters.csv\n")
cat("Mfuzz plot saved to results/mfuzz_clusters.pdf\n")
cat("\n=== Pipeline completed successfully ===\n")
