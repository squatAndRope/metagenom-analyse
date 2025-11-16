#!/usr/bin/env Rscript

# Set CRAN mirror
options(repos = c(CRAN = "https://cloud.r-project.org/"))

# Load library
library(UpSetR)

# Read and prepare data
cat("Creating UpSet plot for differential abundance methods...\n")
data <- read.csv("results/step_7/method_comparison_matrix_final.csv", stringsAsFactors = FALSE)

# Convert to numeric format (required by UpSetR)
method_cols <- c("CLR_Wilcoxon", "Log_ttest", "Relative_MannWhitney", "DESeq2")
for (col in method_cols) {
  data[[col]] <- as.numeric(as.logical(data[[col]]))
}

# Filter to significant taxa only
data_sig <- data[rowSums(data[, method_cols]) > 0, ]
cat("Plotting", nrow(data_sig), "significant taxa across", length(method_cols), "methods\n")

# Create publication-quality UpSet plot
png("results/step_7_fixed/upset_plot_methods.png", 
    width = 14, height = 10, units = "in", res = 300)

upset(data_sig, 
      sets = method_cols,
      sets.bar.color = "#2E86AB",
      main.bar.color = "#A23B72", 
      matrix.color = "#F18F01",
      order.by = "freq",
      decreasing = TRUE,
      mb.ratio = c(0.6, 0.4),
      number.angles = 30,
      point.size = 4,
      line.size = 1.5,
      mainbar.y.label = "Number of Taxa",
      sets.x.label = "Taxa per Method",
      text.scale = c(1.5, 1.5, 1.2, 1.2, 2, 1),
      set_size.show = TRUE)

dev.off()

# Also create PDF version
pdf("results/step_7_fixed/upset_plot_methods.pdf", width = 14, height = 10)
upset(data_sig, 
      sets = method_cols,
      sets.bar.color = "#2E86AB",
      main.bar.color = "#A23B72", 
      matrix.color = "#F18F01",
      order.by = "freq",
      decreasing = TRUE,
      mb.ratio = c(0.6, 0.4),
      number.angles = 30,
      point.size = 4,
      line.size = 1.5,
      mainbar.y.label = "Number of Taxa",
      sets.x.label = "Taxa per Method",
      text.scale = c(1.5, 1.5, 1.2, 1.2, 2, 1))
dev.off()

cat("UpSet plots saved successfully!\n")
cat("- PNG: results/step_7_fixed/upset_plot_methods.png\n")
cat("- PDF: results/step_7_fixed/upset_plot_methods.pdf\n")

# Print summary statistics
cat("\nSummary:\n")
set_sizes <- colSums(data_sig[, method_cols])
for (i in seq_along(method_cols)) {
  cat("", method_cols[i], ":", set_sizes[i], "significant taxa\n")
}
cat("Total unique significant taxa:", nrow(data_sig), "\n")