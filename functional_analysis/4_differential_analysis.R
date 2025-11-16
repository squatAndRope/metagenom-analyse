# Simple Differential Analysis without DESeq2
# Uses robust statistical tests that work with basic R

# Load only essential packages
library(tidyverse)

cat("=== Simple Differential Abundance Analysis ===\n")

# Read data
abundance <- read.csv("results/step_1/abundance_matrix.csv")
metadata <- read.csv("results/step_1/metadata.csv")

cat("Loaded data:\n")
cat("- Taxa:", nrow(abundance), "\n")
cat("- Total samples:", ncol(abundance)-1, "\n")

# Filter to V and N samples only
metadata_vn <- metadata %>% filter(condition %in% c("V", "N"))

cat("- V samples:", sum(metadata_vn$condition == "V"), "\n")
cat("- N samples:", sum(metadata_vn$condition == "N"), "\n")

# Prepare count matrix
taxon_names <- abundance$taxon
count_matrix <- abundance[, metadata_vn$sample]
rownames(count_matrix) <- taxon_names

# Convert to matrix and ensure numeric
count_matrix <- as.matrix(count_matrix)
mode(count_matrix) <- "numeric"

cat("Count matrix prepared:", nrow(count_matrix), "taxa x", ncol(count_matrix), "samples\n")

# =============================================================================
# CLR TRANSFORMATION AND WILCOXON TEST (ROBUST METHOD)
# =============================================================================

cat("\nRunning CLR transformation and Wilcoxon tests...\n")

# CLR transformation function
clr_transform <- function(x) {
  x <- x + 0.5  # Add pseudocount
  geom_mean <- exp(mean(log(x)))
  return(log2(x / geom_mean))
}

# Apply CLR transformation to each sample
clr_matrix <- apply(count_matrix, 2, clr_transform)
rownames(clr_matrix) <- taxon_names

# Get sample groups
v_samples <- metadata_vn$sample[metadata_vn$condition == "V"]
n_samples <- metadata_vn$sample[metadata_vn$condition == "N"]

# Initialize results
results <- data.frame(
  taxon = taxon_names,
  mean_V = NA,
  mean_N = NA,
  median_V = NA,
  median_N = NA,
  log2FC = NA,
  pvalue = NA,
  stringsAsFactors = FALSE
)

# Progress bar
pb <- txtProgressBar(min = 0, max = nrow(clr_matrix), style = 3)

# Test each taxon
for (i in 1:nrow(clr_matrix)) {
  setTxtProgressBar(pb, i)
  
  # Get CLR-transformed values for each group
  v_values <- clr_matrix[i, v_samples]
  n_values <- clr_matrix[i, n_samples]
  
  # Calculate means and medians
  results$mean_V[i] <- mean(v_values, na.rm = TRUE)
  results$mean_N[i] <- mean(n_values, na.rm = TRUE)
  results$median_V[i] <- median(v_values, na.rm = TRUE)
  results$median_N[i] <- median(n_values, na.rm = TRUE)
  
  # Calculate log2 fold change (N vs V)
  results$log2FC[i] <- results$mean_N[i] - results$mean_V[i]
  
  # Robust statistical test
  tryCatch({
    test_result <- wilcox.test(n_values, v_values, exact = FALSE)
    results$pvalue[i] <- test_result$p.value
  }, error = function(e) {
    results$pvalue[i] <- 1.0  # Set to non-significant if test fails
  })
}

close(pb)

# Multiple testing correction
results$padj <- p.adjust(results$pvalue, method = "BH")
results$significant <- results$padj < 0.05

# =============================================================================
# SAVE RESULTS
# =============================================================================

cat("\nSaving results...\n")

# Save all results
write.csv(results, "results/step_4/differential_analysis_results_CLR.csv", row.names = FALSE)

# Save significant taxa only
sig_taxa <- results %>% 
  filter(significant == TRUE) %>%
  arrange(padj)

write.csv(sig_taxa, "results/step_4/significant_taxa_CLR.csv", row.names = FALSE)

cat("Found", nrow(sig_taxa), "significant taxa (FDR < 0.05)\n")

# =============================================================================
# CREATE VISUALIZATIONS
# =============================================================================

cat("Creating visualizations...\n")

# 1. Volcano plot
pdf("results/step_4/volcano_plot_CLR.pdf", width = 8, height = 6)
plot(
  results$log2FC, 
  -log10(results$pvalue),
  xlab = "log2 Fold Change (N vs V)",
  ylab = "-log10(p-value)",
  main = "Volcano Plot (CLR-transformed data)",
  pch = 19,
  col = ifelse(results$significant, "red", "grey"),
  cex = 0.8
)
# Add significance line
abline(h = -log10(0.05), lty = 2, col = "blue")
abline(v = 0, lty = 2, col = "grey")
# Add legend
legend("topright", 
       c("Significant (FDR < 0.05)", "Not significant"), 
       col = c("red", "grey"), 
       pch = 19)
dev.off()

# 2. MA-like plot
pdf("results/step_4/ma_plot_CLR.pdf", width = 8, height = 6)
# Calculate mean abundance for x-axis
mean_abundance <- (results$mean_V + results$mean_N) / 2

plot(
  mean_abundance,
  results$log2FC,
  xlab = "Mean CLR abundance",
  ylab = "log2 Fold Change (N vs V)",
  main = "MA Plot (CLR-transformed data)",
  pch = 19,
  col = ifelse(results$significant, "red", "grey"),
  cex = 0.8
)
abline(h = 0, lty = 2, col = "blue")
legend("topright", 
       c("Significant (FDR < 0.05)", "Not significant"), 
       col = c("red", "grey"), 
       pch = 19)
dev.off()

# 3. Boxplot of top significant taxa (if any found)
if (nrow(sig_taxa) > 0) {
  
  # Select top 12 most significant taxa for plotting
  top_taxa <- head(sig_taxa, 12)
  
  pdf("results/step_4/boxplot_top_taxa.pdf", width = 12, height = 8)
  par(mfrow = c(3, 4), mar = c(4, 4, 2, 1))
  
  for (i in 1:nrow(top_taxa)) {
    taxon_name <- top_taxa$taxon[i]
    taxon_idx <- which(taxon_names == taxon_name)
    
    # Get CLR values for this taxon
    v_vals <- clr_matrix[taxon_idx, v_samples]
    n_vals <- clr_matrix[taxon_idx, n_samples]
    
    # Create boxplot
    boxplot(
      list("V" = v_vals, "N" = n_vals),
      main = paste("Top", i, ":", substr(taxon_name, 1, 30)),
      ylab = "CLR abundance",
      col = c("lightblue", "lightcoral"),
      cex.main = 0.8
    )
    
    # Add p-value
    mtext(paste("p =", format(top_taxa$padj[i], digits = 3)), 
          side = 3, line = -1, cex = 0.7)
  }
  dev.off()
}

# =============================================================================
# SUMMARY REPORT
# =============================================================================

cat("\n=== Analysis Summary ===\n")
cat("Method: CLR transformation + Wilcoxon test\n")
cat("Total taxa tested:", nrow(results), "\n")
cat("Significant taxa (FDR < 0.05):", nrow(sig_taxa), "\n")

if (nrow(sig_taxa) > 0) {
  cat("Range of log2 fold changes:", 
      round(range(sig_taxa$log2FC), 2), "\n")
  cat("Most significant taxa:\n")
  print(head(sig_taxa[, c("taxon", "log2FC", "padj")], 5))
  
  # Direction of changes
  up_in_N <- sum(sig_taxa$log2FC > 0)
  down_in_N <- sum(sig_taxa$log2FC < 0)
  cat("Taxa increased in N:", up_in_N, "\n")
  cat("Taxa decreased in N:", down_in_N, "\n")
} else {
  cat("No significant differences found.\n")
  cat("Consider:\n")
  cat("- Checking sample sizes\n")
  cat("- Reducing filtering stringency\n")
  cat("- Using less conservative p-value correction\n")
}

cat("\nFiles created:\n")
cat("- differential_analysis_results_CLR.csv (all results)\n")
cat("- significant_taxa_CLR.csv (significant taxa only)\n") 
cat("- volcano_plot_CLR.pdf\n")
cat("- ma_plot_CLR.pdf\n")
if (nrow(sig_taxa) > 0) {
  cat("- boxplot_top_taxa.pdf\n")
}

cat("\n✅ Analysis complete!\n")