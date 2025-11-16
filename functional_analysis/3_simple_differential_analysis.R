# Fixed Differential Analysis Script
# Robust version that handles constant data

# Versuch DESeq2 zu laden
has_deseq2 <- requireNamespace("DESeq2", quietly = TRUE)

# Daten einlesen
abundance <- read.csv("results/step_1/abundance_matrix.csv")
metadata <- read.csv("results/step_1/metadata.csv")

# Nur die V und N Proben für die Hauptanalyse verwenden
metadata_vn <- metadata[metadata$condition %in% c("V", "N"),]

cat("Loaded data:\n")
cat("Taxa:", nrow(abundance), "\n")
cat("Total samples:", ncol(abundance)-1, "\n")
cat("V samples:", sum(metadata_vn$condition == "V"), "\n")
cat("N samples:", sum(metadata_vn$condition == "N"), "\n")

# Vorbereiten der Count-Matrix
taxon_names <- abundance$taxon
sample_names <- metadata_vn$sample
count_matrix <- abundance[, match(sample_names, colnames(abundance))]
rownames(count_matrix) <- taxon_names

if (has_deseq2) {
  cat("Using DESeq2 analysis...\n")
  library(DESeq2)
  
  # Matrix vorbereiten
  count_matrix <- round(as.matrix(count_matrix))
  
  # DESeq2 Datenset erstellen
  dds <- DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData = metadata_vn,
    design = ~ condition
  )
  
  # Differenzielle Analyse durchführen
  dds <- DESeq(dds)
  res <- results(dds, contrast = c("condition", "N", "V"))
  
  # Ergebnisse speichern
  res_df <- as.data.frame(res)
  res_df$taxon <- rownames(res_df)
  write.csv(res_df, "results/step_3/differential_analysis_results.csv")
  
  # Signifikante Taxa identifizieren (adjusted p-value < 0.05)
  sig_taxa <- res_df[!is.na(res_df$padj) & res_df$padj < 0.05,]
  sig_taxa <- sig_taxa[order(sig_taxa$padj),]
  write.csv(sig_taxa, "results/step_3/significant_taxa.csv")
  
  cat("DESeq2 analysis complete. Found", nrow(sig_taxa), "significant taxa.\n")
  
  # Plot DESeq2 results
  pdf("results/step_3/abundance_comparison.pdf")
  plot(
    log2(res_df$baseMean + 1),
    res_df$log2FoldChange,
    xlab = "log2(Base Mean + 1)",
    ylab = "log2 Fold Change (N/V)",
    main = "Differential Abundance Analysis (DESeq2)",
    pch = 19,
    col = ifelse(!is.na(res_df$padj) & res_df$padj < 0.05, "red", "blue")
  )
  abline(h = 0, lty = 2)
  legend("topright", c("Significant", "Not significant"), col = c("red", "blue"), pch = 19)
  dev.off()
  
} else {
  cat("DESeq2 not available. Using simple statistical tests...\n")
  
  # Einfache robuste Analyse für jedes Taxon
  result <- data.frame(
    taxon = taxon_names,
    mean_V = NA,
    mean_N = NA,
    log2FC = NA,
    pvalue = NA,
    stringsAsFactors = FALSE
  )
  
  # Progress bar
  cat("Analyzing", length(taxon_names), "taxa...\n")
  pb <- txtProgressBar(min = 0, max = length(taxon_names), style = 3)
  
  for (i in 1:length(taxon_names)) {
    setTxtProgressBar(pb, i)
    
    v_samples <- metadata_vn$sample[metadata_vn$condition == "V"]
    n_samples <- metadata_vn$sample[metadata_vn$condition == "N"]
    
    v_counts <- as.numeric(abundance[i, match(v_samples, colnames(abundance))])
    n_counts <- as.numeric(abundance[i, match(n_samples, colnames(abundance))])
    
    # Remove NA values
    v_counts <- v_counts[!is.na(v_counts)]
    n_counts <- n_counts[!is.na(n_counts)]
    
    result$mean_V[i] <- mean(v_counts)
    result$mean_N[i] <- mean(n_counts)
    
    # Log2 Fold Change mit Pseudocount
    result$log2FC[i] <- log2((mean(n_counts) + 1) / (mean(v_counts) + 1))
    
    # Robuster Test mit Fehlerbehandlung
    if (length(v_counts) >= 3 && length(n_counts) >= 3) {
      # Prüfe auf Varianz vor t-test
      var_v <- var(v_counts)
      var_n <- var(n_counts)
      
      if (!is.na(var_v) && !is.na(var_n) && var_v > 0 && var_n > 0) {
        # Beide Gruppen haben Varianz - verwende t-test
        tryCatch({
          test_result <- t.test(v_counts, n_counts)
          result$pvalue[i] <- test_result$p.value
        }, error = function(e) {
          # Fallback auf Wilcoxon bei t-test Fehlern
          tryCatch({
            test_result <- wilcox.test(v_counts, n_counts, exact = FALSE)
            result$pvalue[i] <- test_result$p.value
          }, error = function(e2) {
            result$pvalue[i] <- 1.0  # Setze auf nicht-signifikant
          })
        })
      } else {
        # Keine Varianz - verwende Wilcoxon
        tryCatch({
          test_result <- wilcox.test(v_counts, n_counts, exact = FALSE)
          result$pvalue[i] <- test_result$p.value
        }, error = function(e) {
          result$pvalue[i] <- 1.0  # Setze auf nicht-signifikant
        })
      }
    } else if (length(v_counts) > 0 && length(n_counts) > 0) {
      # Kleine Gruppen - immer Wilcoxon
      tryCatch({
        test_result <- wilcox.test(v_counts, n_counts, exact = FALSE)
        result$pvalue[i] <- test_result$p.value
      }, error = function(e) {
        result$pvalue[i] <- 1.0  # Setze auf nicht-signifikant
      })
    } else {
      result$pvalue[i] <- 1.0  # Keine gültigen Daten
    }
  }
  close(pb)
  
  # Multiple Test-Korrektur
  result$padj <- p.adjust(result$pvalue, method = "BH")
  
  # Speichern der Ergebnisse
  write.csv(result, "results/step_3/differential_analysis_results_simple.csv", row.names = FALSE)
  
  # Signifikante Taxa
  sig_taxa <- result[!is.na(result$padj) & result$padj < 0.05,]
  sig_taxa <- sig_taxa[order(sig_taxa$padj),]
  write.csv(sig_taxa, "results/step_3/significant_taxa_simple.csv", row.names = FALSE)
  
  cat("\nSimple analysis complete. Found", nrow(sig_taxa), "significant taxa.\n")
  
  # Plot simple analysis results
  pdf("results/step_3/abundance_comparison.pdf")
  plot(
    result$mean_N,
    result$mean_V,
    xlab = "Mean Abundance in N",
    ylab = "Mean Abundance in V", 
    main = "Comparison of taxa abundance between N and V",
    pch = 19,
    col = ifelse(!is.na(result$padj) & result$padj < 0.05, "red", "blue"),
    log = "xy"  # Log scale for better visualization
  )
  abline(0, 1, lty = 2)
  legend("topright", c("Significant", "Not significant"), col = c("red", "blue"), pch = 19)
  dev.off()
  
  # Volcano plot
  pdf("results/step_3/volcano_plot.pdf")
  plot(
    result$log2FC,
    -log10(result$pvalue),
    xlab = "log2 Fold Change (N/V)",
    ylab = "-log10(p-value)",
    main = "Volcano Plot",
    pch = 19,
    col = ifelse(!is.na(result$padj) & result$padj < 0.05, "red", "blue")
  )
  abline(h = -log10(0.05), lty = 2, col = "gray")
  abline(v = 0, lty = 2, col = "gray")
  legend("topright", c("Significant", "Not significant"), col = c("red", "blue"), pch = 19)
  dev.off()
}

# Summary
cat("\n=== Analysis Summary ===\n")
if (exists("sig_taxa")) {
  cat("Significant taxa found:", nrow(sig_taxa), "\n")
  if (nrow(sig_taxa) > 0) {
    cat("Top 5 most significant:\n")
    if (has_deseq2) {
      print(sig_taxa[1:min(5, nrow(sig_taxa)), c("taxon", "log2FoldChange", "padj")])
    } else {
      print(sig_taxa[1:min(5, nrow(sig_taxa)), c("taxon", "log2FC", "padj")])
    }
  }
}

cat("\nResults saved to results/ directory\n")
cat("Plots saved as PDF files\n")