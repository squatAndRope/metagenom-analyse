# Load required packages
if (!requireNamespace("ggplot2", quietly = TRUE)) {
    install.packages("ggplot2")
}
library(ggplot2)

# Read the full results and significant taxa
result <- read.csv("differential_analysis_results_simple.csv")
sig_taxa <- read.csv("significant_taxa_simple.csv")

# Extract phyla correctly
extract_phylum <- function(taxon) {
    if (grepl("\\|p__", taxon)) {
        phylum <- sub(".*\\|p__([^|]+).*", "\\1", taxon)
        return(phylum)
    }
    return(NA)
}

# Add phylum information
result$phylum <- sapply(result$taxon, extract_phylum)
sig_taxa$phylum <- sapply(sig_taxa$taxon, extract_phylum)

# 1. Create Volcano Plot
pdf("volcano_plot.pdf")
p1 <- ggplot(result, aes(x=log2FC, y=-log10(padj))) +
    geom_point(aes(color=padj < 0.05), alpha=0.6) +
    scale_color_manual(values=c("grey", "red"), labels=c("Not Significant", "Significant")) +
    theme_minimal() +
    labs(title="Volcano Plot of Differential Abundance",
         x="log2 Fold Change (V/N)",
         y="-log10(adjusted p-value)",
         color="Significant") +
    theme(legend.position="right")
print(p1)
dev.off()

# 2. Top 10 most changed taxa
top_changes <- sig_taxa[order(abs(sig_taxa$log2FC), decreasing=TRUE),][1:10,]
# Extract species/genus names for better labels
extract_name <- function(taxon) {
    if (grepl("\\|s__", taxon)) {
        return(sub(".*\\|s__([^|]+)$", "\\1", taxon))
    } else {
        return(sub(".*\\|g__([^|]+)$", "\\1", taxon))
    }
}
top_changes$display_name <- sapply(top_changes$taxon, extract_name)

# Create plot for top changes
pdf("top_10_changes.pdf", width=12, height=6)
p2 <- ggplot(top_changes, aes(x=reorder(display_name, log2FC), y=log2FC)) +
    geom_bar(stat="identity", aes(fill=log2FC > 0)) +
    scale_fill_manual(values=c("blue", "red")) +
    coord_flip() +
    theme_minimal() +
    labs(title="Top 10 Taxa with Largest Abundance Changes",
         x="Species/Genus",
         y="log2 Fold Change (V/N)") +
    theme(legend.position="none")
print(p2)
dev.off()

# 3. Phylum-level analysis
phylum_summary <- aggregate(
    cbind(mean_V, mean_N, log2FC) ~ phylum, 
    data=sig_taxa, 
    FUN=mean,
    na.rm=TRUE
)
phylum_counts <- table(sig_taxa$phylum)
phylum_summary$sig_count <- phylum_counts[match(phylum_summary$phylum, names(phylum_counts))]

# Remove NA phylum if present
phylum_summary <- phylum_summary[!is.na(phylum_summary$phylum),]

# Create phylum summary plot
pdf("phylum_summary.pdf", width=10, height=6)
p3 <- ggplot(phylum_summary, aes(x=reorder(phylum, log2FC), y=log2FC)) +
    geom_bar(stat="identity", aes(fill=sig_count)) +
    coord_flip() +
    scale_fill_gradient(low="lightblue", high="darkred") +
    theme_minimal() +
    labs(title="Mean log2 Fold Change by Phylum",
         x="Phylum",
         y="Mean log2 Fold Change (V/N)",
         fill="Number of\nSignificant Taxa")
print(p3)
dev.off()

# Save summary tables
write.csv(top_changes[,c("display_name", "mean_V", "mean_N", "log2FC", "padj")],
          "top_10_changes.csv", row.names=FALSE)
write.csv(phylum_summary, "phylum_summary.csv", row.names=FALSE)

# Print summary statistics
cat("\nSummary of Analysis:\n")
cat("Total taxa analyzed:", nrow(result), "\n")
cat("Significant taxa:", nrow(sig_taxa), "\n")
cat("Number of phyla with significant changes:", length(unique(sig_taxa$phylum[!is.na(sig_taxa$phylum)])), "\n")
cat("\nPhyla with most significant changes:\n")
print(sort(table(sig_taxa$phylum[!is.na(sig_taxa$phylum)]), decreasing=TRUE))

# Additional statistics
cat("\nRange of log2 Fold Changes:\n")
cat("Min:", round(min(sig_taxa$log2FC, na.rm=TRUE), 3), "\n")
cat("Max:", round(max(sig_taxa$log2FC, na.rm=TRUE), 3), "\n")
cat("Median:", round(median(sig_taxa$log2FC, na.rm=TRUE), 3), "\n")

cat("\nMost significant adjusted p-values:\n")
print(head(sort(sig_taxa$padj), 5))
