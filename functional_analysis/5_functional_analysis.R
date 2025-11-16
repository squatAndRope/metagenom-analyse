# Load required packages
if (!requireNamespace("ggplot2", quietly = TRUE)) {
    install.packages("ggplot2")
}
library(ggplot2)

# Read the significant taxa results
sig_taxa <- read.csv("results/step_7/high_confidence_taxa.csv")

# Define functional groups based on taxonomic markers
assign_functional_group <- function(taxon) {
    groups <- c()
    
    # Photosynthetic bacteria
    if (grepl("Cyanobacteria|Chlorobi|Chloroflexi", taxon)) {
        groups <- c(groups, "Photosynthetic")
    }
    
    # Nitrogen cycling
    if (grepl("Nitrosomonas|Nitrobacter|Rhizobium|Bradyrhizobium|Azotobacter", taxon)) {
        groups <- c(groups, "Nitrogen_Cycling")
    }
    
    # Decomposers
    if (grepl("Actinomycetes|Streptomyces|Arthrobacter", taxon)) {
        groups <- c(groups, "Decomposers")
    }
    
    # Pathogens or Symbionts
    if (grepl("pathogen|symbiont|Arsenophonus", taxon)) {
        groups <- c(groups, "Pathogen_Symbiont")
    }
    
    # Soil bacteria
    if (grepl("Bacillus|Pseudomonas|Arthrobacter|Gordonia", taxon)) {
        groups <- c(groups, "Soil_Bacteria")
    }
    
    # Environmental bacteria
    if (grepl("Hymenobacter|Deinococcus", taxon)) {
        groups <- c(groups, "Environmental_Specialists")
    }
    
    # If no specific group assigned, mark as Other
    if (length(groups) == 0) {
        groups <- "Other"
    }
    
    return(paste(unique(groups), collapse="|"))
}

# Add functional groups to the data
sig_taxa$functional_groups <- sapply(sig_taxa$taxon, assign_functional_group)

# Create data frame for each functional group assignment
functional_data <- data.frame(
    taxon = character(),
    functional_group = character(),
    log2FC = numeric(),
    padj = numeric(),
    stringsAsFactors = FALSE
)

for (i in 1:nrow(sig_taxa)) {
    groups <- unlist(strsplit(sig_taxa$functional_groups[i], "\\|"))
    for (group in groups) {
        functional_data <- rbind(functional_data, data.frame(
            taxon = sig_taxa$taxon[i],
            functional_group = group,
            log2FC = sig_taxa$log2FC[i],
            padj = sig_taxa$padj[i],
            stringsAsFactors = FALSE
        ))
    }
}

# Calculate summary statistics
group_summary <- aggregate(log2FC ~ functional_group, data = functional_data, 
                         FUN = function(x) c(count = length(x), mean = mean(x)))
group_summary <- data.frame(
    functional_group = group_summary$functional_group,
    count = group_summary$log2FC[,1],
    mean_log2FC = group_summary$log2FC[,2]
)

# Create visualization of functional groups
pdf("results/step_7/functional_groups_summary.pdf", width=10, height=6)
p1 <- ggplot(group_summary, aes(x=reorder(functional_group, -count), y=count)) +
    geom_bar(stat="identity", aes(fill=mean_log2FC)) +
    scale_fill_gradient2(low="blue", high="red", mid="white", midpoint=0) +
    coord_flip() +
    theme_minimal() +
    labs(title="Distribution of Functional Groups Among Significant Taxa",
         x="Functional Group",
         y="Number of Taxa",
         fill="Mean log2FC")
print(p1)
dev.off()

# Create functional profile heatmap for top 20 taxa
top_20_taxa <- sig_taxa[order(sig_taxa$padj)[1:min(20, nrow(sig_taxa))],]
top_20_taxa$short_name <- sapply(top_20_taxa$taxon, function(x) {
    if (grepl("s__", x)) {
        sub(".*s__([^|]+)$", "\\1", x)
    } else {
        sub(".*g__([^|]+)$", "\\1", x)
    }
})

# Create heatmap data
heatmap_data <- data.frame()
for (i in 1:nrow(top_20_taxa)) {
    groups <- unlist(strsplit(top_20_taxa$functional_groups[i], "\\|"))
    for (group in unique(functional_data$functional_group)) {
        heatmap_data <- rbind(heatmap_data, data.frame(
            Taxon = top_20_taxa$short_name[i],
            Function = group,
            Present = as.numeric(group %in% groups),
            log2FC = top_20_taxa$log2FC[i]
        ))
    }
}

# Plot functional profile heatmap
pdf("results/step_7/functional_profile_heatmap.pdf", width=12, height=8)
p2 <- ggplot(heatmap_data, aes(x=Function, y=Taxon)) +
    geom_tile(aes(fill=log2FC * Present), color="white") +
    scale_fill_gradient2(low="blue", high="red", mid="white", midpoint=0) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title="Functional Profile of Top 20 Significant Taxa",
         x="Functional Group",
         y="Taxon",
         fill="log2FC\n(when present)")
print(p2)
dev.off()

# Save summary statistics
write.csv(group_summary, "results/step_7/functional_groups_summary.csv", row.names=FALSE)

# Print summary
cat("\nFunctional Group Analysis Summary:\n")
cat("Number of functional groups identified:", nrow(group_summary), "\n\n")
cat("Distribution of taxa across functional groups:\n")
print(group_summary[order(-group_summary$count),])

# Calculate enrichment of functional groups in up/down regulated taxa
cat("\nFunctional group tendencies:\n")
for(group in unique(functional_data$functional_group)) {
    group_taxa <- functional_data[functional_data$functional_group == group,]
    up_reg <- sum(group_taxa$log2FC > 0)
    down_reg <- sum(group_taxa$log2FC < 0)
    cat(sprintf("%s: %d up-regulated, %d down-regulated\n", 
                group, up_reg, down_reg))
}
