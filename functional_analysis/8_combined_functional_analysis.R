# ===================================================================
# FIXED ADVANCED FUNCTIONAL ANALYSIS - NO DEPENDENCIES
# Standalone version that works without other scripts
# ===================================================================

# Load required packages
library(dplyr)
library(ggplot2)

# ===================================================================
# LOAD RESULTS FUNCTION (COPIED FROM BASIC SCRIPT)
# ===================================================================

load_analysis_results <- function(results_dir = "results/step_7_fixed") {
  cat("Loading differential abundance results...\n")
  
  # Load all method results
  method_files <- list.files(results_dir, pattern = "_results.csv", full.names = TRUE)
  method_names <- gsub("_results.csv", "", basename(method_files))
  
  results_list <- list()
  for (i in seq_along(method_files)) {
    results_list[[method_names[i]]] <- read.csv(method_files[i], stringsAsFactors = FALSE)
    cat("Loaded", method_names[i], ":", nrow(results_list[[method_names[i]]]), "taxa\n")
  }
  
  # Load consensus results
  consensus_file <- file.path(results_dir, "high_confidence_taxa.csv")
  if (file.exists(consensus_file)) {
    consensus_taxa <- read.csv(consensus_file, stringsAsFactors = FALSE)
    cat("Loaded high-confidence taxa:", nrow(consensus_taxa), "taxa\n")
  } else {
    consensus_taxa <- NULL
    cat("No consensus file found\n")
  }
  
  return(list(methods = results_list, consensus = consensus_taxa))
}

# ===================================================================
# TAXONOMY PARSING FUNCTION (COPIED FROM BASIC SCRIPT)
# ===================================================================

parse_taxonomic_levels <- function(taxon_names) {
  cat("Parsing taxonomic information...\n")
  
  # Initialize taxonomic dataframe
  tax_df <- data.frame(
    taxon = taxon_names,
    Kingdom = NA, Phylum = NA, Class = NA, Order = NA, Family = NA, Genus = NA, Species = NA,
    stringsAsFactors = FALSE
  )
  
  # Parse taxonomic strings (assuming format: k__Kingdom|p__Phylum|c__Class|...)
  for (i in seq_along(taxon_names)) {
    taxon <- taxon_names[i]
    
    # Split by | or ; or __
    if (grepl("\\|", taxon)) {
      levels <- strsplit(taxon, "\\|")[[1]]
    } else if (grepl(";", taxon)) {
      levels <- strsplit(taxon, ";")[[1]]
    } else {
      levels <- taxon  # Single level
    }
    
    # Parse each level
    for (level in levels) {
      level <- trimws(level)
      if (grepl("^[kd]__", level)) tax_df$Kingdom[i] <- gsub("^[kd]__", "", level)
      else if (grepl("^p__", level)) tax_df$Phylum[i] <- gsub("^p__", "", level)
      else if (grepl("^c__", level)) tax_df$Class[i] <- gsub("^c__", "", level)
      else if (grepl("^o__", level)) tax_df$Order[i] <- gsub("^o__", "", level)
      else if (grepl("^f__", level)) tax_df$Family[i] <- gsub("^f__", "", level)
      else if (grepl("^g__", level)) tax_df$Genus[i] <- gsub("^g__", "", level)
      else if (grepl("^s__", level)) tax_df$Species[i] <- gsub("^s__", "", level)
    }
  }
  
  # Clean up unknown/unclassified entries
  tax_levels <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
  for (level in tax_levels) {
    tax_df[[level]][is.na(tax_df[[level]]) | tax_df[[level]] == "" | 
                      grepl("unclassified|unknown|uncultured", tax_df[[level]], ignore.case = TRUE)] <- paste0("Unknown_", level)
  }
  
  return(tax_df)
}

# ===================================================================
# ADVANCED FUNCTIONAL PREDICTION
# ===================================================================

predict_functions_from_taxonomy <- function(taxonomic_data, output_dir) {
  cat("Predicting functional potential from taxonomy...\n")
  
  # Enhanced functional database
  functional_db <- data.frame(
    Genus = c("Bacteroides", "Lactobacillus", "Bifidobacterium", "Clostridium", 
              "Escherichia", "Prevotella", "Faecalibacterium", "Akkermansia",
              "Roseburia", "Eubacterium", "Blautia", "Ruminococcus",
              "Alistipes", "Parabacteroides", "Butyricicoccus", "Coprococcus"),
    
    Primary_Function = c("Carbohydrate_degradation", "Lactic_acid_production", 
                         "Oligosaccharide_utilization", "Butyrate_production",
                         "Facultative_anaerobe", "Xylan_degradation", 
                         "Butyrate_production", "Mucin_degradation",
                         "Butyrate_production", "Fiber_fermentation",
                         "Starch_degradation", "Cellulose_degradation",
                         "Protein_fermentation", "Bile_acid_metabolism",
                         "Butyrate_production", "Lactate_utilization"),
    
    KEGG_Pathway = c("ko00520", "ko00620", "ko00051", "ko00650",
                     "ko00620", "ko00500", "ko00650", "ko00511",
                     "ko00650", "ko00500", "ko00500", "ko00500",
                     "ko00280", "ko00120", "ko00650", "ko00620"),
    
    Metabolic_Category = c("Polysaccharide_metabolism", "Organic_acid_metabolism",
                           "Carbohydrate_metabolism", "SCFA_production",
                           "Mixed_metabolism", "Polysaccharide_metabolism",
                           "SCFA_production", "Glycan_metabolism",
                           "SCFA_production", "Fiber_metabolism",
                           "Starch_metabolism", "Cellulose_metabolism",
                           "Protein_metabolism", "Lipid_metabolism",
                           "SCFA_production", "Organic_acid_metabolism"),
    
    Health_Association = c("Beneficial", "Beneficial", "Beneficial", "Beneficial",
                           "Potentially_harmful", "Beneficial", "Beneficial", "Beneficial",
                           "Beneficial", "Beneficial", "Beneficial", "Beneficial",
                           "Neutral", "Neutral", "Beneficial", "Beneficial"),
    
    stringsAsFactors = FALSE
  )
  
  # Match taxonomic data with functional predictions
  taxonomic_data$Genus_clean <- gsub("Unknown_Genus|uncultured|unclassified", NA, taxonomic_data$Genus)
  
  functional_predictions <- merge(taxonomic_data, functional_db, 
                                  by.x = "Genus_clean", by.y = "Genus", 
                                  all.x = TRUE)
  
  # Add confidence scores based on taxonomic resolution
  functional_predictions$prediction_confidence <- "Low"
  functional_predictions$prediction_confidence[!is.na(functional_predictions$Primary_Function)] <- "High"
  functional_predictions$prediction_confidence[is.na(functional_predictions$Genus_clean)] <- "Very_Low"
  
  # Save predictions
  write.csv(functional_predictions, 
            file.path(output_dir, "detailed_functional_predictions.csv"), 
            row.names = FALSE)
  
  return(functional_predictions)
}

# ===================================================================
# PATHWAY ENRICHMENT ANALYSIS
# ===================================================================

perform_pathway_enrichment <- function(functional_predictions, significant_taxa, output_dir) {
  cat("Performing pathway enrichment analysis...\n")
  
  # Filter to significant taxa
  sig_predictions <- functional_predictions[functional_predictions$taxon %in% significant_taxa, ]
  
  if (nrow(sig_predictions) == 0) {
    cat("No functional predictions for significant taxa\n")
    return(NULL)
  }
  
  # Pathway enrichment
  pathway_counts <- sig_predictions %>%
    filter(!is.na(KEGG_Pathway)) %>%
    group_by(KEGG_Pathway, Primary_Function) %>%
    summarise(count = n(), .groups = "drop") %>%
    arrange(desc(count))
  
  # Metabolic category enrichment
  metabolic_counts <- sig_predictions %>%
    filter(!is.na(Metabolic_Category)) %>%
    group_by(Metabolic_Category) %>%
    summarise(count = n(), .groups = "drop") %>%
    arrange(desc(count))
  
  # Health association analysis
  health_counts <- sig_predictions %>%
    filter(!is.na(Health_Association)) %>%
    group_by(Health_Association) %>%
    summarise(count = n(), .groups = "drop")
  
  # Create visualizations
  if (nrow(metabolic_counts) > 0) {
    p1 <- ggplot(metabolic_counts, aes(x = reorder(Metabolic_Category, count), y = count)) +
      geom_bar(stat = "identity", fill = "steelblue") +
      coord_flip() +
      theme_minimal() +
      labs(title = "Metabolic Category Enrichment",
           x = "Metabolic Category", y = "Number of Significant Taxa")
    
    ggsave(file.path(output_dir, "metabolic_enrichment.png"), p1, width = 10, height = 6, dpi = 300)
  }
  
  if (nrow(health_counts) > 0) {
    p2 <- ggplot(health_counts, aes(x = Health_Association, y = count, fill = Health_Association)) +
      geom_bar(stat = "identity") +
      theme_minimal() +
      scale_fill_manual(values = c("Beneficial" = "green", "Potentially_harmful" = "red", "Neutral" = "gray")) +
      labs(title = "Health Association of Significant Taxa",
           x = "Health Association", y = "Number of Taxa")
    
    ggsave(file.path(output_dir, "health_association.png"), p2, width = 8, height = 6, dpi = 300)
  }
  
  # Save enrichment results
  write.csv(pathway_counts, file.path(output_dir, "pathway_enrichment.csv"), row.names = FALSE)
  write.csv(metabolic_counts, file.path(output_dir, "metabolic_enrichment.csv"), row.names = FALSE)
  write.csv(health_counts, file.path(output_dir, "health_association.csv"), row.names = FALSE)
  
  return(list(
    pathways = pathway_counts,
    metabolic = metabolic_counts,
    health = health_counts
  ))
}

# ===================================================================
# ENHANCED DYSBIOSIS ANALYSIS
# ===================================================================

analyze_dysbiosis_advanced <- function(functional_predictions, results_data, output_dir) {
  cat("Analyzing dysbiosis patterns...\n")
  
  # Get effect sizes for all methods
  all_effects <- data.frame()
  for (method_name in names(results_data$methods)) {
    method_data <- results_data$methods[[method_name]]
    if ("log2FC" %in% colnames(method_data)) {
      method_effects <- method_data[, c("taxon", "log2FC", "significant")]
      method_effects$method <- method_name
      all_effects <- rbind(all_effects, method_effects)
    }
  }
  
  if (nrow(all_effects) == 0) {
    cat("No effect size data available\n")
    return(NULL)
  }
  
  # Merge with functional predictions
  effects_with_function <- merge(all_effects, functional_predictions, by = "taxon", all.x = TRUE)
  
  # Calculate dysbiosis summary
  dysbiosis_summary <- effects_with_function %>%
    filter(significant == TRUE & !is.na(Health_Association)) %>%
    group_by(method, Health_Association) %>%
    summarise(
      count = n(),
      mean_log2FC = mean(log2FC, na.rm = TRUE),
      median_log2FC = median(log2FC, na.rm = TRUE),
      .groups = "drop"
    )
  
  # Direction analysis (increased vs decreased)
  direction_analysis <- effects_with_function %>%
    filter(significant == TRUE & !is.na(log2FC) & !is.na(Health_Association)) %>%
    mutate(Direction = ifelse(log2FC > 0, "Increased_in_N", "Increased_in_V")) %>%
    group_by(method, Health_Association, Direction) %>%
    summarise(count = n(), .groups = "drop")
  
  # Create visualizations
  if (nrow(dysbiosis_summary) > 0) {
    p3 <- ggplot(dysbiosis_summary, aes(x = method, y = count, fill = Health_Association)) +
      geom_bar(stat = "identity", position = "dodge") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      scale_fill_manual(values = c("Beneficial" = "green", "Potentially_harmful" = "red", "Neutral" = "gray")) +
      labs(title = "Dysbiosis Analysis: Beneficial vs Potentially Harmful Taxa",
           x = "Method", y = "Number of Significant Taxa")
    
    ggsave(file.path(output_dir, "dysbiosis_analysis.png"), p3, width = 10, height = 6, dpi = 300)
  }
  
  if (nrow(direction_analysis) > 0) {
    p4 <- ggplot(direction_analysis, aes(x = method, y = count, fill = Direction)) +
      geom_bar(stat = "identity", position = "dodge") +
      facet_wrap(~Health_Association) +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      labs(title = "Direction of Change by Health Association",
           x = "Method", y = "Number of Taxa")
    
    ggsave(file.path(output_dir, "direction_analysis.png"), p4, width = 12, height = 6, dpi = 300)
  }
  
  # Save results
  write.csv(dysbiosis_summary, file.path(output_dir, "dysbiosis_summary.csv"), row.names = FALSE)
  write.csv(direction_analysis, file.path(output_dir, "direction_analysis.csv"), row.names = FALSE)
  
  return(list(
    summary = dysbiosis_summary,
    directions = direction_analysis
  ))
}

# ===================================================================
# CORE MICROBIOME ANALYSIS
# ===================================================================

analyze_core_microbiome <- function(results_data, functional_predictions, output_dir) {
  cat("Analyzing core microbiome changes...\n")
  
  # Identify consistently detected taxa across methods
  all_taxa <- unique(unlist(lapply(results_data$methods, function(x) x$taxon)))
  methods <- names(results_data$methods)
  
  # Create detection matrix
  detection_matrix <- matrix(FALSE, nrow = length(all_taxa), ncol = length(methods))
  rownames(detection_matrix) <- all_taxa
  colnames(detection_matrix) <- methods
  
  # Fill detection matrix
  for (method in methods) {
    method_data <- results_data$methods[[method]]
    detected_taxa <- method_data$taxon[method_data$significant & !is.na(method_data$significant)]
    detection_matrix[intersect(detected_taxa, all_taxa), method] <- TRUE
  }
  
  # Calculate detection frequency
  detection_freq <- rowSums(detection_matrix)
  core_threshold <- ceiling(length(methods) * 0.6)  # 60% of methods
  
  core_taxa <- names(detection_freq)[detection_freq >= core_threshold]
  
  cat("Identified", length(core_taxa), "core differentially abundant taxa\n")
  
  # Analyze functional profiles of core taxa
  if (length(core_taxa) > 0) {
    core_functions <- functional_predictions[functional_predictions$taxon %in% core_taxa, ]
    
    if (nrow(core_functions) > 0) {
      # Core functional categories
      core_functional_summary <- core_functions %>%
        filter(!is.na(Metabolic_Category)) %>%
        group_by(Metabolic_Category) %>%
        summarise(count = n(), .groups = "drop") %>%
        arrange(desc(count))
      
      # Visualize core functional profile
      if (nrow(core_functional_summary) > 0) {
        p5 <- ggplot(core_functional_summary, aes(x = reorder(Metabolic_Category, count), y = count)) +
          geom_bar(stat = "identity", fill = "darkgreen") +
          coord_flip() +
          theme_minimal() +
          labs(title = "Functional Profile of Core Differentially Abundant Taxa",
               x = "Metabolic Category", y = "Number of Core Taxa")
        
        ggsave(file.path(output_dir, "core_functional_profile.png"), p5, width = 10, height = 6, dpi = 300)
      }
      
      write.csv(core_functions, file.path(output_dir, "core_taxa_functions.csv"), row.names = FALSE)
      write.csv(core_functional_summary, file.path(output_dir, "core_functional_summary.csv"), row.names = FALSE)
    }
  }
  
  return(list(
    core_taxa = core_taxa,
    detection_matrix = detection_matrix,
    core_functions = if(exists("core_functions")) core_functions else NULL
  ))
}

# ===================================================================
# MAIN FIXED ADVANCED FUNCTIONAL ANALYSIS
# ===================================================================

run_fixed_advanced_functional_analysis <- function(results_dir = "results/step_7_fixed", 
                                                   output_dir = "results/fixed_advanced_functional_analysis") {
  
  # Create output directory
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  cat("Starting fixed advanced functional analysis...\n")
  
  # Load differential abundance results
  results_data <- load_analysis_results(results_dir)
  
  # Get taxonomic information
  all_taxa <- unique(unlist(lapply(results_data$methods, function(x) x$taxon)))
  tax_info <- parse_taxonomic_levels(all_taxa)
  
  # Advanced functional predictions
  cat("\n=== ADVANCED FUNCTIONAL PREDICTIONS ===\n")
  functional_predictions <- predict_functions_from_taxonomy(tax_info, output_dir)
  
  # Get significant taxa from all methods
  all_significant <- unique(unlist(lapply(results_data$methods, function(x) 
    x$taxon[x$significant & !is.na(x$significant)])))
  
  cat("Total significant taxa across all methods:", length(all_significant), "\n")
  
  # Pathway enrichment analysis
  cat("\n=== PATHWAY ENRICHMENT ANALYSIS ===\n")
  pathway_results <- perform_pathway_enrichment(functional_predictions, all_significant, output_dir)
  
  # Dysbiosis analysis
  cat("\n=== DYSBIOSIS ANALYSIS ===\n")
  dysbiosis_results <- analyze_dysbiosis_advanced(functional_predictions, results_data, output_dir)
  
  # Core microbiome analysis
  cat("\n=== CORE MICROBIOME ANALYSIS ===\n")
  core_results <- analyze_core_microbiome(results_data, functional_predictions, output_dir)
  
  # Generate comprehensive report
  generate_fixed_advanced_report(results_data, functional_predictions, output_dir)
  
  cat("\n🎉 Fixed advanced functional analysis completed!\n")
  cat("Results saved to:", output_dir, "\n")
  
  return(list(
    functional_predictions = functional_predictions,
    pathways = pathway_results,
    dysbiosis = dysbiosis_results,
    core_microbiome = core_results
  ))
}

# ===================================================================
# GENERATE REPORT
# ===================================================================

generate_fixed_advanced_report <- function(results_data, functional_predictions, output_dir) {
  report_file <- file.path(output_dir, "fixed_advanced_functional_report.txt")
  
  sink(report_file)
  
  cat("=================================================================\n")
  cat("FIXED ADVANCED MICROBIOME FUNCTIONAL ANALYSIS REPORT\n")
  cat("Generated on:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("=================================================================\n\n")
  
  # Summary statistics
  total_taxa <- nrow(functional_predictions)
  predicted_taxa <- sum(!is.na(functional_predictions$Primary_Function))
  
  cat("FUNCTIONAL PREDICTION SUMMARY\n")
  cat("-----------------------------------------------------------------\n")
  cat("Total taxa analyzed:", total_taxa, "\n")
  cat("Taxa with functional predictions:", predicted_taxa, "(", 
      round(100*predicted_taxa/total_taxa, 1), "%)\n\n")
  
  # Method summary
  cat("METHOD SUMMARY\n")
  cat("-----------------------------------------------------------------\n")
  for (method_name in names(results_data$methods)) {
    method_data <- results_data$methods[[method_name]]
    n_sig <- sum(method_data$significant, na.rm = TRUE)
    n_total <- nrow(method_data)
    cat(sprintf("%-25s: %4d/%4d significant (%.1f%%)\n", 
                method_name, n_sig, n_total, 100*n_sig/n_total))
  }
  
  # Functional categories
  if (predicted_taxa > 0) {
    func_categories <- table(functional_predictions$Metabolic_Category)
    cat("\nFUNCTIONAL CATEGORIES REPRESENTED\n")
    cat("-----------------------------------------------------------------\n")
    for (i in names(func_categories)) {
      if (!is.na(i)) cat(i, ":", func_categories[i], "taxa\n")
    }
  }
  
  cat("\nFILES GENERATED\n")
  cat("-----------------------------------------------------------------\n")
  output_files <- list.files(output_dir, pattern = "\\.(csv|png|txt)$")
  for (file in output_files) {
    cat("•", file, "\n")
  }
  
  cat("\nRECOMMENDATIONS\n")
  cat("-----------------------------------------------------------------\n")
  cat("• Focus on core taxa identified across multiple methods\n")
  cat("• Examine dysbiosis patterns for health implications\n")
  cat("• Validate functional predictions with experimental data\n")
  cat("• Consider effect sizes alongside statistical significance\n")
  cat("• Use pathway enrichment results for mechanism studies\n")
  
  sink()
}

# ===================================================================
# RUN THE ANALYSIS
# ===================================================================

cat("Fixed advanced functional analysis ready!\n")
cat("Running analysis...\n\n")

# Run the analysis automatically
advanced_results <- run_fixed_advanced_functional_analysis()

cat("\n✅ Analysis complete! Check your results!\n")