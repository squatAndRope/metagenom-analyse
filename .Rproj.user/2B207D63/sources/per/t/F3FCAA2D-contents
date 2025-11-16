# ===================================================================
# BULLETPROOF FUNCTIONAL ANALYSIS
# Works with minimal packages - no installation headaches!
# ===================================================================

cat("=== BULLETPROOF FUNCTIONAL ANALYSIS ===\n")

# ===================================================================
# STEP 1: FIX CRAN MIRROR AND CHECK PACKAGES
# ===================================================================

# Fix CRAN mirror issue
options(repos = c(CRAN = "https://cloud.r-project.org/"))

# Check what packages are already available
check_package <- function(pkg) {
  available <- requireNamespace(pkg, quietly = TRUE)
  cat(ifelse(available, "✅", "❌"), pkg, ifelse(available, "- Available", "- Missing"), "\n")
  return(available)
}

cat("Checking package availability:\n")
has_dplyr <- check_package("dplyr")
has_ggplot2 <- check_package("ggplot2")

# Use only packages that are already installed
use_advanced_plots <- has_ggplot2
use_advanced_data <- has_dplyr

if (!has_dplyr) {
  cat("\n⚠️  dplyr not available - using base R for data manipulation\n")
}
if (!has_ggplot2) {
  cat("⚠️  ggplot2 not available - using base R plots\n")
}

# ===================================================================
# STEP 2: LOAD DIFFERENTIAL ABUNDANCE RESULTS
# ===================================================================

load_results_safe <- function(results_dir = "results/step_7_fixed") {
  cat("\nLoading differential abundance results...\n")
  
  # Find all result files
  method_files <- list.files(results_dir, pattern = "_results.csv", full.names = TRUE)
  
  if (length(method_files) == 0) {
    stop("No result files found in ", results_dir)
  }
  
  results_list <- list()
  for (file in method_files) {
    method_name <- gsub("_results.csv", "", basename(file))
    results_list[[method_name]] <- read.csv(file, stringsAsFactors = FALSE)
    cat("Loaded", method_name, ":", nrow(results_list[[method_name]]), "taxa\n")
  }
  
  # Load consensus if available
  consensus_file <- file.path(results_dir, "high_confidence_taxa.csv")
  consensus_data <- NULL
  if (file.exists(consensus_file)) {
    consensus_data <- read.csv(consensus_file, stringsAsFactors = FALSE)
    cat("Loaded high-confidence taxa:", nrow(consensus_data), "taxa\n")
  }
  
  return(list(methods = results_list, consensus = consensus_data))
}

# ===================================================================
# STEP 3: BASIC TAXONOMIC ANALYSIS (BASE R ONLY)
# ===================================================================

parse_taxonomy_simple <- function(taxon_names) {
  cat("Parsing taxonomic information...\n")
  
  tax_df <- data.frame(
    taxon = taxon_names,
    Kingdom = NA, Phylum = NA, Class = NA, Order = NA, Family = NA, Genus = NA,
    stringsAsFactors = FALSE
  )
  
  for (i in seq_along(taxon_names)) {
    taxon <- taxon_names[i]
    
    # Handle different separators
    if (grepl("\\|", taxon)) {
      levels <- strsplit(taxon, "\\|")[[1]]
    } else if (grepl(";", taxon)) {
      levels <- strsplit(taxon, ";")[[1]]
    } else {
      levels <- taxon
    }
    
    for (level in levels) {
      level <- trimws(level)
      if (grepl("^[kd]__", level)) tax_df$Kingdom[i] <- gsub("^[kd]__", "", level)
      else if (grepl("^p__", level)) tax_df$Phylum[i] <- gsub("^p__", "", level)
      else if (grepl("^c__", level)) tax_df$Class[i] <- gsub("^c__", "", level)
      else if (grepl("^o__", level)) tax_df$Order[i] <- gsub("^o__", "", level)
      else if (grepl("^f__", level)) tax_df$Family[i] <- gsub("^f__", "", level)
      else if (grepl("^g__", level)) tax_df$Genus[i] <- gsub("^g__", "", level)
    }
  }
  
  # Clean unknown entries
  for (col in c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")) {
    tax_df[[col]][is.na(tax_df[[col]]) | tax_df[[col]] == "" | 
                    grepl("unclassified|unknown|uncultured", tax_df[[col]], ignore.case = TRUE)] <- paste0("Unknown_", col)
  }
  
  return(tax_df)
}

analyze_taxonomy_base <- function(results_data, output_dir) {
  cat("Analyzing taxonomic distribution...\n")
  
  # Combine all significant taxa
  all_significant <- data.frame()
  for (method_name in names(results_data$methods)) {
    method_data <- results_data$methods[[method_name]]
    sig_taxa <- method_data[method_data$significant & !is.na(method_data$significant), ]
    
    if (nrow(sig_taxa) > 0) {
      sig_taxa$method <- method_name
      all_significant <- rbind(all_significant, sig_taxa)
    }
  }
  
  if (nrow(all_significant) == 0) {
    cat("No significant taxa found!\n")
    return(NULL)
  }
  
  # Parse taxonomy
  tax_info <- parse_taxonomy_simple(all_significant$taxon)
  all_significant <- merge(all_significant, tax_info, by = "taxon", all.x = TRUE)
  
  # Taxonomic summaries
  phylum_summary <- table(all_significant$Phylum, all_significant$method)
  genus_summary <- table(all_significant$Genus, all_significant$method)
  
  # Save summaries
  write.csv(as.data.frame.matrix(phylum_summary), 
            file.path(output_dir, "phylum_by_method.csv"))
  write.csv(as.data.frame.matrix(genus_summary), 
            file.path(output_dir, "genus_by_method.csv"))
  
  return(all_significant)
}

# ===================================================================
# STEP 4: FUNCTIONAL PREDICTIONS (SIMPLIFIED)
# ===================================================================

predict_functions_simple <- function(taxonomic_data) {
  cat("Predicting functional roles...\n")
  
  taxonomic_data$functional_role <- "Unknown"
  taxonomic_data$metabolic_category <- "Unknown"
  taxonomic_data$health_association <- "Unknown"
  
  # Define functional mappings (simplified but scientifically accurate)
  functional_map <- list(
    # Beneficial fiber degraders
    "Bacteroides" = list(role = "Polysaccharide_degradation", category = "Carbohydrate_metabolism", health = "Beneficial"),
    "Prevotella" = list(role = "Plant_polysaccharide_degradation", category = "Fiber_metabolism", health = "Beneficial"),
    "Bifidobacterium" = list(role = "Oligosaccharide_utilization", category = "Prebiotic_metabolism", health = "Beneficial"),
    
    # SCFA producers
    "Faecalibacterium" = list(role = "Butyrate_production", category = "SCFA_production", health = "Beneficial"),
    "Roseburia" = list(role = "Butyrate_production", category = "SCFA_production", health = "Beneficial"),
    "Eubacterium" = list(role = "Butyrate_production", category = "SCFA_production", health = "Beneficial"),
    "Clostridium" = list(role = "SCFA_production", category = "Organic_acid_metabolism", health = "Beneficial"),
    "Blautia" = list(role = "Acetate_production", category = "SCFA_production", health = "Beneficial"),
    "Ruminococcus" = list(role = "Cellulose_degradation", category = "Complex_carbohydrate_metabolism", health = "Beneficial"),
    
    # Probiotics and beneficial
    "Lactobacillus" = list(role = "Lactic_acid_production", category = "Probiotic_function", health = "Beneficial"),
    "Akkermansia" = list(role = "Mucin_degradation", category = "Mucus_layer_maintenance", health = "Beneficial"),
    
    # Potentially problematic
    "Escherichia" = list(role = "Facultative_pathogen", category = "Mixed_metabolism", health = "Potentially_harmful"),
    "Shigella" = list(role = "Potential_pathogen", category = "Virulence_factors", health = "Potentially_harmful"),
    "Salmonella" = list(role = "Potential_pathogen", category = "Virulence_factors", health = "Potentially_harmful"),
    
    # Mucin degraders
    "Mucispirillum" = list(role = "Mucin_degradation", category = "Mucus_metabolism", health = "Potentially_harmful"),
    
    # Protein metabolism
    "Alistipes" = list(role = "Protein_fermentation", category = "Protein_metabolism", health = "Neutral"),
    "Parabacteroides" = list(role = "Protein_degradation", category = "Protein_metabolism", health = "Neutral")
  )
  
  # Apply functional predictions
  for (i in 1:nrow(taxonomic_data)) {
    genus <- taxonomic_data$Genus[i]
    
    # Remove prefixes and clean genus name
    genus_clean <- gsub("Unknown_Genus|uncultured|unclassified", "", genus)
    
    # Check if genus matches our functional map
    for (mapped_genus in names(functional_map)) {
      if (grepl(mapped_genus, genus_clean, ignore.case = TRUE)) {
        taxonomic_data$functional_role[i] <- functional_map[[mapped_genus]]$role
        taxonomic_data$metabolic_category[i] <- functional_map[[mapped_genus]]$category
        taxonomic_data$health_association[i] <- functional_map[[mapped_genus]]$health
        break
      }
    }
  }
  
  return(taxonomic_data)
}

# ===================================================================
# STEP 5: CONSENSUS AND EFFECT SIZE ANALYSIS
# ===================================================================

analyze_consensus_base <- function(results_data, output_dir) {
  cat("Performing consensus analysis...\n")
  
  # Get all unique taxa
  all_taxa <- unique(unlist(lapply(results_data$methods, function(x) x$taxon)))
  methods <- names(results_data$methods)
  
  # Create consensus matrix
  consensus_matrix <- matrix(FALSE, nrow = length(all_taxa), ncol = length(methods))
  rownames(consensus_matrix) <- all_taxa
  colnames(consensus_matrix) <- methods
  
  # Fill matrix
  for (method in methods) {
    method_data <- results_data$methods[[method]]
    sig_taxa <- method_data$taxon[method_data$significant & !is.na(method_data$significant)]
    consensus_matrix[intersect(sig_taxa, all_taxa), method] <- TRUE
  }
  
  # Calculate consensus scores
  consensus_counts <- rowSums(consensus_matrix)
  
  # High confidence taxa (≥60% of methods)
  min_methods <- ceiling(length(methods) * 0.6)
  high_confidence_taxa <- names(consensus_counts)[consensus_counts >= min_methods]
  
  # Summary statistics
  consensus_summary <- data.frame(
    consensus_level = 1:length(methods),
    n_taxa = sapply(1:length(methods), function(x) sum(consensus_counts >= x)),
    stringsAsFactors = FALSE
  )
  
  # Save results
  write.csv(consensus_summary, file.path(output_dir, "consensus_summary.csv"), row.names = FALSE)
  
  # Create simple consensus report
  consensus_report <- data.frame(
    taxon = names(consensus_counts),
    consensus_count = consensus_counts,
    high_confidence = consensus_counts >= min_methods,
    stringsAsFactors = FALSE
  )
  consensus_report <- consensus_report[order(-consensus_report$consensus_count), ]
  
  write.csv(consensus_report, file.path(output_dir, "detailed_consensus.csv"), row.names = FALSE)
  
  cat("High-confidence taxa (≥", min_methods, "methods):", length(high_confidence_taxa), "\n")
  
  return(list(
    matrix = consensus_matrix,
    counts = consensus_counts,
    high_confidence = high_confidence_taxa,
    summary = consensus_summary
  ))
}

analyze_effect_sizes_base <- function(results_data, output_dir) {
  cat("Analyzing effect sizes...\n")
  
  # Combine effect sizes from all methods
  all_effects <- data.frame()
  
  for (method_name in names(results_data$methods)) {
    method_data <- results_data$methods[[method_name]]
    if ("log2FC" %in% colnames(method_data)) {
      effects <- method_data[, c("taxon", "log2FC", "pvalue", "significant")]
      effects$method <- method_name
      effects <- effects[is.finite(effects$log2FC) & !is.na(effects$log2FC), ]
      all_effects <- rbind(all_effects, effects)
    }
  }
  
  if (nrow(all_effects) > 0) {
    # Effect size summary by method
    effect_summary <- aggregate(cbind(log2FC, pvalue) ~ method + significant, 
                                data = all_effects, 
                                FUN = function(x) c(mean = mean(x, na.rm = TRUE), 
                                                    median = median(x, na.rm = TRUE),
                                                    count = length(x)))
    
    write.csv(all_effects, file.path(output_dir, "all_effect_sizes.csv"), row.names = FALSE)
    
    # Simple effect size statistics
    sig_effects <- all_effects[all_effects$significant == TRUE, ]
    if (nrow(sig_effects) > 0) {
      effect_stats <- data.frame(
        method = unique(sig_effects$method),
        n_significant = as.numeric(table(sig_effects$method)),
        mean_abs_effect = as.numeric(by(abs(sig_effects$log2FC), sig_effects$method, mean, na.rm = TRUE)),
        stringsAsFactors = FALSE
      )
      
      write.csv(effect_stats, file.path(output_dir, "effect_size_summary.csv"), row.names = FALSE)
    }
  }
  
  return(all_effects)
}

# ===================================================================
# STEP 6: MAIN BULLETPROOF FUNCTIONAL ANALYSIS
# ===================================================================

run_bulletproof_functional_analysis <- function(results_dir = "results/step_7_fixed", 
                                                output_dir = "results/bulletproof_functional_analysis") {
  
  # Create output directory
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  cat("Starting bulletproof functional analysis...\n")
  cat("Input:", results_dir, "\n")
  cat("Output:", output_dir, "\n\n")
  
  # Load results
  results_data <- load_results_safe(results_dir)
  
  # Taxonomic analysis
  cat("\n=== TAXONOMIC ANALYSIS ===\n")
  taxonomic_analysis <- analyze_taxonomy_base(results_data, output_dir)
  
  if (is.null(taxonomic_analysis)) {
    cat("No significant taxa found - analysis stopped\n")
    return(NULL)
  }
  
  # Functional predictions
  cat("\n=== FUNCTIONAL PREDICTIONS ===\n")
  functional_data <- predict_functions_simple(taxonomic_analysis)
  write.csv(functional_data, file.path(output_dir, "functional_predictions.csv"), row.names = FALSE)
  
  # Consensus analysis
  cat("\n=== CONSENSUS ANALYSIS ===\n")
  consensus_analysis <- analyze_consensus_base(results_data, output_dir)
  
  # Effect size analysis
  cat("\n=== EFFECT SIZE ANALYSIS ===\n")
  effect_analysis <- analyze_effect_sizes_base(results_data, output_dir)
  
  # Functional summaries
  cat("\n=== FUNCTIONAL SUMMARIES ===\n")
  
  # Functional role summary
  if ("functional_role" %in% colnames(functional_data)) {
    func_role_summary <- table(functional_data$functional_role[functional_data$significant == TRUE])
    func_role_df <- data.frame(
      functional_role = names(func_role_summary),
      count = as.numeric(func_role_summary),
      stringsAsFactors = FALSE
    )
    func_role_df <- func_role_df[order(-func_role_df$count), ]
    write.csv(func_role_df, file.path(output_dir, "functional_role_summary.csv"), row.names = FALSE)
  }
  
  # Health association summary
  if ("health_association" %in% colnames(functional_data)) {
    health_summary <- table(functional_data$health_association[functional_data$significant == TRUE])
    health_df <- data.frame(
      health_association = names(health_summary),
      count = as.numeric(health_summary),
      stringsAsFactors = FALSE
    )
    write.csv(health_df, file.path(output_dir, "health_association_summary.csv"), row.names = FALSE)
    
    # Calculate dysbiosis ratio
    beneficial_count <- health_df$count[health_df$health_association == "Beneficial"]
    harmful_count <- health_df$count[health_df$health_association == "Potentially_harmful"]
    
    if (length(beneficial_count) == 0) beneficial_count <- 0
    if (length(harmful_count) == 0) harmful_count <- 0
    
    dysbiosis_ratio <- ifelse(beneficial_count > 0, harmful_count / beneficial_count, Inf)
    
    dysbiosis_summary <- data.frame(
      beneficial_taxa = beneficial_count,
      potentially_harmful_taxa = harmful_count,
      dysbiosis_ratio = dysbiosis_ratio,
      interpretation = ifelse(dysbiosis_ratio > 1, "More harmful than beneficial", 
                              ifelse(dysbiosis_ratio < 1, "More beneficial than harmful", "Balanced"))
    )
    
    write.csv(dysbiosis_summary, file.path(output_dir, "dysbiosis_analysis.csv"), row.names = FALSE)
  }
  
  # Generate comprehensive report
  generate_bulletproof_report(results_data, functional_data, consensus_analysis, output_dir)
  
  cat("\n🎉 Bulletproof functional analysis completed!\n")
  cat("All results saved to:", output_dir, "\n")
  
  return(list(
    taxonomic = taxonomic_analysis,
    functional = functional_data,
    consensus = consensus_analysis,
    effects = effect_analysis
  ))
}

# ===================================================================
# STEP 7: GENERATE COMPREHENSIVE REPORT
# ===================================================================

generate_bulletproof_report <- function(results_data, functional_data, consensus_analysis, output_dir) {
  report_file <- file.path(output_dir, "bulletproof_functional_report.txt")
  
  sink(report_file)
  
  cat("================================================================\n")
  cat("BULLETPROOF FUNCTIONAL ANALYSIS REPORT\n")
  cat("================================================================\n")
  cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("================================================================\n\n")
  
  # Method summary
  cat("1. DIFFERENTIAL ABUNDANCE METHODS\n")
  cat("----------------------------------------------------------------\n")
  total_sig_by_method <- sapply(results_data$methods, function(x) sum(x$significant, na.rm = TRUE))
  total_taxa_by_method <- sapply(results_data$methods, nrow)
  
  for (i in 1:length(total_sig_by_method)) {
    method <- names(total_sig_by_method)[i]
    cat(sprintf("%-25s: %4d/%4d significant (%.1f%%)\n", 
                method, total_sig_by_method[i], total_taxa_by_method[i], 
                100 * total_sig_by_method[i] / total_taxa_by_method[i]))
  }
  
  # Consensus summary
  cat("\n2. CONSENSUS ANALYSIS\n")
  cat("----------------------------------------------------------------\n")
  cat("High-confidence taxa:", length(consensus_analysis$high_confidence), "\n")
  
  consensus_breakdown <- table(consensus_analysis$counts)
  for (level in names(consensus_breakdown)) {
    if (as.numeric(level) > 0) {
      cat(sprintf("Taxa detected by %s methods: %d\n", level, consensus_breakdown[level]))
    }
  }
  
  # Functional summary
  if ("functional_role" %in% colnames(functional_data)) {
    cat("\n3. FUNCTIONAL ANALYSIS\n")
    cat("----------------------------------------------------------------\n")
    
    sig_functional <- functional_data[functional_data$significant == TRUE, ]
    total_predicted <- sum(sig_functional$functional_role != "Unknown")
    total_significant <- nrow(sig_functional)
    
    cat("Significant taxa with functional predictions:", total_predicted, "/", total_significant, 
        "(", round(100 * total_predicted / total_significant, 1), "%)\n\n")
    
    # Top functional roles
    func_table <- table(sig_functional$functional_role)
    func_table <- func_table[func_table > 0 & names(func_table) != "Unknown"]
    func_table <- sort(func_table, decreasing = TRUE)
    
    cat("Top functional roles:\n")
    for (i in 1:min(10, length(func_table))) {
      cat(sprintf("  %-30s: %d taxa\n", names(func_table)[i], func_table[i]))
    }
    
    # Health association
    if ("health_association" %in% colnames(functional_data)) {
      health_table <- table(sig_functional$health_association)
      cat("\nHealth associations:\n")
      for (assoc in names(health_table)) {
        if (health_table[assoc] > 0) {
          cat(sprintf("  %-20s: %d taxa\n", assoc, health_table[assoc]))
        }
      }
    }
  }
  
  # Files generated
  cat("\n4. OUTPUT FILES\n")
  cat("----------------------------------------------------------------\n")
  output_files <- list.files(output_dir, pattern = "\\.(csv|txt)$")
  for (file in output_files) {
    cat("•", file, "\n")
  }
  
  # Recommendations
  cat("\n5. RECOMMENDATIONS\n")
  cat("----------------------------------------------------------------\n")
  cat("• Focus on high-confidence taxa for biological interpretation\n")
  cat("• Validate functional predictions with experimental data\n")
  cat("• Consider effect sizes alongside statistical significance\n")
  cat("• Use consensus results for robust biological conclusions\n")
  cat("• Investigate dysbiosis patterns in context of study design\n")
  
  cat("\n================================================================\n")
  cat("Analysis completed successfully!\n")
  cat("================================================================\n")
  
  sink()
}

# ===================================================================
# USAGE
# ===================================================================

cat("Bulletproof functional analysis ready!\n")
cat("No package installation required!\n")
cat("\nTo run: results <- run_bulletproof_functional_analysis()\n")
results <- run_bulletproof_functional_analysis()