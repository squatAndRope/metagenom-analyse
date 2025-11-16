# ===================================================================
# HUMANN FUNKTIONALE ANALYSE - VEREINFACHT
# Nur mit dplyr und ggplot2 (keine zusätzlichen Pakete)
# ===================================================================

library(dplyr)
library(ggplot2)

cat("=== HUMANN FUNKTIONALE ANALYSE (VEREINFACHT) ===\n")

# ===================================================================
# SCHRITT 1: HUMANN DATEN FINDEN UND LADEN
# ===================================================================

find_humann_files <- function(base_dir = ".") {
  cat("Suche HUMAnN Dateien...\n")
  
  # Suche in verschiedenen möglichen Verzeichnissen
  search_dirs <- c("humann", "Humann", "HUMANN", base_dir)
  
  all_files <- list()
  
  for (dir in search_dirs) {
    if (dir.exists(dir)) {
      cat("Durchsuche Verzeichnis:", dir, "\n")
      
      # Suche nach Pathway-Dateien
      pathway_files <- list.files(dir, pattern = ".*path.*\\.tsv$|.*pathway.*\\.tsv$", 
                                  full.names = TRUE, recursive = TRUE)
      
      # Suche nach Gene family Dateien
      gene_files <- list.files(dir, pattern = ".*gene.*\\.tsv$|.*genefam.*\\.tsv$", 
                               full.names = TRUE, recursive = TRUE)
      
      # Suche nach anderen HUMAnN-ähnlichen Dateien
      other_files <- list.files(dir, pattern = "\\.tsv$", 
                                full.names = TRUE, recursive = TRUE)
      
      all_files[[dir]] <- list(
        pathways = pathway_files,
        genes = gene_files,
        other = other_files
      )
      
      cat("  Pathway-Dateien:", length(pathway_files), "\n")
      cat("  Gene-Dateien:", length(gene_files), "\n")
      cat("  Andere TSV-Dateien:", length(other_files), "\n")
    }
  }
  
  return(all_files)
}

# Einfache Funktion zum Laden einer HUMAnN-ähnlichen Datei
load_humann_file <- function(file_path) {
  cat("Lade Datei:", basename(file_path), "\n")
  
  # Versuche die Datei zu laden
  tryCatch({
    # Erste Zeilen prüfen um Format zu verstehen
    preview <- readLines(file_path, n = 5)
    cat("Erste Zeilen der Datei:\n")
    for (line in preview) {
      cat("  ", substr(line, 1, 80), "\n")
    }
    
    # Versuche als Tab-separierte Datei zu laden
    data <- read.table(file_path, sep = "\t", header = TRUE, 
                       row.names = 1, check.names = FALSE, 
                       stringsAsFactors = FALSE, quote = "")
    
    cat("Erfolgreich geladen: ", nrow(data), "Zeilen x", ncol(data), "Spalten\n")
    return(data)
    
  }, error = function(e) {
    cat("Fehler beim Laden:", e$message, "\n")
    return(NULL)
  })
}

# ===================================================================
# SCHRITT 2: SAMPLE GRUPPEN DEFINIEREN (VEREINFACHT)
# ===================================================================

create_sample_groups_simple <- function(sample_names, v_file = "v_samples.txt", n_file = "n_samples.txt") {
  cat("Erstelle Sample-Gruppen...\n")
  
  # Lade V und N Sample Listen
  v_samples <- readLines(v_file)
  n_samples <- readLines(n_file)
  
  cat("V Samples aus Datei:", length(v_samples), "\n")
  cat("N Samples aus Datei:", length(n_samples), "\n")
  cat("Samples in Daten:", length(sample_names), "\n")
  
  # Bereinige Sample-Namen (entferne häufige Suffixe)
  clean_names <- gsub("_Abundance.*|_genefamilies.*|_pathabundance.*|_pathcoverage.*", 
                      "", sample_names)
  
  # Erstelle Metadata DataFrame
  metadata <- data.frame(
    original_name = sample_names,
    clean_name = clean_names,
    group = NA,
    stringsAsFactors = FALSE
  )
  
  # Zuordnung zu Gruppen
  for (i in 1:nrow(metadata)) {
    clean <- metadata$clean_name[i]
    if (clean %in% v_samples) {
      metadata$group[i] <- "V"
    } else if (clean %in% n_samples) {
      metadata$group[i] <- "N"
    }
  }
  
  # Zeige Zuordnung
  v_found <- sum(metadata$group == "V", na.rm = TRUE)
  n_found <- sum(metadata$group == "N", na.rm = TRUE)
  unknown <- sum(is.na(metadata$group))
  
  cat("Gefundene Zuordnungen:\n")
  cat("  V Gruppe:", v_found, "\n")
  cat("  N Gruppe:", n_found, "\n")
  cat("  Unbekannt:", unknown, "\n")
  
  if (v_found == 0 || n_found == 0) {
    cat("\nSample Namen Preview:\n")
    cat("Originale Namen:", paste(sample_names[1:min(5, length(sample_names))], collapse = ", "), "\n")
    cat("Bereinigte Namen:", paste(clean_names[1:min(5, length(clean_names))], collapse = ", "), "\n")
    cat("V Samples:", paste(v_samples[1:min(3, length(v_samples))], collapse = ", "), "\n")
    cat("N Samples:", paste(n_samples[1:min(3, length(n_samples))], collapse = ", "), "\n")
  }
  
  return(metadata)
}

# ===================================================================
# SCHRITT 3: EINFACHE DIFFERENTIELLE ANALYSE
# ===================================================================

simple_differential_analysis <- function(data_matrix, sample_metadata, output_dir = "results/humann_simple") {
  cat("Führe einfache differentielle Analyse durch...\n")
  
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  # Nur Samples mit bekannten Gruppen
  known_samples <- sample_metadata[!is.na(sample_metadata$group), ]
  
  if (nrow(known_samples) == 0) {
    stop("Keine Samples mit bekannten Gruppen gefunden!")
  }
  
  # Daten für bekannte Samples filtern
  data_filtered <- data_matrix[, known_samples$original_name]
  
  # V und N Samples identifizieren
  v_samples <- known_samples$original_name[known_samples$group == "V"]
  n_samples <- known_samples$original_name[known_samples$group == "N"]
  
  cat("Analysiere", nrow(data_filtered), "Features für V:", length(v_samples), "vs N:", length(n_samples), "\n")
  
  # Ergebnisse DataFrame
  results <- data.frame()
  
  # Für jedes Feature (Pathway/Gene family)
  for (i in 1:nrow(data_filtered)) {
    feature_name <- rownames(data_filtered)[i]
    
    # Werte für V und N Gruppen
    v_values <- as.numeric(data_filtered[i, v_samples])
    n_values <- as.numeric(data_filtered[i, n_samples])
    
    # Grundlegende Statistiken
    mean_v <- mean(v_values, na.rm = TRUE)
    mean_n <- mean(n_values, na.rm = TRUE)
    
    # Wilcoxon Test (robust gegen Nicht-Normalverteilung)
    if (sum(!is.na(v_values)) > 0 && sum(!is.na(n_values)) > 0) {
      test_result <- wilcox.test(v_values, n_values)
      pvalue <- test_result$p.value
    } else {
      pvalue <- 1
    }
    
    # Log2 Fold Change
    log2fc <- log2((mean_v + 1e-10) / (mean_n + 1e-10))
    
    # Prevalence (wie viele Samples haben dieses Feature)
    prev_v <- sum(v_values > 0, na.rm = TRUE) / length(v_values)
    prev_n <- sum(n_values > 0, na.rm = TRUE) / length(n_values)
    
    results <- rbind(results, data.frame(
      feature = feature_name,
      mean_V = mean_v,
      mean_N = mean_n,
      log2FC = log2fc,
      pvalue = pvalue,
      prevalence_V = prev_v,
      prevalence_N = prev_n,
      stringsAsFactors = FALSE
    ))
  }
  
  # Multiple Testing Korrektur
  results$padj <- p.adjust(results$pvalue, method = "BH")
  results$significant <- results$padj < 0.05 & abs(results$log2FC) > 0.5
  
  # Sortieren nach Signifikanz
  results <- results[order(results$pvalue), ]
  
  cat("Signifikante Features:", sum(results$significant, na.rm = TRUE), "\n")
  
  # Speichern
  write.csv(results, file.path(output_dir, "differential_results.csv"), row.names = FALSE)
  
  return(results)
}

# ===================================================================
# SCHRITT 4: EINFACHE VISUALISIERUNGEN
# ===================================================================

create_simple_plots <- function(results, output_dir = "results/humann_simple") {
  cat("Erstelle Visualisierungen...\n")
  
  # 1. Volcano Plot
  p1 <- ggplot(results, aes(x = log2FC, y = -log10(pvalue))) +
    geom_point(aes(color = significant), alpha = 0.6) +
    scale_color_manual(values = c("FALSE" = "gray", "TRUE" = "red")) +
    theme_minimal() +
    labs(title = "Volcano Plot: HUMAnN Features V vs N",
         x = "log2 Fold Change", y = "-log10(p-value)") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
    geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "blue")
  
  ggsave(file.path(output_dir, "volcano_plot.png"), p1, width = 8, height = 6, dpi = 300)
  
  # 2. Top signifikante Features
  top_features <- results %>%
    filter(significant == TRUE) %>%
    slice_head(n = 20)
  
  if (nrow(top_features) > 0) {
    p2 <- ggplot(top_features, aes(x = reorder(feature, -log10(pvalue)), y = -log10(pvalue))) +
      geom_bar(stat = "identity", fill = "steelblue") +
      coord_flip() +
      theme_minimal() +
      theme(axis.text.y = element_text(size = 8)) +
      labs(title = "Top 20 Signifikante Features",
           x = "Feature", y = "-log10(p-value)")
    
    ggsave(file.path(output_dir, "top_features.png"), p2, width = 12, height = 8, dpi = 300)
  }
  
  # 3. Effect Size Distribution
  p3 <- ggplot(results, aes(x = log2FC)) +
    geom_histogram(bins = 50, fill = "lightblue", alpha = 0.7) +
    geom_vline(xintercept = 0, color = "red", linetype = "dashed") +
    theme_minimal() +
    labs(title = "Distribution of Effect Sizes",
         x = "log2 Fold Change", y = "Count")
  
  ggsave(file.path(output_dir, "effect_size_distribution.png"), p3, width = 8, height = 6, dpi = 300)
  
  cat("Plots gespeichert in:", output_dir, "\n")
}

# ===================================================================
# HAUPT-ANALYSE FUNKTION (VEREINFACHT)
# ===================================================================

run_simple_humann_analysis <- function(data_file = NULL, 
                                       v_samples_file = "v_samples.txt",
                                       n_samples_file = "n_samples.txt",
                                       output_dir = "results/humann_simple") {
  
  cat("Starte vereinfachte HUMAnN Analyse...\n\n")
  
  # Schritt 1: Datei finden oder laden
  if (is.null(data_file)) {
    # Automatisch nach HUMAnN Dateien suchen
    found_files <- find_humann_files()
    
    # Nehme die erste gefundene Pathway-Datei
    pathway_file <- NULL
    for (dir_files in found_files) {
      if (length(dir_files$pathways) > 0) {
        pathway_file <- dir_files$pathways[1]
        break
      }
    }
    
    if (is.null(pathway_file)) {
      cat("Keine HUMAnN Pathway-Dateien gefunden.\n")
      cat("Suche nach beliebigen TSV-Dateien...\n")
      
      # Versuche mit anderen TSV-Dateien
      for (dir_files in found_files) {
        if (length(dir_files$other) > 0) {
          pathway_file <- dir_files$other[1]
          cat("Verwende Datei:", pathway_file, "\n")
          break
        }
      }
    }
    
    if (is.null(pathway_file)) {
      stop("Keine geeigneten Dateien gefunden! Bitte data_file Parameter angeben.")
    }
    
    data_file <- pathway_file
  }
  
  # Schritt 2: Daten laden
  cat("\nLade HUMAnN Daten...\n")
  humann_data <- load_humann_file(data_file)
  
  if (is.null(humann_data)) {
    stop("Daten konnten nicht geladen werden!")
  }
  
  # Schritt 3: Sample-Gruppen erstellen
  sample_metadata <- create_sample_groups_simple(colnames(humann_data), v_samples_file, n_samples_file)
  
  # Schritt 4: Differentielle Analyse
  results <- simple_differential_analysis(humann_data, sample_metadata, output_dir)
  
  # Schritt 5: Visualisierungen
  create_simple_plots(results, output_dir)
  
  # Schritt 6: Einfacher Report
  generate_simple_report(results, sample_metadata, output_dir)
  
  cat("\n🎉 Vereinfachte HUMAnN Analyse abgeschlossen!\n")
  cat("Ergebnisse in:", output_dir, "\n")
  
  return(list(
    results = results,
    metadata = sample_metadata,
    data_file = data_file
  ))
}

# ===================================================================
# EINFACHER REPORT
# ===================================================================

generate_simple_report <- function(results, sample_metadata, output_dir) {
  report_file <- file.path(output_dir, "simple_humann_report.txt")
  
  sink(report_file)
  
  cat("================================================================\n")
  cat("VEREINFACHTE HUMANN ANALYSE REPORT\n")
  cat("================================================================\n")
  cat("Generiert:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("================================================================\n\n")
  
  # Sample Information
  v_count <- sum(sample_metadata$group == "V", na.rm = TRUE)
  n_count <- sum(sample_metadata$group == "N", na.rm = TRUE)
  
  cat("SAMPLE INFORMATION\n")
  cat("----------------------------------------------------------------\n")
  cat("V Samples:", v_count, "\n")
  cat("N Samples:", n_count, "\n")
  cat("Total verwendete Samples:", v_count + n_count, "\n\n")
  
  # Results Summary
  total_features <- nrow(results)
  significant_features <- sum(results$significant, na.rm = TRUE)
  
  cat("ERGEBNIS ZUSAMMENFASSUNG\n")
  cat("----------------------------------------------------------------\n")
  cat("Analysierte Features:", total_features, "\n")
  cat("Signifikante Features:", significant_features, "(", 
      round(100*significant_features/total_features, 1), "%)\n")
  
  if (significant_features > 0) {
    up_in_v <- sum(results$significant & results$log2FC > 0, na.rm = TRUE)
    up_in_n <- sum(results$significant & results$log2FC < 0, na.rm = TRUE)
    
    cat("Erhöht in V:", up_in_v, "\n")
    cat("Erhöht in N:", up_in_n, "\n\n")
    
    # Top Features
    cat("TOP 10 SIGNIFIKANTE FEATURES\n")
    cat("----------------------------------------------------------------\n")
    top_features <- results[results$significant == TRUE, ][1:min(10, significant_features), ]
    
    for (i in 1:nrow(top_features)) {
      cat(sprintf("%-50s: log2FC=%.2f, p=%.2e\n",
                  substr(top_features$feature[i], 1, 50),
                  top_features$log2FC[i],
                  top_features$pvalue[i]))
    }
  }
  
  cat("\nGENERIERTE DATEIEN\n")
  cat("----------------------------------------------------------------\n")
  output_files <- list.files(output_dir, pattern = "\\.(csv|png|txt)$")
  for (file in output_files) {
    cat("•", file, "\n")
  }
  
  sink()
}

# ===================================================================
# START
# ===================================================================

cat("Vereinfachte HUMAnN Analyse Pipeline geladen!\n")
cat("\nStarte automatische Analyse...\n")

# Automatischer Start
results <- run_simple_humann_analysis()

cat("\n✅ Analyse abgeschlossen!\n")