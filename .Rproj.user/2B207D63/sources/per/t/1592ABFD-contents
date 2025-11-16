# create_simple_matrix.R - Complete script to create abundance matrix from MetaPhlAn data
# This script reads MetaPhlAn format files and creates an abundance matrix for differential analysis

cat("=== Starting MetaPhlAn Data Processing ===\n")

# Install and load required packages
if (!requireNamespace("reshape2", quietly = TRUE)) {
    cat("Installing reshape2...\n")
    install.packages("reshape2")
}
library(reshape2)

# =============================================================================
# CONFIGURATION
# =============================================================================

# Define data directory
data_dir <- "filtered_mpa_reports"

# Check if data directory exists
if (!dir.exists(data_dir)) {
    stop("Data directory '", data_dir, "' not found. Please check your data location.")
}

# Create output directory
output_dir <- "results/step_1"
if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
    cat("Created output directory:", output_dir, "\n")
}

# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

# Function to read a MetaPhlAn file with robust error handling
read_mpa_file <- function(filename) {
    cat("Processing:", basename(filename), "\n")
    
    tryCatch({
        # Check if file exists
        if (!file.exists(filename)) {
            warning(paste("File does not exist:", filename))
            return(NULL)
        }
        
        # Check file size
        file_size <- file.info(filename)$size
        if (file_size == 0) {
            warning(paste("File is empty:", filename))
            return(NULL)
        }
        
        # Read first few lines to understand format
        first_lines <- readLines(filename, n = 5)
        
        # Skip comment lines and empty lines
        data_lines <- readLines(filename)
        data_lines <- data_lines[!grepl("^#", data_lines)]  # Remove comment lines
        data_lines <- data_lines[data_lines != ""]          # Remove empty lines
        
        if (length(data_lines) == 0) {
            warning(paste("No data lines found in:", filename))
            return(NULL)
        }
        
        # Write cleaned lines to temporary file for reading
        temp_file <- tempfile()
        writeLines(data_lines, temp_file)
        
        # Try to read as tab-delimited data
        data <- read.delim(temp_file, header = FALSE, sep = "\t", 
                          stringsAsFactors = FALSE, quote = "")
        
        # Clean up temp file
        unlink(temp_file)
        
        # Check if we have at least 2 columns
        if (ncol(data) < 2) {
            warning(paste("File has fewer than 2 columns:", filename))
            return(NULL)
        }
        
        # Use first two columns and assign names
        data <- data[, 1:2]
        colnames(data) <- c("taxon", "count")
        
        # Clean taxon names
        data$taxon <- trimws(as.character(data$taxon))
        
        # Convert count to numeric
        data$count <- as.numeric(data$count)
        
        # Remove rows with invalid data
        data <- data[!is.na(data$taxon) & data$taxon != "" & !is.na(data$count) & data$count >= 0, ]
        
        if (nrow(data) == 0) {
            warning(paste("No valid data found in:", filename))
            return(NULL)
        }
        
        # Create result with sample ID
        sample_id <- basename(filename)
        result <- data.frame(
            taxon = data$taxon,
            sample = rep(sample_id, nrow(data)),
            count = data$count,
            stringsAsFactors = FALSE
        )
        
        cat("  Successfully processed:", nrow(result), "taxa\n")
        return(result)
        
    }, error = function(e) {
        warning(paste("Error reading file:", filename, "-", e$message))
        return(NULL)
    })
}

# =============================================================================
# FILE DISCOVERY AND CLASSIFICATION
# =============================================================================

cat("\n=== File Discovery ===\n")

# Method 1: Use existing sample lists if they exist and update paths
if (file.exists("v_samples.txt") && file.exists("n_samples.txt") && file.exists("control_samples.txt")) {
    cat("Using existing sample lists...\n")
    
    # Read existing lists
    v_files_names <- readLines("v_samples.txt")
    n_files_names <- readLines("n_samples.txt")
    control_files_names <- readLines("control_samples.txt")
    
    # Add correct path if missing
    v_files <- ifelse(dirname(v_files_names) == ".", 
                     file.path(data_dir, v_files_names), 
                     v_files_names)
    n_files <- ifelse(dirname(n_files_names) == ".", 
                     file.path(data_dir, n_files_names), 
                     n_files_names)
    control_files <- ifelse(dirname(control_files_names) == ".", 
                           file.path(data_dir, control_files_names), 
                           control_files_names)
    
} else {
    # Method 2: Auto-discover files
    cat("Auto-discovering files in:", data_dir, "\n")
    
    # Find all potential data files
    all_files <- list.files(data_dir, full.names = TRUE, recursive = FALSE)
    
    if (length(all_files) == 0) {
        stop("No files found in directory: ", data_dir)
    }
    
    cat("Found", length(all_files), "files\n")
    
    # Classify files based on naming patterns
    file_names <- basename(all_files)
    
    # V samples (contains V but not KV)
    v_indices <- grep("[Vv]", file_names)
    v_indices <- v_indices[!grepl("KV|Control|Null", file_names[v_indices], ignore.case = TRUE)]
    v_files <- all_files[v_indices]
    
    # N samples (contains N but not KN or Null)
    n_indices <- grep("[Nn]", file_names)
    n_indices <- n_indices[!grepl("KN|Control|Null", file_names[n_indices], ignore.case = TRUE)]
    n_files <- all_files[n_indices]
    
    # Control samples
    control_indices <- grep("KN|KV|Null|Control|Blank", file_names, ignore.case = TRUE)
    control_files <- all_files[control_indices]
    
    # Save the lists for future use
    writeLines(v_files, "v_samples.txt")
    writeLines(n_files, "n_samples.txt")
    writeLines(control_files, "control_samples.txt")
    cat("Sample lists saved for future use\n")
}

# Display classification results
cat("\n=== Sample Classification ===\n")
cat("V samples:", length(v_files), "\n")
cat("N samples:", length(n_files), "\n")
cat("Control samples:", length(control_files), "\n")

# Check if files exist
missing_v <- !file.exists(v_files)
missing_n <- !file.exists(n_files)
missing_control <- !file.exists(control_files)

if (any(missing_v)) {
    cat("Warning: Missing V files:", sum(missing_v), "\n")
    v_files <- v_files[!missing_v]
}
if (any(missing_n)) {
    cat("Warning: Missing N files:", sum(missing_n), "\n")
    n_files <- n_files[!missing_n]
}
if (any(missing_control)) {
    cat("Warning: Missing control files:", sum(missing_control), "\n")
    control_files <- control_files[!missing_control]
}

cat("Final counts after checking existence:\n")
cat("V samples:", length(v_files), "\n")
cat("N samples:", length(n_files), "\n")
cat("Control samples:", length(control_files), "\n")

# =============================================================================
# DATA PROCESSING
# =============================================================================

cat("\n=== Processing Files ===\n")

# Combine all files
all_files <- c(v_files, n_files, control_files)

if (length(all_files) == 0) {
    stop("No valid files found to process!")
}

# Process each file
all_data <- lapply(all_files, read_mpa_file)

# Remove NULL results (failed files)
all_data <- all_data[!sapply(all_data, is.null)]

cat("Successfully processed:", length(all_data), "out of", length(all_files), "files\n")

if (length(all_data) == 0) {
    stop("No files could be processed successfully! Please check file formats.")
}

# Combine all data into one data frame
cat("Combining data...\n")
combined_data <- do.call(rbind, all_data)

cat("Combined data dimensions:", nrow(combined_data), "rows x", ncol(combined_data), "columns\n")
cat("Unique taxa:", length(unique(combined_data$taxon)), "\n")
cat("Unique samples:", length(unique(combined_data$sample)), "\n")

# =============================================================================
# CREATE ABUNDANCE MATRIX
# =============================================================================

cat("\n=== Creating Abundance Matrix ===\n")

# Convert to wide format using dcast
abundance_matrix <- dcast(combined_data, taxon ~ sample, value.var = "count", fill = 0)

cat("Abundance matrix created:\n")
cat("Dimensions:", nrow(abundance_matrix), "taxa x", (ncol(abundance_matrix)-1), "samples\n")

# =============================================================================
# DATA FILTERING
# =============================================================================

cat("\n=== Filtering Data ===\n")

# Remove eukaryotic taxa
eukaryotic_patterns <- c("Eukaryota", "Fungi", "Metazoa", "Viridiplantae", 
                        "Homo_sapiens", "Human", "Chordata")

euk_indices <- c()
for (pattern in eukaryotic_patterns) {
    matches <- grep(pattern, abundance_matrix$taxon, ignore.case = TRUE)
    euk_indices <- c(euk_indices, matches)
}

if (length(euk_indices) > 0) {
    euk_indices <- unique(euk_indices)
    cat("Removing", length(euk_indices), "eukaryotic taxa\n")
    abundance_matrix <- abundance_matrix[-euk_indices, ]
} else {
    cat("No eukaryotic taxa found to remove\n")
}

# Basic abundance filtering
taxa_matrix <- as.matrix(abundance_matrix[, -1])  # Remove taxon column for calculations
total_reads <- rowSums(taxa_matrix)
prevalence <- rowSums(taxa_matrix > 0)

# Filter criteria
min_total_reads <- 10
min_prevalence <- 2

keep_taxa <- (total_reads >= min_total_reads) & (prevalence >= min_prevalence)

cat("Filtering criteria:\n")
cat("- Minimum total reads:", min_total_reads, "\n")
cat("- Minimum prevalence:", min_prevalence, "samples\n")
cat("Taxa before filtering:", nrow(abundance_matrix), "\n")
cat("Taxa after filtering:", sum(keep_taxa), "\n")

abundance_matrix_filtered <- abundance_matrix[keep_taxa, ]

# =============================================================================
# CREATE METADATA
# =============================================================================

cat("\n=== Creating Metadata ===\n")

sample_names <- colnames(abundance_matrix_filtered)[-1]  # Remove 'taxon' column
metadata <- data.frame(
    sample = sample_names,
    condition = rep("Unknown", length(sample_names)),
    stringsAsFactors = FALSE
)

# Assign conditions based on sample names
for (i in 1:nrow(metadata)) {
    sample_name <- metadata$sample[i]
    
    if (grepl("[Vv]", sample_name) && !grepl("KV|Control|Null", sample_name, ignore.case = TRUE)) {
        metadata$condition[i] <- "V"
    } else if (grepl("[Nn]", sample_name) && !grepl("KN|Control|Null", sample_name, ignore.case = TRUE)) {
        metadata$condition[i] <- "N"
    } else if (grepl("KN|KV|Null|Control|Blank", sample_name, ignore.case = TRUE)) {
        metadata$condition[i] <- "Control"
    }
}

# =============================================================================
# SAVE RESULTS
# =============================================================================

cat("\n=== Saving Results ===\n")

# Save abundance matrix
abundance_file <- file.path(output_dir, "abundance_matrix.csv")
write.csv(abundance_matrix_filtered, abundance_file, row.names = FALSE)
cat("Abundance matrix saved to:", abundance_file, "\n")

# Save metadata
metadata_file <- file.path(output_dir, "metadata.csv")
write.csv(metadata, metadata_file, row.names = FALSE)
cat("Metadata saved to:", metadata_file, "\n")

# =============================================================================
# SUMMARY REPORT
# =============================================================================

cat("\n=== Processing Summary ===\n")
cat("Input files processed:", length(all_data), "/", length(all_files), "\n")
cat("Final abundance matrix:", nrow(abundance_matrix_filtered), "taxa x", ncol(abundance_matrix_filtered)-1, "samples\n")

cat("\nSample distribution:\n")
condition_table <- table(metadata$condition)
print(condition_table)

cat("\nRead depth summary:\n")
read_depths <- colSums(abundance_matrix_filtered[, -1])
cat("Mean reads per sample:", round(mean(read_depths)), "\n")
cat("Median reads per sample:", round(median(read_depths)), "\n")
cat("Range:", range(read_depths), "\n")

cat("\nTaxa abundance summary:\n")
taxa_abundances <- rowSums(abundance_matrix_filtered[, -1])
cat("Mean abundance per taxon:", round(mean(taxa_abundances)), "\n")
cat("Median abundance per taxon:", round(median(taxa_abundances)), "\n")

cat("\n✅ Processing complete! Files ready for differential abundance analysis.\n")
cat("\nNext steps:\n")
cat("1. Run differential analysis: source('simple_differential_analysis.R')\n")
cat("2. Check results in:", output_dir, "\n")

# Return summary for interactive use
if (interactive()) {
    cat("\nReturning data objects for further analysis...\n")
    list(
        abundance_matrix = abundance_matrix_filtered,
        metadata = metadata,
        summary = list(
            total_files = length(all_files),
            processed_files = length(all_data),
            final_taxa = nrow(abundance_matrix_filtered),
            final_samples = ncol(abundance_matrix_filtered) - 1,
            conditions = condition_table
        )
    )
}