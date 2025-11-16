# Debug Package Installation Script
# Let's figure out what's going wrong

cat("=== Installation Debugging ===\n")
cat("R version:", R.version.string, "\n")

# Step 1: Check if basic packages work
cat("\nStep 1: Testing basic package installation...\n")
tryCatch({
  install.packages("dplyr", repos = "https://cran.r-project.org/")
  library(dplyr)
  cat("✅ dplyr installed and loaded successfully\n")
}, error = function(e) {
  cat("❌ dplyr failed:", e$message, "\n")
})

# Step 2: Check BiocManager installation
cat("\nStep 2: Checking BiocManager...\n")
tryCatch({
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos = "https://cran.r-project.org/")
  }
  library(BiocManager)
  cat("✅ BiocManager is available\n")
  cat("BiocManager version:", as.character(packageVersion("BiocManager")), "\n")
}, error = function(e) {
  cat("❌ BiocManager failed:", e$message, "\n")
  return()
})

# Step 3: Check Bioconductor setup
cat("\nStep 3: Setting up Bioconductor...\n")
tryCatch({
  BiocManager::install(ask = FALSE, update = FALSE)
  bioc_version <- BiocManager::version()
  cat("✅ Bioconductor version:", as.character(bioc_version), "\n")
}, error = function(e) {
  cat("❌ Bioconductor setup failed:", e$message, "\n")
})

# Step 4: Try installing DESeq2 with verbose output
cat("\nStep 4: Attempting DESeq2 installation with details...\n")
tryCatch({
  cat("Installing DESeq2...\n")
  BiocManager::install("DESeq2", ask = FALSE, update = FALSE)
  
  # Check if it's actually installed
  if (requireNamespace("DESeq2", quietly = TRUE)) {
    cat("✅ DESeq2 installation successful\n")
    library(DESeq2)
    cat("✅ DESeq2 loads successfully\n")
  } else {
    cat("❌ DESeq2 installation appeared to succeed but package not found\n")
  }
}, error = function(e) {
  cat("❌ DESeq2 installation failed:", e$message, "\n")
})

# Step 5: Try installing ALDEx2 with verbose output
cat("\nStep 5: Attempting ALDEx2 installation with details...\n")
tryCatch({
  cat("Installing ALDEx2...\n")
  BiocManager::install("ALDEx2", ask = FALSE, update = FALSE)
  
  # Check if it's actually installed
  if (requireNamespace("ALDEx2", quietly = TRUE)) {
    cat("✅ ALDEx2 installation successful\n")
    library(ALDEx2)
    cat("✅ ALDEx2 loads successfully\n")
  } else {
    cat("❌ ALDEx2 installation appeared to succeed but package not found\n")
  }
}, error = function(e) {
  cat("❌ ALDEx2 installation failed:", e$message, "\n")
})

# Step 6: Check library paths
cat("\nStep 6: Checking library paths...\n")
lib_paths <- .libPaths()
for (i in 1:length(lib_paths)) {
  cat("Library path", i, ":", lib_paths[i], "\n")
  cat("  Exists:", file.exists(lib_paths[i]), "\n")
  cat("  Writable:", file.access(lib_paths[i], mode = 2) == 0, "\n")
}

# Step 7: List what's actually installed
cat("\nStep 7: Currently installed packages:\n")
installed_pkgs <- installed.packages()
key_packages <- c("BiocManager", "DESeq2", "ALDEx2", "dplyr")

for (pkg in key_packages) {
  if (pkg %in% rownames(installed_pkgs)) {
    cat("✅", pkg, "- installed\n")
  } else {
    cat("❌", pkg, "- NOT installed\n")
  }
}

# Step 8: Alternative installation method
cat("\nStep 8: Trying alternative installation approach...\n")

alternative_install <- function() {
  cat("Trying binary installation...\n")
  
  # Try DESeq2 binary
  tryCatch({
    BiocManager::install("DESeq2", type = "binary", ask = FALSE)
    if (requireNamespace("DESeq2", quietly = TRUE)) {
      cat("✅ DESeq2 binary installation successful\n")
    }
  }, error = function(e) {
    cat("❌ DESeq2 binary installation failed\n")
  })
  
  # Try ALDEx2 binary  
  tryCatch({
    BiocManager::install("ALDEx2", type = "binary", ask = FALSE)
    if (requireNamespace("ALDEx2", quietly = TRUE)) {
      cat("✅ ALDEx2 binary installation successful\n")
    }
  }, error = function(e) {
    cat("❌ ALDEx2 binary installation failed\n")
  })
}

alternative_install()

# Step 9: Final status check
cat("\n=== Final Status ===\n")
final_status <- data.frame(
  Package = c("dplyr", "BiocManager", "DESeq2", "ALDEx2"),
  Available = c(
    requireNamespace("dplyr", quietly = TRUE),
    requireNamespace("BiocManager", quietly = TRUE),
    requireNamespace("DESeq2", quietly = TRUE),
    requireNamespace("ALDEx2", quietly = TRUE)
  )
)

print(final_status)

working_methods <- 3 + sum(final_status$Available[c(3,4)])
cat("\nYou can run", working_methods, "out of 5 analysis methods\n")

if (working_methods >= 3) {
  cat("✅ Sufficient methods available for meaningful comparison!\n")
} else {
  cat("⚠️  Limited methods available, but analysis can still proceed\n")
}

cat("\nRecommendation:\n")
if (sum(final_status$Available[c(3,4)]) == 0) {
  cat("Use the fallback analysis script (methods 1-3 only)\n")
} else {
  cat("Use the adaptive analysis script (will use all available methods)\n")
}