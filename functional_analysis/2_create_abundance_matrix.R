# Laden der benötigten Pakete
if (!requireNamespace("tidyverse", quietly = TRUE)) install.packages("tidyverse")
library(tidyverse)

# Funktion zum Lesen einer MetaPhlAn-Datei
read_mpa_file <- function(filename) {
  data <- read.delim(filename, header=FALSE, sep="\t", 
                   col.names=c("taxon", "count"), 
                   stringsAsFactors=FALSE)
  
  # Extrahiere den Dateinamen ohne Pfad und Erweiterung als Proben-ID
  sample_id <- basename(filename)
  
  # Füge Proben-ID als Spalte hinzu
  data$sample <- sample_id
  
  return(data)
}

# Liste der Dateien einlesen
v_files <- readLines("v_samples.txt")
n_files <- readLines("n_samples.txt")
control_files <- readLines("control_samples.txt")

# Alle Dateien einlesen
all_files <- c(v_files, n_files, control_files)
all_data <- lapply(all_files, read_mpa_file)
combined_data <- bind_rows(all_data)

# Umwandeln in eine breite Matrix (Taxa als Zeilen, Proben als Spalten)
abundance_matrix <- combined_data %>%
  pivot_wider(names_from = sample, values_from = count, values_fill = 0)

# Speichern der Matrix
write.csv(abundance_matrix, "data/abundance_matrix.csv", row.names = FALSE)

# Erstellen einer Metadaten-Datei
metadata <- data.frame(
  sample = basename(all_files),
  condition = case_when(
    grepl("V", basename(all_files)) ~ "V",
    grepl("N", basename(all_files)) ~ "N",
    TRUE ~ "Control"
  )
)

write.csv(metadata, "data/metadata.csv", row.names = FALSE)
