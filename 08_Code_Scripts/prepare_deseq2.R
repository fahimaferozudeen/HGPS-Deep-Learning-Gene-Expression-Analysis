
library(DESeq2)

# Load filtered gene counts
counts <- read.csv(
  "/content/HGPS_WT_filtered_counts.csv",
  row.names = 1,
  check.names = FALSE
)

# Load sample metadata
metadata <- read.csv(
  "/content/HGPS_sample_metadata.csv",
  row.names = 1
)

# Convert counts into integer matrix
count_matrix <- as.matrix(counts)
storage.mode(count_matrix) <- "integer"

# Arrange metadata in count matrix sample order
metadata <- metadata[colnames(count_matrix), , drop = FALSE]

# Set WT as reference group
metadata$Genotype <- factor(
  metadata$Genotype,
  levels = c("WT", "HGPS")
)

# Verify input
cat("Count matrix dimensions:", dim(count_matrix), "\n")
cat("Metadata dimensions:", dim(metadata), "\n")
cat("\nGenotype distribution:\n")
print(table(metadata$Genotype))
