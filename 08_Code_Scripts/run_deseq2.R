
library(DESeq2)

source("/content/prepare_deseq2.R")

# Create DESeq2 dataset
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = metadata,
  design = ~ Genotype
)

# Run differential expression analysis
dds <- DESeq(dds)

# Extract HGPS vs WT results
res <- results(
  dds,
  contrast = c("Genotype", "HGPS", "WT")
)

# Convert results into data frame
deg_results <- as.data.frame(res)

# Save results
write.csv(
  deg_results,
  "/content/HGPS_vs_WT_DEG_results_Reproduced.csv"
)

cat("\nDESeq2 analysis completed successfully!\n")
cat("Total genes analysed:", nrow(deg_results), "\n")
cat("Significant DEGs (adjusted p-value < 0.05):",
    sum(deg_results$padj < 0.05, na.rm = TRUE), "\n")
