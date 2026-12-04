
library(DESeq2)
library(ggplot2)

source("/content/prepare_deseq2.R")

# Create DESeq2 dataset
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = metadata,
  design = ~ Genotype
)

# Variance stabilizing transformation
vsd <- vst(dds, blind = TRUE)

# Perform PCA
pca_data <- plotPCA(
  vsd,
  intgroup = "Genotype",
  returnData = TRUE
)

# Calculate explained variance
percentVar <- round(
  100 * attr(pca_data, "percentVar"),
  2
)

# Create PCA plot
p <- ggplot(
  pca_data,
  aes(PC1, PC2, color = Genotype)
) +
  geom_point(size = 4) +
  labs(
    title = "PCA: HGPS vs WT Fibroblast Samples",
    x = paste0("PC1: ", percentVar[1], "% variance"),
    y = paste0("PC2: ", percentVar[2], "% variance")
  ) +
  theme_minimal()

# Save plot
ggsave(
  "/content/HGPS_PCA_Plot.png",
  plot = p,
  width = 9,
  height = 7,
  dpi = 300
)

cat("PCA analysis completed successfully!\n")
cat("PC1 variance:", percentVar[1], "%\n")
cat("PC2 variance:", percentVar[2], "%\n")
