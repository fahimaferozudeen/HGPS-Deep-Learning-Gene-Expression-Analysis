
# Load DESeq2 results
deg <- read.csv(
  "/content/HGPS_vs_WT_DEG_results_Reproduced.csv",
  row.names = 1
)

# Select significant genes
significant <- deg[
  !is.na(deg$padj) & deg$padj < 0.05,
]

# Identify expression direction
upregulated <- significant[
  significant$log2FoldChange > 0,
]

downregulated <- significant[
  significant$log2FoldChange < 0,
]

# Save separate result files
write.csv(upregulated, "/content/HGPS_Upregulated_DEGs_Reproduced.csv")
write.csv(downregulated, "/content/HGPS_Downregulated_DEGs_Reproduced.csv")

cat("DEG classification completed!\n")
cat("Total significant DEGs:", nrow(significant), "\n")
cat("Upregulated genes:", nrow(upregulated), "\n")
cat("Downregulated genes:", nrow(downregulated), "\n")
