
library(clusterProfiler)
library(org.Hs.eg.db)

# Load DESeq2 results with gene symbols as row names
deg <- read.csv(
  "/content/HGPS_vs_WT_DEG_results_Reproduced.csv",
  row.names = 1
)

# Extract gene symbols
gene_symbols <- rownames(deg)

# Significant DEGs
sig_genes <- gene_symbols[
  !is.na(deg$padj) & deg$padj < 0.05
]

# Background genes
background_genes <- gene_symbols[
  !is.na(deg$padj)
]

# Convert SYMBOL to ENTREZID
sig_map <- bitr(
  sig_genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

bg_map <- bitr(
  background_genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

cat("Significant genes mapped:", nrow(sig_map), "\n")
cat("Background genes mapped:", nrow(bg_map), "\n")

# KEGG enrichment
kegg_result <- enrichKEGG(
  gene = unique(sig_map$ENTREZID),
  universe = unique(bg_map$ENTREZID),
  organism = "hsa",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05
)

# Save results
kegg_df <- as.data.frame(kegg_result)

write.csv(
  kegg_df,
  "/content/HGPS_KEGG_Enrichment_Corrected.csv",
  row.names = FALSE
)

cat("Significant KEGG pathways:", nrow(kegg_df), "\n")
cat("KEGG enrichment analysis completed!\n")
