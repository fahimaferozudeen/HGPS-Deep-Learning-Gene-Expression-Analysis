
library(clusterProfiler)
library(org.Hs.eg.db)

deg <- read.csv(
  "/content/HGPS_vs_WT_DEG_results_Reproduced.csv",
  row.names = 1
)

# Significant genes
sig_genes <- rownames(
  deg[!is.na(deg$padj) & deg$padj < 0.05, ]
)

# All genes tested by DESeq2
all_genes <- rownames(deg)

# Map significant genes
sig_map <- bitr(
  sig_genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# Map all tested genes to create background universe
bg_map <- bitr(
  all_genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

gene_ids <- unique(sig_map$ENTREZID)
universe_ids <- unique(bg_map$ENTREZID)

# Run BP, MF and CC enrichment
for (ontology in c("BP", "MF", "CC")) {

  go_result <- enrichGO(
    gene = gene_ids,
    universe = universe_ids,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = ontology,
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.05,
    readable = TRUE
  )

  result_df <- as.data.frame(go_result)

  output_file <- paste0(
    "/content/HGPS_GO_",
    ontology,
    "_Corrected.csv"
  )

  write.csv(result_df, output_file, row.names = FALSE)

  cat(ontology, "significant terms:", nrow(result_df), "\n")
}

cat("Corrected GO enrichment completed!\n")
cat("Mapped significant genes:", length(gene_ids), "\n")
cat("Mapped background genes:", length(universe_ids), "\n")
