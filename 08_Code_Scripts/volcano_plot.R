
library(ggplot2)

deg <- read.csv(
  "/content/HGPS_vs_WT_DEG_results_Reproduced.csv",
  row.names = 1
)

deg$Status <- "Not Significant"

deg$Status[
  !is.na(deg$padj) &
  deg$padj < 0.05 &
  deg$log2FoldChange > 0
] <- "Upregulated"

deg$Status[
  !is.na(deg$padj) &
  deg$padj < 0.05 &
  deg$log2FoldChange < 0
] <- "Downregulated"

deg$MinusLog10Padj <- -log10(pmax(deg$padj, 1e-300))

p <- ggplot(deg, aes(
  x = log2FoldChange,
  y = MinusLog10Padj,
  color = Status
)) +
  geom_point(alpha = 0.65, size = 1) +
  scale_color_manual(values = c(
    "Upregulated" = "red",
    "Downregulated" = "blue",
    "Not Significant" = "grey"
  )) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(
    title = "Volcano Plot: HGPS vs WT",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-value",
    color = "Expression Status"
  ) +
  theme_minimal()

ggsave(
  "/content/HGPS_Volcano_Plot.png",
  plot = p,
  width = 10,
  height = 7,
  dpi = 300
)

cat("Volcano plot saved successfully!\n")
