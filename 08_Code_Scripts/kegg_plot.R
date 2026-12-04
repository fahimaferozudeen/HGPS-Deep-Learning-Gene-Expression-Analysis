
library(ggplot2)

kegg <- read.csv(
  "/content/HGPS_KEGG_Enrichment_Corrected.csv"
)

kegg$GeneRatioValue <- sapply(
  strsplit(kegg$GeneRatio, "/"),
  function(x) as.numeric(x[1]) / as.numeric(x[2])
)

kegg <- kegg[order(kegg$p.adjust), ]

p <- ggplot(
  kegg,
  aes(
    x = GeneRatioValue,
    y = reorder(Description, GeneRatioValue)
  )
) +
  geom_point(
    aes(size = Count, color = p.adjust)
  ) +
  scale_color_gradient(
    low = "red",
    high = "blue"
  ) +
  theme_bw(base_size = 12) +
  labs(
    title = "KEGG Pathway Enrichment in HGPS",
    x = "Gene Ratio",
    y = "KEGG Pathway",
    color = "Adjusted p-value",
    size = "Gene Count"
  )

ggsave(
  "/content/HGPS_KEGG_DotPlot.png",
  p,
  width = 11,
  height = 7,
  dpi = 300
)

cat("KEGG Dot Plot saved successfully!\n")
