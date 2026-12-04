
library(ggplot2)

# Load corrected GO BP results
go <- read.csv(
  "/content/HGPS_GO_BP_Corrected.csv"
)

# Calculate numerical GeneRatio
go$GeneRatioNumeric <- sapply(
  strsplit(go$GeneRatio, "/"),
  function(x) as.numeric(x[1]) / as.numeric(x[2])
)

# Select top 20 terms by adjusted p-value
go_top <- go[order(go$p.adjust), ]
go_top <- head(go_top, 20)

# Create dot plot
p <- ggplot(
  go_top,
  aes(
    x = GeneRatioNumeric,
    y = reorder(Description, GeneRatioNumeric),
    size = Count,
    color = p.adjust
  )
) +
  geom_point() +
  scale_color_gradient(low = "red", high = "blue") +
  labs(
    title = "GO Biological Process Enrichment in HGPS",
    x = "Gene Ratio",
    y = "Biological Process",
    size = "Gene Count",
    color = "Adjusted P-value"
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 8),
    plot.title = element_text(hjust = 0.5)
  )

ggsave(
  "/content/HGPS_GO_BP_DotPlot.png",
  p,
  width = 12,
  height = 9,
  dpi = 300
)

cat("GO BP Dot Plot saved successfully!\n")
