
library(ggplot2)

# GO Molecular Function
mf <- read.csv("/content/HGPS_GO_MF_Corrected.csv")

p1 <- ggplot(
  head(mf[order(mf$p.adjust), ], 15),
  aes(x = GeneRatio, y = reorder(Description, GeneRatio))
) +
  geom_point(aes(size = Count, color = p.adjust)) +
  theme_bw() +
  labs(
    title = "GO Molecular Function Enrichment",
    x = "Gene Ratio",
    y = "Molecular Function",
    color = "Adjusted p-value"
  )

ggsave("/content/HGPS_GO_MF_DotPlot.png", p1,
       width = 10, height = 7, dpi = 300)


# GO Cellular Component
cc <- read.csv("/content/HGPS_GO_CC_Corrected.csv")

p2 <- ggplot(
  head(cc[order(cc$p.adjust), ], 15),
  aes(x = GeneRatio, y = reorder(Description, GeneRatio))
) +
  geom_point(aes(size = Count, color = p.adjust)) +
  theme_bw() +
  labs(
    title = "GO Cellular Component Enrichment",
    x = "Gene Ratio",
    y = "Cellular Component",
    color = "Adjusted p-value"
  )

ggsave("/content/HGPS_GO_CC_DotPlot.png", p2,
       width = 10, height = 7, dpi = 300)

cat("GO MF and CC Dot Plots saved successfully!\n")
