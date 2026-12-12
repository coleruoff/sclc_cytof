
################################################################################
# This script re-clusters the cells from the initial cancer-enriched clusters 
# and plots the new clusters as a UMAP
################################################################################
# source("code/scripts/cytof_functions.R")

set.seed(42)
################################################################################
# Read in CyTOF data with cluster assignments
################################################################################
sce <- readRDS("data/processed_data/sclc_analysis/cytof_objects/sclc_all_samples_with_clusters.rds")

cancer_enriched_clusters <- readRDS("data/processed_data/sclc_analysis/sclc_cancer_enriched_clusters.rds")

################################################################################
# Subset to cancer cells in cancer_enriched cluster
################################################################################
cancer_enriched <- sce[,colData(sce)$cluster1 %in% cancer_enriched_clusters]

################################################################################
# Cluster cells using FlowSOM then run UMAP
################################################################################
markers_to_use <- readRDS("data/processed_data/sclc_analysis/state_markers.rds")
# markers_to_use <- markers_to_use[-which(markers_to_use %in% c("NeuroD1","ASCL1","POU2F3","p-YAP","SLUG","Twist","p-Rb"))]

# markers_to_use <- cleanup_marker_names(markers_to_use)

cancer_enriched <- CATALYST::cluster(cancer_enriched, features = markers_to_use,
                                     xdim = 10, ydim = 10, maxK = 20, seed = 42)

set.seed(42)
cancer_enriched <- runDR(cancer_enriched, "UMAP", cells = 5e3, features = markers_to_use)

################################################################################
# Identify optimal number of clusters and assign cells
################################################################################
cancer_enriched@metadata$delta_area


# CATALYST::plotDR(cancer_enriched, color_by = "meta8",facet_by = "meta8")
CATALYST::plotDR(cancer_enriched, color_by = "meta8")

colData(cancer_enriched)$cluster2 <- cluster_ids(cancer_enriched, "meta8")

# cancer_enriched <- cancer_enriched[,colData(cancer_enriched)$condition == "normal"]
xy <- reducedDim(cancer_enriched, "UMAP")[, 1:2]
colnames(xy) <- c("x", "y")
df <- data.frame(colData(cancer_enriched), xy, check.names = FALSE)

# Generate and save cluster colors
cluster_colors <- c(
  "1"="#E57373",  # muted red
  "2"="#FFB74D",  # muted orange
  "3"="#81C784",  # muted green
  "4"="#BA68C8",  # muted purple
  "5"="#FFF176",  # soft yellow
  "6"="#F48FB1",  # muted pink
  "7"="#A1887F",  # warm tan
  "8"="#64B5F6"  # muted blue
  # "9"="#4DB6AC"   # soft teal
)


# cluster_colors <- readRDS("data/processed_data/sclc_analysis/cluster_colors.rds")

library(ggplot2)
library(dplyr)
library(ggnewscale)

df$ctc <- ifelse(df$cluster2 %in% c(2, 4, 5, 6, 7, 8), "ctc", "non-ctc")
df$normal_alpha <- ifelse(df$ctc == "non-ctc", "opaque", df$ctc)

p1 <- ggplot() +
  # Cancer cells: default ggplot cluster colors
  geom_point(
    data = subset(df, condition == "cancer"),
    aes(x = x, y = y, color = as.factor(cluster2), alpha = ctc),
    size = 0.1
  ) +
  scale_color_discrete(name = "Clusters", drop = FALSE) +
  scale_alpha_manual(
    values = c("ctc" = 1, "non-ctc" = 0.05, "opaque" = 1)
  ) +
  guides(
    alpha = "none",
    color = guide_legend(override.aes = list(size = 2, alpha = 1))
  ) +
  
  # Start a separate color scale for normal cells
  ggnewscale::new_scale_color() +
  
  # Normal cells: black
  geom_point(
    data = subset(df, condition == "normal"),
    aes(x = x, y = y, color = "Healthy Donor Cells", alpha = normal_alpha),
    size = 0.1
  ) +
  scale_color_manual(
    name = "",
    values = c("Healthy Donor Cells" = "black")
  ) +
  guides(
    color = guide_legend(
      override.aes = list(size = 2, alpha = 1)
    ),
    alpha = "none"
  ) +
  
  xlab("UMAP 1") +
  ylab("UMAP 2") +
  theme_classic() +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold", size = 8),
    strip.background = element_blank(),
    axis.text = element_text(color = "black", size = 6),
    axis.title = element_text(size = 6),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3),
    legend.text = element_text(size = 6),
    legend.title = element_text(size = 8),
    legend.key.width = grid::unit(1, "mm"),
    legend.key.height = grid::unit(3, "mm")
  )

p1


pdf("figures/sclc_analysis/umap_ctc_normal_outline.pdf", width=6, height=5)
print(p1)
dev.off()
 


