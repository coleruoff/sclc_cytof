################################################################################
# This script re-clusters the cells from the initial cancer-enriched clusters 
# and plots the new clusters as a UMAP
################################################################################
source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/sclc_cytof_analysis"
plotDirectory <- "figures/analysis_figures/sclc_cytof_analysis"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)

################################################################################
# Read in CyTOF data with cluster assignments
################################################################################
sce <- readRDS(glue("{dataDirectory}/cytof_objects/sclc_all_samples_with_clusters.rds"))

cancer_enriched_clusters <- readRDS(glue("{dataDirectory}/sclc_cancer_enriched_clusters.rds"))
cancer_enriched_clusters <- c(6,7,8)
################################################################################
# Subset to cancer cells in cancer_enriched cluster
################################################################################
cancer_enriched <- sce[,colData(sce)$cluster1 %in% cancer_enriched_clusters]
cancer_enriched <- cancer_enriched[,colData(cancer_enriched)$condition == "cancer"]

################################################################################
# Cluster cells using FlowSOM then run UMAP
################################################################################
markers_to_use <- readRDS(glue("{dataDirectory}/state_markers.rds"))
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


CATALYST::plotDR(cancer_enriched, color_by = "meta8",facet_by = "cluster2")
# Save data with cluster assignments
saveRDS(cancer_enriched, glue("{dataDirectory}/cytof_objects/cancer_enriched_with_clusters.rds"))

################################################################################
# Create UMAP figures
################################################################################
xy <- reducedDim(cancer_enriched, "UMAP")[, 1:2]
colnames(xy) <- c("x", "y")
df <- data.frame(colData(cancer_enriched), xy, check.names = FALSE)

# Generate and save cluster colors
cluster_colors <- c(
  "#E57373",  # muted red
  "#FFB74D",  # muted orange
  "#81C784",  # muted green
  "#BA68C8",  # muted purple
  "#FFF176",  # soft yellow
  "#F48FB1",  # muted pink
  "#A1887F",  # warm tan
  "#64B5F6",  # muted blue
  "#4DB6AC"   # soft teal
)

# saveRDS(cluster_colors, "data/processed_data/sclc_analysis/cluster_colors.rds")

cluster_colors <- readRDS(glue("{dataDirectory}/cluster_colors.rds"))

# Plot UMAP
p1 <- ggplot(df)+
  geom_point(aes(x=x, y=y, color=cluster2),size=.1)+
  xlab("UMAP 1")+
  ylab("UMAP 2")+
  labs(color = "Clusters")+
  # scale_color_manual(name = "Clusters",values=cluster_colors)+
  theme_classic() +
  guides(color = guide_legend(override.aes = list(size=5)))+
  theme(panel.grid.minor = element_blank(), 
        strip.text = element_text(face = "bold", size=8), 
        axis.text = element_text(color = "black", size=8),
        axis.title = element_text(size=8),
        legend.text = element_text(size=6),
        legend.title = element_text(size=8))

################################################################################
# Save figures
################################################################################
pdf(glue("{plotDirectory}/cancer_enriched_cluster.pdf"), width=6,height=5)
print(p1)
dev.off()


df$is_ctc <- ifelse(df$cluster2 %in% c(2,4,5,6,7,8), "CTCs","Non-CTCs")

p2 <- ggplot(df)+
  geom_point(aes(x=x, y=y, color=cluster2,alpha=is_ctc),size=.1)+
  xlab("UMAP 1")+
  ylab("UMAP 2")+
  labs(color = "Clusters")+
  # scale_color_manual(name = "Clusters",values=cluster_colors)+
  scale_alpha_manual(values = c("CTCs" = 1, "Non-CTCs" = 0.05))+
  theme_classic() +
  guides(color = guide_legend(override.aes = list(size=5)))+
  guides(alpha = "none",
         color = guide_legend(
           override.aes = list(size = 2,alpha=1)
         ))+
  theme(panel.grid.minor = element_blank(), 
        strip.text = element_text(face = "bold", size=8), 
        strip.background = element_blank(),
        axis.text = element_text(color = "black", size=6),
        axis.title = element_text(size=6),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        legend.text = element_text(size=6),
        legend.title = element_text(size=8),
        legend.key.width = grid::unit(1, "mm"),
        legend.key.height = grid::unit(3, "mm"))

p2
pdf(glue("{plotDirectory}/cancer_enriched_cluster_opacity.pdf"), width=6,height=5)
print(p2)
dev.off()
