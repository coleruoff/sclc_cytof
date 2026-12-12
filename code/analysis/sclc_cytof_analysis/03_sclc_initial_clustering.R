################################################################################
# This script reads in the CyTOF data and clusters the cells into sub-populations. 
# The cells are initially clustering using the FlowSOM algorithm then merged 
# into consensus clusters. The clusters are then visualized using UMAP.
################################################################################
source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/sclc_cytof_analysis"
plotDirectory <- "figures/analysis_figures/sclc_cytof_analysis"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)

################################################################################
# Read in data
################################################################################
sce <- readRDS(glue("{dataDirectory}/cytof_objects/sclc_all_samples_object.rds"))

input_samples <- colData(sce)$collection_id %>% unique() %>% as.character()

write.table(input_samples,
            glue("{dataDirectory}/sclc_pipeline_input_samples.txt"),
            quote = F,
            row.names = F)

dim(sce)

# sce <- sce[,!colData(sce)$collection_id %in% c("SC591-1","SC254-5")]

# sce <- readRDS("results/sce_panel1.rds")

# Reorder factors
colData(sce)$condition <- factor(colData(sce)$condition, levels=c("normal", "cancer"))
sce@metadata$experiment_info$condition <- factor(sce@metadata$experiment_info$condition, levels=c("normal", "cancer"))

################################################################################
# Get state markers
################################################################################
state_markers <- readRDS(glue("{dataDirectory}/state_markers.rds"))

################################################################################
# Cluster cells using FlowSOM then run UMAP
################################################################################
markers_to_use <- state_markers[state_markers %in% rownames(sce)]
# markers_to_use <- markers_to_use[-which(markers_to_use %in% c("NeuroD1","ASCL1","POU2F3","p-YAP","SLUG","Twist"))]

# markers_to_use <- c("NeuroD1", "PD-L1", "Twist", "DLL3", "Vimentin", "CD44", "E-Cad", "MUC-1", "p-Rb", "CD24", "POU2F3", "ASCL1")

cat(markers_to_use,"\n")
cat(nrow(sce),"\n")
cat(ncol(sce),"\n")

# # Edit return line of function to return SOM
body(cluster)[[23]] <- substitute(return(list("object" = x,"som" = som)))

# markers_to_use <- cleanup_marker_names(markers_to_use)

rownames(sce)

# debugonce(cluster)
ret_val <- cluster(sce, features = markers_to_use,
                         xdim = 10, ydim = 10, maxK = 20, seed = 42)
# Unedit function
body(cluster)[[23]] <- substitute(return(x))

som <- ret_val$som
sce <- ret_val$object


# sce <- CATALYST::cluster(sce, features = markers_to_use,
#                          xdim = 10, ydim = 10, maxK = 20, seed = 42)


sce <- runDR(sce, "UMAP", cells = 5e3, features = markers_to_use)

# saveRDS(sce, "data/cytof_objects/sclc_all_samples_with_umap.rds")
# 
# sce <- readRDS("data/cytof_objects/sclc_all_samples_with_umap.rds")

################################################################################
# Identify optimal number of clusters and assign cells
################################################################################
delta_plot <- sce@metadata$delta_area

CATALYST::plotDR(sce, color_by = "meta10")

CATALYST::plotDR(sce, color_by = "meta8",facet_by = "experiment_id")

# CATALYST::plotDR(sce, color_by = "experiment_id")

# Add new cluster assignments to colData
colData(sce)$cluster1 <- cluster_ids(sce, "meta8")

# cell_cluster_assignments <- colData(sce) %>% 
#   as.data.frame() %>% 
#   select(cell_id,cluster1)

# write.csv(cell_cluster_assignments, "data/cell_cluster_assignments.csv")
# write.csv(cell_cluster_assignments, "data/cell_cluster_assignments2.csv")

# Save data with cluster assignments
saveRDS(sce, glue("{dataDirectory}/cytof_objects/sclc_all_samples_with_clusters.rds"))

################################################################################
# Create UMAP figures
################################################################################
xy <- reducedDim(sce, "UMAP")[, 1:2]
colnames(xy) <- c("x", "y")
df <- data.frame(colData(sce), xy, check.names = FALSE)

saveRDS(df, glue("{dataDirectory}/all_samples_umap_data.rds"))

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
cluster_colors <- c(
  "1"="#64B5F6",
  "2"="#4DB6AC",
  "3"="#A1887F",
  "4"="#FFF176",
  "5"="#81C784",
  "6"="#E57373",
  "7"="#FFB74D",
  "8"="#F48FB1",
  "9"="#BA68C8"
)

cluster_colors <- c(
  "1"="#76b2e0",
  "2"="#2d2978",
  "3"="#4176af",
  "4"="#ebe93c",
  "5"="#62b160",
  "6"="#ae2327",
  "7"="#ea7a2d",
  "8"="#af316e",
  "9"="#19361a",
  "10"="#BA68C8"
)

 
saveRDS(cluster_colors, glue("{dataDirectory}/cluster_colors.rds"))

# Plot UMAP
p1 <- ggplot(df)+
  geom_point(aes(x=x, y=y, color=cluster1),size=.1)+
  xlab("UMAP 1")+
  ylab("UMAP 2")+
  labs(color = "Clusters")+
  scale_color_manual(name = "Clusters",values=cluster_colors)+
  theme_classic() +
  guides(color = guide_legend(override.aes = list(size=5)))+
  theme(panel.grid.minor = element_blank(), 
        strip.text = element_text(face = "bold", size=8), 
        axis.text = element_text(color = "black", size=12),
        axis.title = element_text(size=12),
        legend.text = element_text(size=10),
        legend.title = element_text(size=12))

p1
# Plot UMAP faceted by condition
facet_names <- c('normal'="Normal",'cancer'="Cancer")
p2 <- ggplot(df)+
  geom_point(aes(x=x, y=y, color=cluster1),size=.1,shape=16,alpha=.65)+
  facet_wrap(~condition,labeller=as_labeller(facet_names))+
  xlab("UMAP 1")+
  ylab("UMAP 2")+
  labs(color = "Clusters")+
  scale_color_manual(name = "Clusters",values=cluster_colors)+
  # scale_fill_manual(name = "Clusters",values=cluster_colors)+
  guides(color = guide_legend(override.aes = list(size=5)))+
  scale_alpha_manual(values = c("cancer_enriched" = 1, "non-cancer_enriched" = 0.05))+
  theme_classic() +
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
################################################################################
# Save figures
################################################################################
pdf(glue("{plotDirectory}sclc_all_samples_cluster.pdf"), width=12,height=10)
print(p1)
dev.off()

pdf_mm(glue("{plotDirectory}/sclc_all_samples_normal_vs_cancer_cluster.pdf"), width=110,height=60)
print(p2)
dev.off()

pdf(glue("{plotDirectory}sclc_all_samples_cluster_delta_plot.pdf"), width=18,height=10)
print(delta_plot)
dev.off()
