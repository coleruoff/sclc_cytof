################################################################################
# This script reads in the CyTOF data and clusters the cells into sub-populations. 
# The cells are initially clustering using the FlowSOM algorithm then merged 
# into consensus clusters. The clusters are then visualized using UMAP.
################################################################################
source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/immune_runs_sclc_only_wo_ido1"
plotDirectory <- "figures/analysis_figures/immune_runs_sclc_only_wo_ido1"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)

################################################################################
# Read in data
################################################################################
dir.create(glue("{dataDirectory}/cytof_objects/"), recursive = T)

sce <- readRDS("data/processed_data/analysis_data/immune_runs_all_samples/cytof_objects/immune_all_samples_object.rds")

dim(sce)
# Reorder factors
colData(sce)$condition <- factor(colData(sce)$condition, levels=c("normal", "cancer"))
sce@metadata$experiment_info$condition <- factor(sce@metadata$experiment_info$condition, levels=c("normal", "cancer"))

# Subset to cells only from SCLC patients
sce <- sce[,colData(sce)$condition == "cancer"]

################################################################################
# Get state markers
################################################################################
cytof_panel <- read.csv("data/cytof_panel_tables/sclc_immune_panel.csv")

state_markers <- cytof_panel %>% 
  filter(marker_class=="state") %>% 
  pull(antigen)

# Remove cleaved Caspase
state_markers <- state_markers[-which(state_markers == "clv-Caspase3")]

################################################################################
# Cluster cells using FlowSOM then run UMAP
################################################################################
markers_to_use <- cleanup_marker_names(state_markers)
markers_to_use <- markers_to_use[markers_to_use %in% rownames(sce)]

markers_to_use <- c("ASCL1", "NEUROD1", "POU2F3", "ECAD", "MUC1", "VIMENTIN", "PYAP1", "KI67", "SSTR2",
                    "DLL3", "PDL1", "CD8A", "CD14", "CD44", "CD38", "CD24", "CD3", "CD4", "CD11B", "CD33", "CD16", "TWIST1","SLFN11")

# cat(markers_to_use,"\n")
# cat(nrow(sce),"\n")
# cat(ncol(sce),"\n")

# Edit return line of function to return SOM
body(cluster)[[23]] <- substitute(return(list("object" = x,"som" = som)))

ret_val <- cluster(sce, features = markers_to_use,
                   xdim = 10, ydim = 10, maxK = 20, seed = 42)
# Unedit function
body(cluster)[[23]] <- substitute(return(x))

som <- ret_val$som
sce <- ret_val$object

sce <- runDR(sce, "UMAP", cells = 5e3, features = markers_to_use)


################################################################################
# Identify optimal number of clusters and assign cells
################################################################################
delta_plot <- sce@metadata$delta_area
delta_plot

CATALYST::plotDR(sce, color_by = "meta8")



pdf("figures/immune_analysis/immune_runs_sclc_only_wo_ido1_cluster1_umap_colored_by_markers.pdf",height=10,width=10)
for(curr_marker in markers_to_use){
  p <- plotDR(sce,color_by = curr_marker, a_pal = hcl.colors(10, "Blue-Red"),scale=T)
  
  plot(p)
  
}
dev.off()

# Add new cluster assignments to colData
colData(sce)$cluster1 <- cluster_ids(sce, "meta10")

# Cluster percentages
colData(sce) %>% 
  as.data.frame() %>% 
  dplyr::count(cluster1) %>% 
  mutate("freq"=(n/ncol(sce))*100) %>% 
  ggplot()+
  geom_col(aes(x=cluster1,y=freq,fill = cluster1))+
  geom_text(aes(x=cluster1,label=n,y=freq+2))+
  scale_fill_manual(values=cluster_colors)+
  labs(x="Cluster",
       y="Proportion (%)")+
  guides(fill="none")+
  theme_classic()


# Save data with cluster assignments
saveRDS(sce, glue("{dataDirectory}/cytof_objects/immune_sclc_samples_wo_ido1_with_clusters.rds"))

################################################################################
# Create UMAP figures
################################################################################
xy <- reducedDim(sce, "UMAP")[, 1:2]
colnames(xy) <- c("x", "y")
df <- data.frame(colData(sce), xy, check.names = FALSE)

# saveRDS(df, "data/processed_data/immune_analysis/all_samples_umap_data.rds")

# Generate and save cluster colors
cluster_colors <- c(
  "#A1887F",  # warm tan
  "#FFB74D",  # muted orange
  "#81C784",  # muted green
  "#BA68C8",  # muted purple
  "#FFF176",  # soft yellow
  "#F48FB1",  # muted pink
  "#E57373",  # muted red
  "#64B5F6",  # muted blue
  "#4DB6AC",  # soft teal
  "#7986CB",  # indigo
  "#90A4AE",  # blue-gray
  "#D4A373",  # muted brown
  "#4DB6AC"
)

# saveRDS(cluster_colors, "data/processed_data/immune_analysis/cluster_colors.rds")

# Plot UMAP
p1 <- ggplot(df)+
  geom_point(aes(x=x, y=y, color=cluster1),size=.4)+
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

ggplot(df)+
  geom_point(aes(x=x, y=y, color=cluster1),size=.4)+
  facet_wrap(~cluster1)+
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


################################################################################
# Save figures
################################################################################
pdf(glue("{plotDirectory}/immune_runs_sclc_wo_ido1_cluster.pdf"), width=12,height=10)
print(p1)
dev.off()

p1

################################################################################
# Plot cluster proportions
################################################################################

plot_df <- colData(sce) %>% 
  as.data.frame() %>% 
  count(cluster1) %>% 
  mutate(freq=(n/sum(n))*100)

p <- ggplot(plot_df)+
  geom_col(aes(x=cluster1,y=freq,fill=cluster1))+
  geom_text(aes(x=cluster1,y=freq+1,label=glue("{n} ({sprintf('%.2f',freq)}%)")),size=2.5)+
  scale_fill_manual(values=cluster_colors)+
  labs(x="Cluster",y="Proportion (%)")+
  guides(fill="none")+
  theme_classic()


pdf(glue("{plotDirectory}/immune_runs_cluster1_proportions.pdf"), width=8,height=5)
print(p)
dev.off()








