library(ggbeeswarm)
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

cancer_enriched <- runDR(cancer_enriched, "UMAP", cells = 5e3, features = markers_to_use)

################################################################################
# Identify optimal number of clusters and assign cells
################################################################################
cancer_enriched@metadata$delta_area

# CATALYST::plotDR(cancer_enriched, color_by = "meta8",facet_by = "meta8")
CATALYST::plotDR(cancer_enriched, color_by = "meta8")

colData(cancer_enriched)$cluster2 <- cluster_ids(cancer_enriched, "meta8")

ctcs <- cancer_enriched[,colData(cancer_enriched)$cluster2 %in% c(2,4,5,6,7,8)]

plot_data <- colData(ctcs) %>% 
  as.data.frame() %>% 
  dplyr::count(collection_id,condition)

stat.test <- plot_data %>% 
  wilcox_test(n~condition) %>% 
  add_significance() %>% 
  add_xy_position()



p1 <- ggplot(plot_data,aes(x=condition,y=n))+
  geom_quasirandom(size=.1)+
  stat_boxplot(geom = "errorbar",width = 0.3,color="dodgerblue4",linewidth=.2) +
  
  stat_summary(
    fun = median, 
    geom = "crossbar", 
    width = 0.3,
    linewidth=.2,
    color = "firebrick2"
  )+
  
  stat_summary(
    fun = mean, 
    geom = "crossbar", 
    width = 0.3,
    linewidth=.2,
    color = "dodgerblue"
  )+
  
  stat_pvalue_manual(stat.test,tip.length = 0)+
  labs(y="CTC Count",
       x="")+
  scale_x_discrete(labels = c("normal" = "Healthy Donors", 
                              "cancer" = "SCLC Patients"))+
  theme_classic()+
  theme(axis.title = element_text(size=8),
        axis.text = element_text(size=6))

p1

pdf_mm("figures/sclc_analysis/ctc_condition_jitter_plot.pdf",height=50,width=50)
print(p1)
dev.off()

tiff("figures/sclc_analysis/ctc_condition_jitter_plot.tiff",height=50,width=50,units = "mm",res = 600)
print(p1)
dev.off()

png("figures/sclc_analysis/ctc_condition_jitter_plot.png",height=50,width=50,units = "mm",res = 600)
print(p1)
dev.off()



plot_data %>% 
  dplyr::count(condition,n) %>% 
  ggplot()+
  geom_col(aes(x=n,y=nn))
