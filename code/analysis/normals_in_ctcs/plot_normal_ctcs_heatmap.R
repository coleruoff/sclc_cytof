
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



################################################################################
# Create cluster x protein heatmap
################################################################################
markers_to_use <- c("ASCL1", "NeuroD1", "POU2F3", "DLL3", "Alcam", "E-Cad", "EpCAM", "MUC-1", "Vimentin", "Twist", "SLUG", "PD-L1", "p-YAP", "CD44", "CD24")


# markers_to_use <- cleanup_marker_names(markers_to_use)
scaled_heatmap <- create_expression_heatmap(cancer_enriched, "cluster2", markers_to_use)

rownames(scaled_heatmap) <- paste0("s",rownames(scaled_heatmap))

col_fun = colorRamp2(c(-3, -1, 0, 1, 3), 
                     c("#313695",  # deep blue
                       "#74add1",  # light blue
                       "#f7f7f7",  # white (center, 0)
                       "#f46d43",  # light red
                       "#a50026"))

ht <- Heatmap(t(scaled_heatmap),column_names_rot = 0,col = col_fun,
              cluster_columns = F, cluster_rows=F, column_title = "",column_names_centered = T,
              row_names_gp = gpar(fontsize = 6),column_names_gp = gpar(fontsize = 6),
              rect_gp = grid::gpar(
                col = "black",
                lwd = 0.1),
              heatmap_legend_param = list(border = FALSE,
                                          title = "   Scaled\nExpression",      
                                          title_gp = gpar(fontsize = 6), 
                                          labels_gp = gpar(fontsize = 6),
                                          legend_height = unit(1, "cm"),
                                          grid_width = unit(.3,"cm")))

ht

################################################################################
# Save figure
################################################################################
pdf_mm("figures/sclc_analysis/cancer_enriched_with_normals_cluster_expression_heatmap.pdf", width=80,height=80)
print(ht)
dev.off()
