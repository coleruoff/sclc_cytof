################################################################################
# This script reads in data with updated clusters and then plots a heatmap 
# consisting of proteins as rows and cell clusters as columns. Each cell in the
# heatmap represents the scaled expression of that protein in the respective cluster
################################################################################
source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/sclc_cytof_analysis"
plotDirectory <- "figures/analysis_figures/sclc_cytof_analysis"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)

################################################################################
# Read in data
################################################################################
cancer_enriched <- readRDS(glue("{dataDirectory}/cytof_objects/cancer_enriched_with_clusters.rds"))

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
pdf_mm(glue("{plotDirectory}/cancer_enriched_cluster_expression_heatmap.pdf"), width=80, height=80)
print(ht)
dev.off()

