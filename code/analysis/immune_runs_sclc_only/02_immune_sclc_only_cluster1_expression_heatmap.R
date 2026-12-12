source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/immune_runs_sclc_only"
plotDirectory <- "figures/analysis_figures/immune_runs_sclc_only"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)

################################################################################
cytof_panel <- read.csv("data/cytof_panel_tables/sclc_immune_panel.csv")

state_markers <- cytof_panel %>% 
  filter(marker_class=="state") %>% 
  pull(antigen)

markers_to_use <- c("ASCL1", "NeuroD1", "POU2F3", "SSTR2","MUC-1","DLL3","CD24","CD38","Vimentin",
                    "CD3","CD4","CD8a","CD33","CD14", "CD11b", "CD16", "CD44", "HLA-DR","TIGIT","IDO1","CD56")

markers_to_use <- c("ASCL1", "NeuroD1", "POU2F3", "SSTR2","MUC-1","DLL3","CD24","CD38","Vimentin","p-YAP1","SLFN11","CD16",
                    "CD3","CD4","CD8a","CD33","CD14", "CD11b", "CD44", "HLA-DR","TIGIT","IDO1","CD56")

markers_to_use <- cleanup_marker_names(markers_to_use)

markers_to_use <- markers_to_use[markers_to_use %in% rownames(sce)]

#######################################################################################################################################

scaled_heatmap <- create_expression_heatmap(sce[,colData(sce)$condition=="cancer"], "cluster1", markers_to_use, scale = T)

col_fun = colorRamp2(c(-3, -1, 0, 1, 3), 
                     c("#313695",  # deep blue
                       "#74add1",  # light blue
                       "#f7f7f7",  # white (center, 0)
                       "#f46d43",  # light red
                       "#a50026"))

mat <- t(scaled_heatmap)

tf_markers <- cleanup_marker_names(c("NeuroD1","ASCL1", "MUC-1", "POU2F3", "DLL3", "SSTR2","Twist-1","p-YAP1","Vimentin","EpCAM","CD24","CD38","SLFN11"))

immune_markers <- cleanup_marker_names(c("CD3","CD4","CD8a","CD33","CD14", "CD11b", "CD16", "CD44", "HLA-DR","TIGIT","IDO1","CD56"))

markers <- intersect(c(tf_markers, immune_markers), rownames(mat))

ht <- Heatmap(mat,column_names_rot = 0,#col = col_fun,
              cluster_columns = F, cluster_rows=F, column_title = "",column_names_centered = T,
              row_names_gp = gpar(fontsize = 10),column_names_gp = gpar(fontsize = 10),
              row_split    = factor(c(rep("SCLC", length(intersect(tf_markers,     markers))),
                                      rep("Immune",  length(intersect(immune_markers,  markers)))),
                                    levels = c("SCLC","Immune")),
              cell_fun = function(j, i, x, y, w, h, fill)
                grid.text(sprintf("%.1f", mat[i, j]), x, y,
                          gp = gpar(fontsize = 8)),
              heatmap_legend_param = list(
                title = "   Scaled\nExpression",      
                title_gp = gpar(fontsize = 8), 
                labels_gp = gpar(fontsize = 6),
                legend_height = unit(3, "cm"),
                grid_width = unit(.5,"cm")))

ht

pdf(glue("{plotDirectory}/immune_runs_sclc_cluster1_expression_heatmap.pdf"), width=10,height=6)
print(ht)
dev.off()

