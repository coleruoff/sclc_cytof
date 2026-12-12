################################################################################
# This script creates a heatmap displaying the scaled expression for each 
# protein in each of the 4 subtypes detected
################################################################################
source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/sclc_cytof_analysis"
plotDirectory <- "figures/analysis_figures/sclc_cytof_analysis"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)

################################################################################
# Read in data
################################################################################
ctcs <- readRDS(glue("{dataDirectory}/cytof_objects/ctcs_with_subtype.rds"))

################################################################################
# Create protein x subtype heatmap 
################################################################################
markers_to_use <- c("ASCL1", "NeuroD1", "POU2F3", "DLL3", "Alcam", "E-Cad", "EpCAM", "MUC-1", "Vimentin", "Twist", "SLUG", "PD-L1", "p-YAP", "CD44", "CD24")

# markers_to_use <- cleanup_marker_names(markers_to_use)

scaled_heatmap <- create_expression_heatmap(ctcs, "subtype", markers_to_use,"", scale = T)



colnames(scaled_heatmap)[which(scaled_heatmap[1,]==max(scaled_heatmap[1,]))]

col_fun = colorRamp2(c(-3, -1, 0, 1, 3), 
                     c("#313695",  # deep blue
                       "#74add1",  # light blue
                       "#f7f7f7",  # white (center, 0)
                       "#f46d43",  # light red
                       "#a50026"))

ht <- Heatmap(t(scaled_heatmap),column_names_rot = 0,col = col_fun,
              cluster_columns = F, cluster_rows=F, column_title = "",column_names_centered = T,
              row_names_gp = gpar(fontsize = 6),
              column_names_gp = gpar(fontsize = 8),
              rect_gp = grid::gpar(
                col = "black",
                lwd = 0.1),
              heatmap_legend_param = list(border=F,
                title = "   Scaled\nExpression",      
                title_gp = gpar(fontsize = 5), 
                labels_gp = gpar(fontsize = 4),
                legend_height = unit(1, "cm"),
                grid_width = unit(.3,"cm")))

# write.csv(x = scaled_heatmap,"temp/preprint_subtype_heatmap.csv")
ht
################################################################################
# Save figure
################################################################################
pdf_mm(glue("{plotDirectory}/ctcs_subtype_expression_heatmap.pdf"), width=75,height=70)
print(ht)
dev.off()




# 
# plot_df <- scaled_heatmap %>% 
#   as.data.frame() %>% 
#   rownames_to_column("subtype") %>% 
#   pivot_longer(cols = !subtype, names_to = "marker",values_to = "expr")
# 
# ggplot(plot_df)+
#   geom_col(aes(x=marker,y=expr,fill=expr))+
#   facet_wrap(~subtype)+
#   scale_fill_gradient2(high="firebrick3",mid='lightyellow',low="royalblue")
# 
# 
# library(tidytext)  # for reorder_within() and scale_x_reordered()
# 
# ggplot(plot_df, aes(x = reorder_within(marker, -expr, subtype), 
#                       y = expr, fill = expr)) +
#   geom_col(color="gray30") +
#   scale_x_reordered() +
#   facet_wrap(~ subtype, scales = "free_x") +
#   scale_fill_gradient2(low = "#2166AC", mid = "lightyellow", high = "#B2182B",
#                        midpoint = 0, name = "expr") +
#   labs(x = "marker", y = "expr") +
#   theme_bw()+
#   theme(axis.text.x = element_text(angle = 45, hjust = 1))
