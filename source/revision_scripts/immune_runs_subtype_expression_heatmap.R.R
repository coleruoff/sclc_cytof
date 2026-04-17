################################################################################
# This script creates a heatmap displaying the scaled expression for each 
# protein in each of the 4 subtypes detected
################################################################################
source("source/sclc_cytof_functions.R")

set.seed(42)
################################################################################
# Read in data
################################################################################
# ctcs <- readRDS("data/cytof_objects/ctcs_with_subtype.rds")
ctcs <- readRDS("data/cytof_objects/immune_runs/immune_runs_ctcs_with_subtype.rds")

################################################################################
# Create protein x subtype heatmap 
################################################################################
################################################################################
# Get state markers
################################################################################
cytof_panel <- read.csv("data/cytof_panel_tables/sclc_immune_panel.csv")

state_markers <- cytof_panel %>% 
  filter(marker_class=="state") %>% 
  pull(antigen)

markers_to_use <- state_markers


markers_to_use <- c(c("ASCL1","POU2F3","NeuroD1"),setdiff(markers_to_use,c("ASCL1","POU2F3","NeuroD1")))


scaled_heatmap <- create_expression_heatmap(ctcs, "subtype", markers_to_use,"", scale = T)


col_fun = colorRamp2(c(-3, -1, 0, 1, 3), 
                     c("#313695",  # deep blue
                       "#74add1",  # light blue
                       "#f7f7f7",  # white (center, 0)
                       "#f46d43",  # light red
                       "#a50026"))

ht <- Heatmap(t(scaled_heatmap),column_names_rot = 0,col = col_fun,
              cluster_columns = F, cluster_rows=F, column_title = "",column_names_centered = T,
              row_names_gp = gpar(fontsize = 16),column_names_gp = gpar(fontsize = 20),
              heatmap_legend_param = list(
                title = "   Scaled\nExpression",      
                title_gp = gpar(fontsize = 15), 
                labels_gp = gpar(fontsize = 14),
                legend_height = unit(3, "cm"),
                grid_width = unit(.5,"cm")))

################################################################################
# Save figure
################################################################################
pdf("figures/immune_runs_ctcs_subtype_expression_heatmap.pdf", width=20,height=10)
print(ht)
dev.off()

