################################################################################
# This script reads in data with updated clusters and then plots a heatmap 
# consisting of proteins as rows and cell clusters as columns. Each cell in the
# heatmap represents the scaled expression of that protein in the respective cluster
################################################################################
source("source/sclc_cytof_functions.R")

set.seed(42)
################################################################################
# Read in data
################################################################################
cancer_enriched <- readRDS("data/cytof_objects/immune_runs/immune_runs_cancer_enriched_with_clusters.rds")

################################################################################
# Get state markers
################################################################################
cytof_panel <- read.csv("data/cytof_panel_tables/sclc_immune_panel.csv")

state_markers <- cytof_panel %>% 
  filter(marker_class=="state") %>% 
  pull(antigen)

markers_to_use <- c("ASCL1", "NeuroD1", "POU2F3", "E-Cad", "EpCAM","MUC-1","Vimentin","p-YAP1",
                    
                    "KI67","p-Rb", "p53", "SSTR2","clv-Caspase3","HLA-DR","TIGIT","IDO1", 
                    
                    "CD8a",  "CD14", "CD44", "CD38", "CD24", "CD3", "CD4", "CD11b", "CD33", "CD16")


# markers_to_use <- c(c("ASCL1","POU2F3","NeuroD1"),setdiff(markers_to_use,c("ASCL1","POU2F3","NeuroD1")))

################################################################################
# Create cluster x protein heatmap
################################################################################

scaled_heatmap <- create_expression_heatmap(cancer_enriched, "cluster2", markers_to_use)

################################################################################


col_fun = colorRamp2(c(-3, -1, 0, 1, 3), 
                     c("#313695",  # deep blue
                       "#74add1",  # light blue
                       "#f7f7f7",  # white (center, 0)
                       "#f46d43",  # light red
                       "#a50026"))

ht <- Heatmap(t(scaled_heatmap),column_names_rot = 0,col = col_fun,
              cluster_columns = F, cluster_rows=F, column_title = "",column_names_centered = T,
              row_names_gp = gpar(fontsize = 10),column_names_gp = gpar(fontsize = 10),
              heatmap_legend_param = list(
                title = "   Scaled\nExpression",      
                title_gp = gpar(fontsize = 8), 
                labels_gp = gpar(fontsize = 6),
                legend_height = unit(3, "cm"),
                grid_width = unit(.5,"cm")))

################################################################################
# Save figure
################################################################################
pdf("figures/immune_runs_cancer_enriched_cluster_expression_heatmap.pdf", width=10,height=6)
print(ht)
dev.off()

