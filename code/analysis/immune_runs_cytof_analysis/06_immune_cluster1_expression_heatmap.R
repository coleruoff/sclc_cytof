source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/immune_runs_all_samples"
plotDirectory <- "figures/analysis_figures/immune_runs_all_samples"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)

################################################################################
# Read in data
################################################################################

sce <- readRDS(glue("{dataDirectory}/cytof_objects/immune_all_samples_with_clusters.rds"))

################################################################################
# Generate and save cluster x marker scaled expression heatmap
################################################################################
################################################################################
# Get state markers
################################################################################
cytof_panel <- read.csv("data/cytof_panel_tables/sclc_immune_panel.csv")

state_markers <- cytof_panel %>% 
  filter(marker_class=="state") %>% 
  pull(antigen)

markers_to_use <- c("ASCL1", "NeuroD1", "POU2F3", "SSTR2","MUC-1","DLL3","CD24","CD38","Vimentin",
                    
                    "CD3","CD4","CD8a","CD33","CD14", "CD11b", "CD16", "CD44", "HLA-DR","TIGIT","IDO1","CD56")

markers_to_use <- cleanup_marker_names(markers_to_use)

markers_to_use <- markers_to_use[markers_to_use %in% rownames(sce)]

scaled_heatmap <- create_expression_heatmap(sce, "cluster1", markers_to_use, scale = T)

col_fun = colorRamp2(c(-3, -1, 0, 1, 3), 
                     c("#313695",  # deep blue
                       "#74add1",  # light blue
                       "#f7f7f7",  # white (center, 0)
                       "#f46d43",  # light red
                       "#a50026"))

mat <- t(scaled_heatmap)

tf_markers <- cleanup_marker_names(c("NeuroD1","ASCL1", "MUC-1", "POU2F3",
                                     "DLL3", "SSTR2","Twist-1","p-YAP1","Vimentin","EpCAM","CD24","CD38","SLFN11"))

immune_markers <- cleanup_marker_names(c("CD16","CD3","CD4","CD8a","CD33","CD14", "CD11b",  "CD44", "HLA-DR","TIGIT","IDO1","CD56"))

markers <- intersect(c(tf_markers, immune_markers), rownames(mat))

ht <- Heatmap(mat,column_names_rot = 0,col = col_fun,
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
pdf(glue("{plotDirectory}/immune_runs_cluster1_expression_heatmap.pdf"), width=10,height=6)
print(ht)
dev.off()

tiff(glue("{plotDirectory}/immune_runs_cluster1_expression_heatmap.tiff"), width=10,height=6,units = "in",res = 600)
print(ht)
dev.off()




colData(sce) %>% 
  as.data.frame() %>% 
  count(cluster1) %>% 
  mutate(total = sum(n),
         freq = (n/total)*100) %>% 
  select(cluster1,n,freq)


Heatmap(cor(t(sce@assays@data$exprs[markers_to_use,]), method = "spearman"))

df <- sce@assays@data$exprs[markers_to_use,] %>% 
  t() %>% 
  as.data.frame() %>% 
  mutate(cell_id = colData(sce)$cell_id) %>% 
  left_join(.,as.data.frame(colData(sce)),by="cell_id") %>% 
  pivot_longer(cols=markers_to_use,names_to = "antigen",values_to = "expr") %>% 
  select(collection_id,antigen,expr) %>% 
  distinct() %>% 
  group_by(collection_id,antigen) %>% 
  mutate(mean_expr = mean(expr)) %>% 
  ungroup() %>% 
  select(collection_id,antigen,mean_expr) %>% 
  distinct() %>% 
  pivot_wider(id_cols = "collection_id",names_from = "antigen",values_from = "mean_expr") %>% 
  column_to_rownames("collection_id")

Heatmap(cor(df))


