################################################################################
# This script reads in the CyTOF data and clusters the cells into sub-populations. 
# The cells are initially clustering using the FlowSOM algorithm then merged 
# into consensus clusters. The clusters are then visualized using UMAP.
################################################################################
# source("source/sclc_cytof_functions.R")

set.seed(42)
################################################################################
# Read in data
################################################################################
sce <- readRDS("data/processed_data/immune_analysis/cytof_objects/immune_all_samples_object.rds")

# Reorder factors
colData(sce)$condition <- factor(colData(sce)$condition, levels=c("normal", "cancer"))
sce@metadata$experiment_info$condition <- factor(sce@metadata$experiment_info$condition, levels=c("normal", "cancer"))

# Subset to cells only from normals
sce <- sce[,colData(sce)$condition == "normal"]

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

markers_to_use <- c("ASCL1", "NEUROD1", "POU2F3", "ECAD", "MUC1", "VIMENTIN", "PYAP1", "KI67", "SSTR2", "HLADR", "TIGIT", "IDO1", 
                    "DLL3", "PDL1", "CD8A", "CD14", "CD44", "CD38", "CD24", "CD3", "CD4", "CD11B", "CD33", "CD16", "TWIST1")


# markers_to_use <- c("CD16", "CD33", "CD11B", "CD3", "CD4", "CD8A", "CD14", "SSTR2")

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

# saveRDS(sce, "data/cytof_objects/sclc_all_samples_with_umap.rds")
# 
# sce <- readRDS("data/cytof_objects/sclc_all_samples_with_umap.rds")

################################################################################
# Identify optimal number of clusters and assign cells
################################################################################
delta_plot <- sce@metadata$delta_area
delta_plot

CATALYST::plotDR(sce, color_by = "meta9")

pdf("figures/immune_analysis/immune_runs_normal_only_cluster1_umap_colored_by_markers.pdf",height=10,width=10)
for(curr_marker in c("ASCL1", "NEUROD1", "POU2F3", "ECAD", "MUC1", "VIMENTIN", "PYAP1", "KI67", "SSTR2", "HLADR", "TIGIT", "IDO1", 
                     "DLL3", "PDL1", "CD8A", "CD14", "CD44", "CD38", "CD24", "CD3", "CD4", "CD11B", "CD33", "CD16", "TWIST1")){
  
  p <- plotDR(sce,color_by = curr_marker, a_pal = hcl.colors(10, "Blue-Red"))
  
  plot(p)
  
}
dev.off()

# Add new cluster assignments to colData
colData(sce)$cluster1 <- cluster_ids(sce, "meta9")

# Cluster percentages
colData(sce) %>% 
  as.data.frame() %>% 
  dplyr::count(cluster1) %>% 
  mutate("freq"=(n/ncol(sce))*100)


# cell_cluster_assignments <- colData(sce) %>% 
#   as.data.frame() %>% 
#   select(cell_id,new_clusters)

# write.csv(cell_cluster_assignments, "data/cell_cluster_assignments.csv")
# write.csv(cell_cluster_assignments, "data/cell_cluster_assignments2.csv")

# Save data with cluster assignments
saveRDS(sce, "data/processed_data/immune_analysis/cytof_objects/immune_normal_samples_with_clusters.rds")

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


################################################################################
# Save figures
################################################################################
pdf("figures/immune_analysis/immune_runs_normal_cluster.pdf", width=12,height=10)
print(p1)
dev.off()

p1

cytof_panel <- read.csv("data/cytof_panel_tables/sclc_immune_panel.csv")

state_markers <- cytof_panel %>% 
  filter(marker_class=="state") %>% 
  pull(antigen)

markers_to_use <- c("ASCL1", "NeuroD1", "POU2F3", "SSTR2","MUC-1","DLL3","CD24","CD38","Vimentin",
                    
                    "CD3","CD4","CD8a","CD33","CD14", "CD11b", "CD16", "CD44", "HLA-DR","TIGIT","IDO1","CD56")
#                   "p-YAP1",
# 
# "HLA-DR","TIGIT","IDO1", "EpCAM",
# 
# "CD8a",  "CD14", "CD44",   "CD3", "CD4", "CD11b", "CD33", "CD16","CD45","CD56")

markers_to_use <- cleanup_marker_names(markers_to_use)
# markers_to_use <- state_markers

markers_to_use <- markers_to_use[markers_to_use %in% rownames(sce)]

# markers_to_use <- c(c("ASCL1","POU2F3","NeuroD1"),setdiff(markers_to_use,c("ASCL1","POU2F3","NeuroD1")))

#######################################################################################################################################

scaled_heatmap <- create_expression_heatmap(sce[,colData(sce)$condition=="normal"], "cluster1", markers_to_use, scale = T)

col_fun = colorRamp2(c(-3, -1, 0, 1, 3), 
                     c("#313695",  # deep blue
                       "#74add1",  # light blue
                       "#f7f7f7",  # white (center, 0)
                       "#f46d43",  # light red
                       "#a50026"))

mat <- t(scaled_heatmap)

tf_markers <- cleanup_marker_names(c("NeuroD1","ASCL1", "MUC-1", "POU2F3",
                                     "DLL3", "SSTR2","Twist-1","p-YAP1","Vimentin","EpCAM","CD24","CD38"))

immune_markers <- cleanup_marker_names(c("CD3","CD4","CD8a","CD33","CD14", "CD11b", "CD16", "CD44", "HLA-DR","TIGIT","IDO1","CD56"))
# "PD-L1","CD45","CD56"))

markers <- intersect(c(tf_markers, immune_markers), rownames(mat))


# mat <- mat[,names(sort(colSums(mat[immune_markers[immune_markers%in%rownames(mat)],]),decreasing = F))]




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

pdf("figures/immune_analysis/immune_runs_normal_cluster1_expression_heatmap.pdf", width=10,height=6)
print(ht)
dev.off()

####################################################################################

cytof_panel <- read.csv("data/cytof_panel_tables/sclc_immune_panel.csv")

state_markers <- cytof_panel %>% 
  filter(marker_class=="state") %>% 
  pull(antigen)

markers_to_use <- c("ASCL1", "NeuroD1", "POU2F3", "SSTR2","MUC-1","DLL3","CD24","CD38","Vimentin",
                    
                    "CD3","CD4","CD8a","CD33","CD14", "CD11b", "CD16", "CD44", "HLA-DR","TIGIT","IDO1")


markers_to_use <- cleanup_marker_names(markers_to_use)
# markers_to_use <- state_markers

markers_to_use <- markers_to_use[markers_to_use %in% rownames(sce)]

# markers_to_use <- c(c("ASCL1","POU2F3","NeuroD1"),setdiff(markers_to_use,c("ASCL1","POU2F3","NeuroD1")))

expr_mat <- t(create_expression_heatmap(sce, "cluster1", markers_to_use, scale = F))

minmax_normalize <- function(mat) {
  apply(mat, 1, function(x) {
    if (max(x) == min(x)) {
      rep(0, length(x))
    } else {
      (x - min(x)) / (max(x) - min(x))
    }
  }) |>
    t() |>
    `dimnames<-`(dimnames(mat))
}

expr_01 <- minmax_normalize(expr_mat)

sclc_markers <- cleanup_marker_names(c("NeuroD1","ASCL1", "MUC-1", "POU2F3",
                                       "DLL3", "SSTR2","Vimentin","CD24","CD38"))

immune_markers <- cleanup_marker_names(c("CD3","CD4","CD8a","CD33","CD14", "CD11b", "CD16", "CD44", "HLA-DR","TIGIT","IDO1"))
# "PD-L1","CD45","CD56"))

score_sclc_vs_immune <- function(norm_mat, sclc_markers, immune_markers) {
  
  # Keep markers that are actually present in the matrix
  sclc_markers <- intersect(sclc_markers, rownames(norm_mat))
  immune_markers <- intersect(immune_markers, rownames(norm_mat))
  
  # Mean normalized expression for each cluster
  sclc_score <- colMeans(norm_mat[sclc_markers, , drop = FALSE])
  immune_score <- colMeans(norm_mat[immune_markers, , drop = FALSE])
  
  # Difference score
  score <- sclc_score - immune_score
  
  # Return results
  data.frame(
    Cluster = colnames(norm_mat),
    SCLC_score = sclc_score,
    Immune_score = immune_score,
    SCLC_Immune_score = score,
    row.names = NULL
  )
}

scores <- score_sclc_vs_immune(
  norm_mat = expr_01,
  sclc_markers = sclc_markers,
  immune_markers = immune_markers
)


scores[which.max(scores$SCLC_Immune_score), ]

################################################################################
cluster_colors <- readRDS("data/processed_data/immune_analysis/cluster_colors.rds")

scores$Cluster <- factor(scores$Cluster, levels = sort(as.numeric(scores$Cluster)))

p1 <- ggplot(scores,aes(x = reorder(Cluster, SCLC_Immune_score),y = SCLC_Immune_score,fill=Cluster)) +
  geom_col(color="gray30") +
  coord_flip() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(x = "Cluster",
       y = "SCLC Score - Immune Score") +
  scale_fill_manual(values=cluster_colors)+
  theme_classic()+
  theme(axis.text = element_text(size=12),
        axis.title = element_text(size=14))
p1
ggsave("figures/immune_analysis/cluster1_normal_score_diff_barplot.pdf",
       p1,
       height=5,width=5)



################################################################################

scores <- scores %>%
  # filter(!Cluster %in% c(8,10)) %>% 
  mutate(
    Cluster = factor(
      Cluster,
      levels = sort(as.numeric(as.character(Cluster)))
    ),
    Cluster_plot = reorder(Cluster, SCLC_Immune_score)
  )

p1 <- scores %>%
  ggplot(aes(y = Cluster_plot, x = SCLC_Immune_score)) +
  geom_segment(
    aes(x = 0, xend = SCLC_Immune_score, yend = Cluster_plot),
    linewidth = 0.7
  ) +
  geom_point(
    aes(fill = Cluster),
    size = 6,
    shape = 21
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey50"
  ) +
  scale_fill_manual(
    values = cluster_colors,
    breaks = levels(scores$Cluster)
  ) +
  labs(
    y = "Cluster",
    x = "SCLC vs. Immune Score Difference",
    fill = "Cluster"
  ) +
  theme_classic() +
  theme(
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14)
  )
p1
ggsave("figures/immune_analysis/cluster1_normal_score_diff_dotplot.pdf",
       p1,
       height=5,width=5)
################################################################################

plot_df <- scores %>%
  select(Cluster, SCLC_score, Immune_score) %>%
  pivot_longer(
    cols = c(Immune_score,SCLC_score),
    names_to = "Score_type",
    values_to = "Score"
  ) %>% 
  mutate(Score_type = factor(Score_type,levels = c("SCLC_score","Immune_score")))


p2 <- ggplot(plot_df,aes(x = Cluster,y = Score,fill = Score_type)) +
  geom_col(position = "dodge",color="gray30") +
  labs(x = "Cluster",
       y = "Mean Normalized Expression",
       fill = "Score") +
  scale_fill_manual(values=c("SCLC_score"="#f46d43","Immune_score"="skyblue2"),
                    labels= c("SCLC_score"="SCLC Score","Immune_score"="Immune Score"))+
  theme_classic()+
  theme(axis.text = element_text(size=12),
        axis.title = element_text(size=14))


p2
ggsave("figures/immune_analysis/cluster1_normal_scores_barplot.pdf",
       p2,
       height=4,width=8)


################################################################################
set.seed(42)

n_iter <- 10000

n_clusters <- ncol(expr_01)

null_scores <- matrix(
  NA_real_,
  nrow = n_clusters,
  ncol = n_iter,
  dimnames = list(
    colnames(expr_01),
    NULL
  )
)

for (i in seq_len(n_iter)) {
  
  # Shuffle each protein independently across clusters
  shuffled_expr <- t(
    apply(expr_01, 1, sample)
  )
  
  rownames(shuffled_expr) <- rownames(expr_01)
  colnames(shuffled_expr) <- colnames(expr_01)
  
  # Calculate SCLC and immune scores
  null_sclc_score <- colMeans(
    shuffled_expr[sclc_markers, , drop = FALSE]
  )
  
  null_immune_score <- colMeans(
    shuffled_expr[immune_markers, , drop = FALSE]
  )
  
  # sclc_markers[!sclc_markers %in% rownames(shuffled_expr)]
  
  # SCLC - immune score
  null_scores[, i] <- null_sclc_score - null_immune_score
}


observed_scores <- scores$SCLC_Immune_score
names(observed_scores) <- as.character(scores$Cluster)

p_values <- sapply(names(observed_scores), function(cluster) {
  
  observed <- observed_scores[cluster]
  null <- null_scores[cluster, ]
  
  # One-sided test: is observed score unusually high?
  (sum(null >= observed) + 1) / (length(null) + 1)
})

scores <- scores %>%
  mutate(
    p_value = p_values[as.character(Cluster)],
    p_adj = p.adjust(p_value, method = "BH")
  )



p1 <- scores %>%
  ggplot(aes(y = Cluster_plot, x = SCLC_Immune_score)) +
  geom_segment(
    aes(x = 0, xend = SCLC_Immune_score, yend = Cluster_plot),
    linewidth = 0.7
  ) +
  geom_point(
    aes(fill = Cluster),
    size = 6,
    shape = 21
  ) +
  geom_text(
    aes(
      x = SCLC_Immune_score+.01,
      label = case_when(
        p_adj < 0.001 ~ "***",
        p_adj < 0.01  ~ "**",
        p_adj < 0.05  ~ "*",
        TRUE          ~ ""
      )
    ),
    hjust = -0.5,
    vjust=0.75,
    size = 6
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey50"
  ) +
  xlim(NA,.7)+
  scale_fill_manual(
    values = cluster_colors,
    breaks = levels(scores$Cluster)
  ) +
  labs(
    y = "Cluster",
    x = "SCLC vs. Immune Score Difference",
    fill = "Cluster"
  ) +
  theme_classic() +
  theme(
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14)
  )


p1

ggsave("figures/immune_analysis/cluster1_normal_score_diff_lollipop_signif.pdf",
       p1,
       height=5,width=6)
