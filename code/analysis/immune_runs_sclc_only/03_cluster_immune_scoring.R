source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/immune_runs_sclc_only"
plotDirectory <- "figures/analysis_figures/immune_runs_sclc_only"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)
dir.create(glue("{dataDirectory}/cytof_objects"), recursive = T)

################################################################################

cytof_panel <- read.csv("data/cytof_panel_tables/sclc_immune_panel.csv")

state_markers <- cytof_panel %>% 
  filter(marker_class=="state") %>% 
  pull(antigen)

markers_to_use <- cleanup_marker_names(markers_to_use)

markers_to_use <- markers_to_use[markers_to_use %in% rownames(sce)]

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
                                       "DLL3", "SSTR2","Vimentin","CD24","CD38","SLFN11"))

immune_markers <- cleanup_marker_names(c("CD3","CD4","CD8a","CD33","CD14", "CD11b", "CD16", "CD44", "HLA-DR","TIGIT","IDO1"))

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
cluster_colors <- readRDS("data/processed_data/analysis_data/immune_runs_all_samples/cluster_colors.rds")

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
ggsave(glue("{plotDirectory}/cluster1_sclc_score_diff_barplot.pdf"),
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
ggsave(glue("{plotDirectory}/cluster1_sclc_score_diff_dotplot.pdf"),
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
ggsave(glue("{plotDirectory}/cluster1_sclc_scores_barplot.pdf"),
       p2,
       height=4,width=8)

################################################################################
set.seed(42)

n_iter <- 1000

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

ggsave(glue("{plotDirectory}/cluster1_sclc_score_diff_lollipop_signif.pdf"),
       p1,
       height=5,width=6)
