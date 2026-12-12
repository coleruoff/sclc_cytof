library(SingleCellExperiment)
library(dplyr)
library(tidyr)
library(ggplot2)
library(matrixStats)

################################################################################
# Immune runs: subset to clusters with known CTC marker profiles
################################################################################
sce <- readRDS("data/processed_data/immune_analysis/cytof_objects/immune_sclc_samples_with_clusters.rds")

ctcs <- sce[, sce$cluster1 %in% c(2, 3, 6)]

cd16_cutoff <- 3.488845

ctcs$cd16_status <- ifelse(assay(ctcs, "exprs")["CD16", ] > cd16_cutoff, "cd16_pos", "cd16_neg")

# Clusters 2 and 3 stay whole; cluster 6 is split by CD16 status
ctcs$group <- ifelse(ctcs$cluster1 %in% c(2, 3),
                     paste0("cluster", ctcs$cluster1),
                     paste0("cluster6_", ctcs$cd16_status))


ctcs$group <- ctcs$cluster1 

unique(ctcs$group)

################################################################################
# SCLC panel: secondary clusters
################################################################################
sclc_ctcs <- readRDS("data/processed_data/sclc_analysis/cytof_objects/cancer_enriched_with_clusters.rds")
# sclc_ctcs <- readRDS("data/processed_data/sclc_analysis/cytof_objects/ctcs_with_subtype.rds")

rownames(ctcs)      <- cleanup_marker_names(rownames(ctcs))
rownames(sclc_ctcs) <- cleanup_marker_names(rownames(sclc_ctcs))

################################################################################
# Settings
################################################################################
shared <- c("NEUROD1", "PDL1", "TWIST1", "DLL3", "VIMENTIN", "CD44", "ECAD", "MUC1",
            "CD24", "POU2F3", "ASCL1")
shared <- Reduce(intersect, list(shared, rownames(ctcs), rownames(sclc_ctcs)))
message("Markers used (", length(shared), "): ", paste(shared, collapse = ", "))

min_cells     <- 20     # groups with fewer cells than this are dropped
scale_markers <- TRUE   # z-score each marker across the groups of each object
show_adjusted <- TRUE   # heatmap p-values: TRUE = BH-adjusted over all comparisons, FALSE = raw p

# SCLC secondary clusters called "non-CTCs"; all other clusters are "CTCs"
non_ctc_clusters <- c("1", "3")

################################################################################
# Median expression of each marker in each group
################################################################################
group_medians <- function(sce, group_col) {
  expr <- assay(sce, "exprs")[shared, , drop = FALSE]
  grp  <- as.character(colData(sce)[[group_col]])
  
  keep <- names(which(table(grp) >= min_cells))          # drop small groups
  med  <- sapply(keep, function(g)
    rowMedians(expr[, grp == g, drop = FALSE], na.rm = TRUE))
  rownames(med) <- shared
  
  if (scale_markers) med <- t(scale(t(med)))             # z-score each marker across groups
  med
}

med1 <- group_medians(ctcs, "group")
med2 <- group_medians(sclc_ctcs, "cluster2")

message("Object 1 groups: ", paste(colnames(med1), collapse = ", "))
message("Object 2 groups: ", paste(colnames(med2), collapse = ", "))

################################################################################
# Spearman correlation for every object 1 group x object 2 group
################################################################################
pairs <- expand.grid(group1 = colnames(med1), group2 = colnames(med2),
                     stringsAsFactors = FALSE)

# Marker-level medians for every pair (used for the scatter plots)
scatter_df <- bind_rows(lapply(seq_len(nrow(pairs)), function(i)
  tibble(group1 = pairs$group1[i], group2 = pairs$group2[i], marker = shared,
         x = med1[, pairs$group1[i]], y = med2[, pairs$group2[i]])))

cor_df <- scatter_df %>%
  group_by(group1, group2) %>%
  summarise(n_markers = sum(complete.cases(x, y)),
            r = cor(x, y, method = "spearman", use = "pairwise.complete.obs"),
            p = if (n_markers >= 4) cor.test(x, y, method = "spearman", exact = FALSE)$p.value else NA_real_,
            .groups = "drop") %>%
  mutate(p_adj = p.adjust(p, method = "BH"),           # BH over all comparisons
         label = sprintf("r = %.2f", r))
# write.csv(cor_df, file.path(out_dir, "group_median_correlations.csv"), row.names = FALSE)

################################################################################
# Scatter plots: object 1 groups in columns, object 2 groups in rows
################################################################################
scatter_df$group1 <- factor(scatter_df$group1, levels = colnames(med1))
scatter_df$group2 <- factor(scatter_df$group2, levels = colnames(med2))
cor_df$group1     <- factor(cor_df$group1,     levels = colnames(med1))
cor_df$group2     <- factor(cor_df$group2,     levels = colnames(med2))

p_scatter <- ggplot(scatter_df, aes(x = x, y = y)) +
  geom_point(size = 1.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.6, color = "#dd4b33") +
  geom_text(data = cor_df, aes(x = -Inf, y = Inf, label = label),
            hjust = -0.1, vjust = 1.5, size = 3.5, inherit.aes = FALSE) +
  facet_grid(group2 ~ group1, scales = "free") +
  labs(x = "Object 1 group: marker median", y = "Object 2 group: marker median") +
  theme_bw(base_size = 11) +
  theme(strip.background = element_blank())

# if (label_markers && requireNamespace("ggrepel", quietly = TRUE))
# p_scatter <- p_scatter + ggrepel::geom_text_repel(aes(label = marker), size = 2.5, max.overlaps = Inf)

p_scatter

# ggsave(file.path(out_dir, "group_median_scatter.pdf"), p_scatter,
#        width = 2.8 * ncol(med1) + 1, height = 2.6 * ncol(med2) + 1)

################################################################################
# Summary heatmap of the correlations, split into CTCs and non-CTCs
################################################################################
fmt_p <- function(p) ifelse(is.na(p), "p = NA", ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p)))

cor_df$p_shown <- if (show_adjusted) cor_df$p_adj else cor_df$p

# Split the SCLC clusters: CTCs on top, non-CTCs (clusters 1 and 3) on the bottom.
# The cluster number is taken from the group name, so "3" and "cluster3" both work.
cluster_number <- gsub("[^0-9]", "", as.character(cor_df$group2))
cor_df$type <- factor(ifelse(cluster_number %in% non_ctc_clusters, "non-CTCs", "CTCs"),
                      levels = c("CTCs", "non-CTCs"))

p_heat <- ggplot(cor_df, aes(x = group1, y = group2, fill = r)) +
  geom_tile(color = "white") +
  geom_text(aes(label = paste0(sprintf("%.2f", r), "\n", fmt_p(p_shown))), size = 3.2) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, limits = c(-1, 1), name = "Spearman r") +
  facet_grid(type ~ ., scales = "free_y", space = "free_y") +       # CTCs on top, non-CTCs below
  labs(x = "Immune Runs Groups", y = "SCLC Secondary Clusters")+
  theme_minimal() +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 30, hjust = 1),
        panel.spacing = unit(0.6, "lines"), strip.text.y = element_text(face = "bold"))

p_heat

# ggsave(file.path(out_dir, "group_median_correlation_heatmap.pdf"), p_heat,
#        width = 1.2 * ncol(med1) + 2.5, height = 0.7 * ncol(med2) + 2)

################################################################################
################################################################################