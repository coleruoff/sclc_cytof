immune_proportions_df <- read.csv("data/immune_cell_type_proportions/proportions_combined_long.csv")

immune_proportions_df <- immune_proportions_df %>% 
  filter(source=="atlas",) %>% 
  rename("patient_id"="patient",
         "sample_id"="sample",
         "cell_state"="cell_type",
         "freq"="pct_of_parent",
         "cell_type"="parent",
         "treatment_status"="group") %>% 
  select(patient_id,sample_id,cell_type,cell_state,count,freq,treatment_status) %>% 
  filter(cell_type != "Total immune cells" & treatment_status != "Normal")

# =============================================================================
# Cell type composition vs treatment status
# Recomputes cell type proportions from substate count data
# then runs CLR + Wilcoxon tests across treatment groups
# =============================================================================
# Input: same long-format substate dataframe used in immune_treatment_association.R
#   patient_id, sample_id, cell_type, cell_state, count, freq, treatment_status

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggrepel)
  library(ComplexHeatmap)
  library(circlize)
  library(cowplot)
})

set.seed(42)

# =============================================================================
# CONFIG
# =============================================================================

immune_proportions_df$patient_id %>% unique()

sample_col    <- "sample_id"
treatment_col <- "treatment_status"
celltype_col  <- "cell_type"
count_col     <- "count"

comparisons <- list(
  c("Naive",   "CTX+ICI"),
  c("CTX+ICI", "Post-tarla"),
  c("Naive",   "Post-tarla")
)

pseudocount   <- 0.001
fdr_threshold <- 0.05

group_colors <- c(
  "Naive"       = "#E63946",
  "CTX+ICI"     = "#457B9D",
  "Post-tarla"  = "#A8DADC"
)

out_dir <- "immune_celltype_treatment_association"
dir.create(out_dir, showWarnings = FALSE)

# =============================================================================
# STEP 1: Recompute cell type proportions from counts
# =============================================================================
message("=== STEP 1: Recomputing cell type proportions ===")

# Replace "immune_df" with your actual object name
dat <- immune_proportions_df

# Sum counts per cell type per sample (across all substates)
# then divide by total immune cells per sample
celltype_props <- dat %>%
  group_by(.data[[sample_col]], .data[[treatment_col]],
           .data[[celltype_col]]) %>%
  summarise(celltype_count = sum(.data[[count_col]], na.rm = TRUE),
            .groups = "drop") %>%
  group_by(.data[[sample_col]]) %>%
  mutate(
    total_immune  = sum(celltype_count),
    freq_of_total = celltype_count / total_immune
  ) %>%
  ungroup()

message("Samples: ", n_distinct(celltype_props[[sample_col]]))
message("Cell types: ", n_distinct(celltype_props[[celltype_col]]))
message("Treatment groups:")
print(
  celltype_props %>%
    distinct(.data[[sample_col]], .data[[treatment_col]]) %>%
    count(.data[[treatment_col]])
)
message("\nCell types found:")
print(sort(unique(celltype_props[[celltype_col]])))

# Sanity check: proportions should sum to 1 per sample
sum_check <- celltype_props %>%
  group_by(.data[[sample_col]]) %>%
  summarise(total = sum(freq_of_total), .groups = "drop")

if (any(abs(sum_check$total - 1) > 0.01)){
  warning("Some samples don't sum to 1 — check counts")
} else {
  message("Proportions sum to 1 per sample ✓")
}
  


# =============================================================================
# STEP 2: Reshape to wide and CLR transform
# =============================================================================
message("\n=== STEP 2: Reshaping and CLR transform ===")

wide_df <- celltype_props %>%
  select(all_of(c(sample_col, treatment_col)),
         all_of(celltype_col), freq_of_total) %>%
  pivot_wider(names_from  = all_of(celltype_col),
              values_from = freq_of_total,
              values_fill = 0)

feature_cols <- setdiff(colnames(wide_df), c(sample_col, treatment_col))
message("Features: ", paste(feature_cols, collapse = ", "))

clr_transform <- function(wide_df, sample_col, treatment_col,
                          feature_cols, pseudo) {
  mat      <- as.matrix(wide_df[, feature_cols])
  rownames(mat) <- wide_df[[sample_col]]
  mat_adj  <- mat + pseudo
  mat_adj  <- mat_adj / rowSums(mat_adj)
  log_mat  <- log(mat_adj)
  clr_mat  <- sweep(log_mat, 1, rowMeans(log_mat), "-")
  as.data.frame(clr_mat) %>%
    rownames_to_column(sample_col) %>%
    left_join(wide_df[, c(sample_col, treatment_col)], by = sample_col)
}

clr_df <- clr_transform(wide_df, sample_col, treatment_col,
                        feature_cols, pseudocount)

# =============================================================================
# STEP 3: Wilcoxon tests
# =============================================================================
message("\n=== STEP 3: Wilcoxon tests ===")

run_wilcoxon <- function(clr_df, features, group1, group2,
                         treatment_col, fdr_threshold) {
  sub <- clr_df %>%
    filter(.data[[treatment_col]] %in% c(group1, group2)) %>%
    mutate(grp = factor(.data[[treatment_col]], levels = c(group1, group2)))
  
  n1 <- sum(sub$grp == group1)
  n2 <- sum(sub$grp == group2)
  message("  ", group1, " (n=", n1, ") vs ", group2, " (n=", n2, ")")
  
  map_dfr(features, function(feat) {
    v1 <- sub[[feat]][sub$grp == group1]
    v2 <- sub[[feat]][sub$grp == group2]
    if (length(v1) < 3 || length(v2) < 3)
      return(data.frame(feature = feat, p_value = NA_real_,
                        effect_size = NA_real_, median_diff = NA_real_))
    wt <- wilcox.test(v1, v2, exact = FALSE)
    data.frame(
      feature     = feat,
      p_value     = wt$p.value,
      effect_size = as.numeric(1 - (2 * wt$statistic) / (n1 * n2)),
      median_g1   = median(v1, na.rm = TRUE),
      median_g2   = median(v2, na.rm = TRUE),
      median_diff = median(v2, na.rm = TRUE) - median(v1, na.rm = TRUE)
    )
  }) %>%
    mutate(FDR         = p.adjust(p_value, method = "BH"),
           group1      = group1,
           group2      = group2,
           comparison  = paste0(group1, " vs ", group2),
           significant = FDR < fdr_threshold) %>%
    arrange(FDR)
}

all_results <- map_dfr(comparisons, function(comp)
  run_wilcoxon(clr_df, feature_cols, comp[1], comp[2],
               treatment_col, fdr_threshold))

message("\nSignificant (FDR < ", fdr_threshold, "):")
sig <- all_results %>% filter(significant)
if (nrow(sig) > 0) {
  print(sig %>% select(comparison, feature, FDR, effect_size))
} else {
  message("None — showing top 3 per comparison:")
  print(all_results %>% group_by(comparison) %>%
          slice_min(p_value, n = 3) %>%
          select(comparison, feature, p_value, FDR, effect_size))
}

write.csv(all_results,
          file.path(out_dir, "wilcoxon_results_celltypes.csv"), row.names = FALSE)

# =============================================================================
# STEP 4: Effect size heatmap
# =============================================================================
message("\n=== STEP 4: Effect size heatmap ===")

es_mat <- all_results %>%
  select(feature, comparison, effect_size) %>%
  pivot_wider(names_from = comparison, values_from = effect_size) %>%
  column_to_rownames("feature") %>%
  as.matrix()

sig_mat <- all_results %>%
  select(feature, comparison, significant) %>%
  pivot_wider(names_from = comparison, values_from = significant) %>%
  column_to_rownames("feature") %>%
  as.matrix()

zlim <- max(abs(es_mat), na.rm = TRUE)

pdf(file.path(out_dir, "01_effect_size_heatmap.pdf"), width = 7, height = 6)
draw(
  Heatmap(
    es_mat,
    name             = "Effect size\n(rank-biserial r)",
    col              = colorRamp2(c(-zlim, 0, zlim),
                                  c("#2166AC", "white", "#B2182B")),
    cluster_rows     = TRUE,
    cluster_columns  = FALSE,
    row_names_gp     = gpar(fontsize = 10),
    column_names_gp  = gpar(fontsize = 10, fontface = "bold"),
    column_names_rot = 30,
    na_col           = "grey90",
    border           = TRUE,
    column_title     = paste0("Cell type proportion vs treatment\n",
                              "* FDR < ", fdr_threshold,
                              " | Positive = higher in second group"),
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (!is.na(sig_mat[i, j]) && sig_mat[i, j])
        grid.text("*", x, y, gp = gpar(fontsize = 14, fontface = "bold"))
    }
  )
)
dev.off()
message("Saved: 01_effect_size_heatmap.pdf")

# =============================================================================
# STEP 5: Volcano plots
# =============================================================================
message("\n=== STEP 5: Volcano plots ===")

pdf(file.path(out_dir, "02_volcano_plots.pdf"), width = 7, height = 5)
for (comp in map_chr(comparisons, ~ paste0(.x[1], " vs ", .x[2]))) {
  res  <- all_results %>% filter(comparison == comp)
  grp2 <- strsplit(comp, " vs ")[[1]][2]
  
  p <- ggplot(res, aes(x = effect_size, y = -log10(p_value),
                       color = significant, label = feature)) +
    geom_point(size = 3, alpha = 0.8) +
    geom_text_repel(data = filter(res, significant | p_value < 0.1),
                    size = 3, max.overlaps = 20, show.legend = FALSE) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed",
               color = "grey50") +
    scale_color_manual(values = c("TRUE" = "#E41A1C", "FALSE" = "grey60"),
                       labels = c("TRUE" = paste0("FDR<", fdr_threshold),
                                  "FALSE" = "NS"),
                       name = NULL) +
    labs(title    = comp,
         subtitle = paste0("Positive = higher in ", grp2),
         x = "Effect size (rank-biserial r)",
         y = "-log10(p-value)") +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom")
  print(p)
}
dev.off()
message("Saved: 02_volcano_plots.pdf")

# =============================================================================
# STEP 6: Boxplots
# =============================================================================
message("\n=== STEP 6: Boxplots ===")

clr_long <- clr_df %>%
  pivot_longer(cols = all_of(feature_cols),
               names_to = "feature", values_to = "clr_value")

# Also get raw proportions for secondary y-axis context
raw_long <- wide_df %>%
  pivot_longer(cols = all_of(feature_cols),
               names_to = "feature", values_to = "raw_prop") %>%
  mutate(raw_prop = raw_prop * 100)   # back to %

pdf(file.path(out_dir, "03_boxplots.pdf"), width = 12, height = 6)
for (comp in map_chr(comparisons, ~ paste0(.x[1], " vs ", .x[2]))) {
  grps    <- strsplit(comp, " vs ")[[1]]
  res_sub <- all_results %>% filter(comparison == comp)
  
  plot_feats <- if (any(res_sub$significant)) {
    res_sub %>% filter(significant) %>% pull(feature)
  } else {
    res_sub %>% 
      # slice_min(p_value, n = min(8, nrow(res_sub))) %>%
      pull(feature)
  }
  
  # CLR boxplot
  # p_clr <- clr_long %>%
  #   filter(feature %in% plot_feats,
  #          .data[[treatment_col]] %in% grps) %>%
  #   left_join(res_sub %>% select(feature, FDR, effect_size, p_value),
  #             by = "feature") %>%
  #   mutate(
  #     facet_label = paste0(feature, "\nr=", round(effect_size, 2),
  #                          ", p=", signif(p_value, 2)),
  #     grp = factor(.data[[treatment_col]], levels = grps)
  #   ) %>%
  #   ggplot(aes(x = grp, y = clr_value, fill = grp)) +
  #   geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  #   geom_jitter(width = 0.15, size = 2.5, alpha = 0.8) +
  #   facet_wrap(~ facet_label, scales = "free_y", ncol = 4) +
  #   scale_fill_manual(values = group_colors[grps], name = NULL) +
  #   labs(title = paste0("Cell type proportions: ", comp),
  #        x = NULL, y = "CLR-transformed proportion") +
  #   theme_bw(base_size = 11) +
  #   theme(legend.position  = "none",
  #         strip.background = element_rect(fill = "grey92"),
  #         strip.text       = element_text(size = 9))
  # print(p_clr)
  
  # Raw % boxplot (easier to interpret for non-CLR audience)
  p_raw <- raw_long %>%
    filter(feature %in% plot_feats,
           .data[[treatment_col]] %in% grps) %>%
    left_join(res_sub %>% select(feature, FDR, effect_size, p_value),
              by = "feature") %>%
    mutate(
      facet_label = paste0(feature, "\nr=", round(effect_size, 2),
                           ", p=", signif(p_value, 2), ", FDR=",signif(FDR, 2)),
      grp = factor(.data[[treatment_col]], levels = grps)
    ) %>%
    ggplot(aes(x = grp, y = raw_prop, fill = grp)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
    geom_jitter(width = 0.15, size = 2.5, alpha = 0.8) +
    facet_wrap(~ facet_label, scales = "free_y", ncol = 4) +
    scale_fill_manual(values = group_colors[grps], name = NULL) +
    labs(title = paste0("Cell type proportions (raw %): ", comp),
         x = NULL, y = "% of total immune cells") +
    theme_bw(base_size = 11) +
    theme(legend.position  = "none",
          strip.background = element_rect(fill = "grey92"),
          strip.text       = element_text(size = 9))
  print(p_raw)
}
dev.off()
message("Saved: 03_boxplots.pdf")

# =============================================================================
# STEP 7: Stacked bar — cell type composition per sample
# =============================================================================
message("\n=== STEP 7: Stacked bar composition ===")

# Order samples by treatment group then by total immune cells
sample_order <- celltype_props %>%
  distinct(.data[[sample_col]], .data[[treatment_col]]) %>%
  arrange(.data[[treatment_col]], .data[[sample_col]]) %>%
  pull(.data[[sample_col]])

p_stack <- celltype_props %>%
  mutate(sample_f = factor(.data[[sample_col]], levels = sample_order)) %>%
  ggplot(aes(x = sample_f, y = freq_of_total * 100,
             fill = .data[[celltype_col]])) +
  geom_col(width = 0.85) +
  facet_grid(~ .data[[treatment_col]], scales = "free_x", space = "free_x") +
  scale_y_continuous(labels = function(x) paste0(x, "%")) +
  labs(title = "Cell type composition per sample",
       x = NULL, y = "% of total immune cells",
       fill = "Cell type") +
  theme_bw(base_size = 11) +
  theme(axis.text.x      = element_text(angle = 45, hjust = 1, size = 7),
        strip.background = element_rect(fill = "grey92"),
        legend.position  = "right")

ggsave(file.path(out_dir, "04_composition_stacked_bar.pdf"),
       p_stack, width = 14, height = 6)
message("Saved: 04_composition_stacked_bar.pdf")

# =============================================================================
# STEP 8: PCA
# =============================================================================
message("\n=== STEP 8: PCA ===")

clr_mat <- as.matrix(clr_df[, feature_cols])
pca     <- prcomp(clr_mat, center = TRUE, scale. = TRUE)
var_exp <- summary(pca)$importance[2, 1:2] * 100

pca_df <- as.data.frame(pca$x[, 1:2]) %>%
  mutate(sample    = clr_df[[sample_col]],
         treatment = clr_df[[treatment_col]])

p_pca <- ggplot(pca_df, aes(PC1, PC2, color = treatment, label = sample)) +
  geom_point(size = 4, alpha = 0.85) +
  geom_text_repel(size = 2.5, max.overlaps = 20, show.legend = FALSE) +
  scale_color_manual(values = group_colors, name = "Treatment") +
  labs(title = "PCA: cell type composition (CLR)",
       x = paste0("PC1 (", round(var_exp[1], 1), "%)"),
       y = paste0("PC2 (", round(var_exp[2], 1), "%)")) +
  theme_bw(base_size = 12)

ggsave(file.path(out_dir, "05_pca.pdf"), p_pca, width = 8, height = 6)
message("Saved: 05_pca.pdf")

# =============================================================================
# STEP 9: Summary
# =============================================================================
message("\n=== Summary ===")

summary_table <- all_results %>%
  group_by(comparison) %>%
  summarise(n_tested      = n(),
            n_significant = sum(significant, na.rm = TRUE),
            top_feature   = feature[which.min(p_value)],
            top_p         = round(min(p_value, na.rm = TRUE), 4),
            top_FDR       = round(FDR[which.min(p_value)], 4),
            top_effect    = round(effect_size[which.min(p_value)], 3),
            .groups = "drop")

print(summary_table)
write.csv(summary_table,
          file.path(out_dir, "results_summary.csv"), row.names = FALSE)

message("\n=== Done === Output: ", out_dir)
message("01 heatmap | 02 volcano | 03 boxplots (CLR + raw) | ",
        "04 stacked bar | 05 PCA")