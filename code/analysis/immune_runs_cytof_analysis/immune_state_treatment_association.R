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


immune_proportions_df

# =============================================================================
# Immune cell state composition vs treatment status
# Univariate Wilcoxon tests on CLR-transformed substate proportions
# =============================================================================
# Input: long-format data frame with columns:
#   patient_id, sample_id, cell_type, cell_state, count, freq, treatment_status
#   freq = proportion of cell_state within parent cell_type (pct_of_parent / 100)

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

sample_col    <- "sample_id"
treatment_col <- "treatment_status"
celltype_col  <- "cell_type"
state_col     <- "cell_state"
freq_col      <- "freq"

# Pairwise comparisons: c(reference, comparison)
# Positive effect size = higher in comparison group
comparisons <- list(
  c("Naive",       "CTX+ICI"),
  c("CTX+ICI",     "Post-tarla"),
  c("Naive",       "Post-tarla")
)

pseudocount   <- 0.001   # ~0.1% — for CLR zero handling
fdr_threshold <- 0.05


group_colors <- c(
  "Naive"       = "#E63946",
  "CTX+ICI"     = "#457B9D",
  "Post-tarla"  = "#A8DADC"
)


out_dir <- "immune_state_treatment_association"
dir.create(out_dir, showWarnings = FALSE)

# =============================================================================
# STEP 1: Prepare data
# =============================================================================
message("=== STEP 1: Preparing data ===")

# Replace "immune_df" with your actual object name
dat <- immune_proportions_df

# Create a combined label: "CD4+ T cells_TIGIT+" etc.
dat <- dat %>%
  mutate(feature = paste0(.data[[celltype_col]], "_", .data[[state_col]]))

message("Samples: ", n_distinct(dat[[sample_col]]))
message("Treatment groups:")
print(
  dat %>%
    distinct(.data[[sample_col]], .data[[treatment_col]]) %>%
    count(.data[[treatment_col]])
)
message("Features: ", n_distinct(dat$feature))

# Check freq is on 0-100 scale or 0-1 scale and normalize to 0-1
if (max(dat[[freq_col]], na.rm = TRUE) > 1) {
  message("freq appears to be 0-100 scale — dividing by 100")
  dat[[freq_col]] <- dat[[freq_col]] / 100
}

# =============================================================================
# STEP 2: Reshape to wide (samples x features) and CLR transform
# =============================================================================
message("\n=== STEP 2: Reshaping and CLR transform ===")

wide_df <- dat %>%
  select(all_of(c(sample_col, treatment_col, freq_col)), feature) %>%
  pivot_wider(names_from  = feature,
              values_from = all_of(freq_col),
              values_fn   = mean,       # average if any duplicates remain
              values_fill = 0)

feature_cols <- setdiff(colnames(wide_df), c(sample_col, treatment_col))
message("Features in matrix: ", length(feature_cols))

# CLR transform: log(x / geometric_mean) per sample
clr_transform <- function(wide_df, sample_col, treatment_col, pseudo) {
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

clr_df <- clr_transform(wide_df, sample_col, treatment_col, pseudocount)
clr_df <- wide_df
message("CLR range: [", round(min(as.matrix(clr_df[, feature_cols])), 2),
        ", ", round(max(as.matrix(clr_df[, feature_cols])), 2), "]")

# =============================================================================
# STEP 3: Wilcoxon tests — one per feature per comparison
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
    mutate(FDR        = p.adjust(p_value, method = "BH"),
           group1     = group1,
           group2     = group2,
           comparison = paste0(group1, " vs ", group2),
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
  message("None — showing top 3 per comparison by p-value:")
  print(all_results %>% group_by(comparison) %>%
          slice_min(p_value, n = 3) %>%
          select(comparison, feature, p_value, FDR, effect_size))
}

write.csv(all_results,
          file.path(out_dir, "wilcoxon_results.csv"), row.names = FALSE)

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

pdf(file.path(out_dir, "01_effect_size_heatmap.pdf"), width = 8, height = 12)
draw(
  Heatmap(
    es_mat,
    name             = "Effect size\n(rank-biserial r)",
    col              = colorRamp2(c(-zlim, 0, zlim),
                                  c("#2166AC", "white", "#B2182B")),
    cluster_rows     = TRUE,
    cluster_columns  = FALSE,
    row_names_gp     = gpar(fontsize = 8),
    column_names_gp  = gpar(fontsize = 10, fontface = "bold"),
    column_names_rot = 30,
    na_col           = "grey90",
    border           = TRUE,
    column_title     = paste0("Immune cell state vs treatment\n",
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
  res <- all_results %>% filter(comparison == comp)
  grp2 <- strsplit(comp, " vs ")[[1]][2]
  
  # Split feature label for cleaner display (cell_type\ncell_state)
  res <- res %>%
    mutate(display_label = str_replace(feature, "_", "\n"))
  
  p <- ggplot(res, aes(x = effect_size, y = -log10(p_value),
                       color = significant, label = display_label)) +
    geom_point(size = 2.5, alpha = 0.8) +
    geom_text_repel(data = filter(res, significant | p_value < 0.1),
                    size = 2.8, max.overlaps = 20, show.legend = FALSE) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed",
               color = "grey50") +
    scale_color_manual(values = c("TRUE" = "#E41A1C", "FALSE" = "grey60"),
                       labels = c("TRUE" = paste0("FDR<", fdr_threshold),
                                  "FALSE" = "NS"),
                       name = NULL) +
    labs(title    = comp,
         subtitle = paste0("Positive effect = higher in ", grp2),
         x = "Effect size (rank-biserial r)",
         y = "-log10(p-value)") +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom")
  print(p)
}
dev.off()
message("Saved: 02_volcano_plots.pdf")

# =============================================================================
# STEP 6: Boxplots for top results
# =============================================================================
message("\n=== STEP 6: Boxplots ===")

clr_long <- clr_df %>%
  pivot_longer(cols = all_of(feature_cols),
               names_to = "feature", values_to = "clr_value")

pdf(file.path(out_dir, "03_boxplots.pdf"), width = 14, height = 8)
for (comp in map_chr(comparisons, ~ paste0(.x[1], " vs ", .x[2]))) {
  grps    <- strsplit(comp, " vs ")[[1]]
  res_sub <- all_results %>% filter(comparison == comp)
  
  # Show significant results, or top 8 by p-value if none significant
  plot_feats <- if (any(res_sub$significant)) {
    res_sub %>% filter(significant) %>% pull(feature)
  } else {
    res_sub %>% 
      # slice_min(p_value, n = 10) %>% 
      pull(feature)
  }
  
  plot_df <- clr_long %>%
    filter(feature %in% plot_feats,
           .data[[treatment_col]] %in% grps) %>%
    left_join(res_sub %>% select(feature, FDR, effect_size, p_value),
              by = "feature") %>%
    mutate(
      facet_label = paste0(
        str_replace(feature, "_", "\n"),
        "\nr=", round(effect_size, 2),
        ", p=", signif(p_value, 2), ", FDR=", signif(FDR, 2)
        
      ),
      grp = factor(.data[[treatment_col]], levels = grps)
    )
  
  p <- ggplot(plot_df, aes(x = grp, y = clr_value, fill = grp)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
    geom_jitter(width = 0.15, size = 2.5, alpha = 0.8) +
    facet_wrap(~ facet_label, scales = "free_y", ncol = 4) +
    scale_fill_manual(values = group_colors[grps], name = NULL) +
    labs(title = comp, x = NULL, y = "CLR-transformed proportion") +
    theme_bw(base_size = 11) +
    theme(legend.position  = "none",
          strip.background = element_rect(fill = "grey92"),
          strip.text       = element_text(size = 8))
  print(p)
}
dev.off()
message("Saved: 03_boxplots.pdf")

# =============================================================================
# STEP 7: PCA
# =============================================================================
message("\n=== STEP 7: PCA ===")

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
  labs(title = "PCA: immune cell state composition (CLR)",
       x = paste0("PC1 (", round(var_exp[1], 1), "%)"),
       y = paste0("PC2 (", round(var_exp[2], 1), "%)")) +
  theme_bw(base_size = 12)

ggsave(file.path(out_dir, "04_pca.pdf"), p_pca, width = 8, height = 6)
message("Saved: 04_pca.pdf")

# =============================================================================
# STEP 8: Summary
# =============================================================================
summary_table <- all_results %>%
  group_by(comparison) %>%
  summarise(n_tested      = n(),
            n_significant = sum(significant, na.rm = TRUE),
            top_feature   = feature[which.min(p_value)],
            top_p         = round(min(p_value, na.rm = TRUE), 4),
            top_FDR       = round(FDR[which.min(p_value)], 4),
            top_effect    = round(effect_size[which.min(p_value)], 3),
            .groups = "drop")

message("\n=== Summary ===")
print(summary_table)
write.csv(summary_table,
          file.path(out_dir, "results_summary.csv"), row.names = FALSE)
write.csv(all_results,
          file.path(out_dir, "wilcoxon_results_full.csv"), row.names = FALSE)

message("\n=== Done === Output: ", out_dir)
message("01 heatmap | 02 volcano | 03 boxplots | 04 PCA")