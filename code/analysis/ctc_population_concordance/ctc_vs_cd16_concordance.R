library(SingleCellExperiment)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggsignif)

set.seed(42)

################################################################################
# Settings
################################################################################
markers <- c("CD45", "NEUROD1", "PDL1", "TWIST1", "DLL3", "VIMENTIN", "CD44",
             "ECAD", "MUC1", "PRB", "CD24", "POU2F3", "ASCL1")

markers <- c("CD45", "NEUROD1", "PDL1", "TWIST1", "DLL3", "VIMENTIN", "CD44",
              "MUC1", "PRB", "CD24", "POU2F3", "ASCL1")

cd16_cutoff <- 3.488845   # arcsinh CD16 value separating CD16+ from CD16-
min_cells   <- 2          # minimum cells per sample x group
n_boot      <- 2000
out_dir     <- "figures/integration/cd16_validation"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

################################################################################
# Read in CTCs
################################################################################
# ctcs <- readRDS("data/processed_data/sclc_analysis/cytof_objects/ctcs_with_subtype.rds")

cancer_enriched <- readRDS("data/processed_data/sclc_analysis/cytof_objects/cancer_enriched_with_clusters.rds")

#Subset to clusters with known CTC marker profiles
# ctcs <- cancer_enriched[,cancer_enriched$Ccluster2 %in% c(2,4,5,6,7,8)] # preprint clusters

ctcs <- cancer_enriched[,cancer_enriched$cluster2 %in% c(1,3)] # preprint clusters

################################################################################
# Read in immune runs and subset to cluster 4 and 5
################################################################################
immune <- readRDS("data/processed_data/immune_analysis/cytof_objects/immune_sclc_samples_with_clusters.rds")

immune <- immune[, immune$cluster1 %in% c(4, 5)]

################################################################################
# Add group metadata
################################################################################
# CD16+ / CD16- by CD16 cutoff (looked up before marker names are cleaned)
immune$group <- ifelse(assay(immune, "exprs")["CD16", ] > cd16_cutoff, "cd16_pos", "cd16_neg")
ctcs$group   <- "ctcs"

rownames(ctcs)   <- cleanup_marker_names(rownames(ctcs))
rownames(immune) <- cleanup_marker_names(rownames(immune))

# Use only the markers present in both panels
use_markers <- Reduce(intersect, list(markers, rownames(ctcs), rownames(immune)))
message("Markers used (", length(use_markers), "): ", paste(use_markers, collapse = ", "))
message("Requested but not shared: ", paste(setdiff(markers, use_markers), collapse = ", "))

################################################################################
# Median expression per sample x group x marker
################################################################################
# Pull the needed values straight from each object (no need to merge SCEs)
cell_table <- function(sce) {
  data.frame(collection_id = gsub("MDA-", "", sce$collection_id),
             group         = sce$group,
             t(assay(sce, "exprs")[use_markers, , drop = FALSE]),
             check.names = FALSE)
}

med <- bind_rows(cell_table(ctcs), cell_table(immune)) %>%
  group_by(collection_id, group) %>%
  filter(n() >= min_cells) %>%                         # drop poorly sampled groups
  summarise(across(all_of(use_markers), ~ median(.x, na.rm = TRUE)), .groups = "drop")

# Keep samples that have all three groups
complete_samples <- med %>%
  count(collection_id) %>%
  filter(n == 3) %>%
  pull(collection_id)

med <- filter(med, collection_id %in% complete_samples)
message("Samples with CTCs, CD16+ and CD16- cells: ", length(complete_samples))

# One row per sample x marker, one column per group
wide <- med %>%
  pivot_longer(all_of(use_markers), names_to = "antigen", values_to = "median_expr") %>%
  pivot_wider(names_from = group, values_from = median_expr)

################################################################################
# Remove marker baselines
################################################################################
# Some markers are high in every group, which inflates r for all groups.
# So z-score each marker using all of its values (samples and groups pooled).
wide_z <- wide %>%
  group_by(antigen) %>%
  mutate(mu = mean(c(ctcs, cd16_pos, cd16_neg)),
         s  = sd(c(ctcs, cd16_pos, cd16_neg))) %>%
  ungroup() %>%
  mutate(across(c(ctcs, cd16_pos, cd16_neg), ~ (.x - mu) / s))

################################################################################
# Per-sample correlation of the CTC profile with each group
################################################################################
per_sample <- wide_z %>%
  group_by(collection_id) %>%
  summarise(n_markers    = n(),
            r_cd16_pos   = cor(ctcs, cd16_pos, method = "spearman"),
            r_cd16_neg   = cor(ctcs, cd16_neg, method = "spearman"),
            r_pos_vs_neg = cor(cd16_pos, cd16_neg, method = "spearman"),  # sanity check
            .groups = "drop") %>%
  mutate(diff = r_cd16_neg - r_cd16_pos)               # > 0: CTCs closer to CD16-

################################################################################
# Bootstrap over samples for the mean difference + paired test
################################################################################
p_wilcox <- wilcox.test(per_sample$r_cd16_neg, per_sample$r_cd16_pos, paired = TRUE)$p.value
boot     <- replicate(n_boot, mean(sample(per_sample$diff, replace = TRUE)))
ci       <- quantile(boot, c(0.025, 0.975))

message(sprintf("Mean r: CTC~CD16- = %.2f, CTC~CD16+ = %.2f",
                mean(per_sample$r_cd16_neg), mean(per_sample$r_cd16_pos)))
message(sprintf("Mean difference (CD16- minus CD16+) = %.2f [95%% CI %.2f, %.2f], paired Wilcoxon p = %.3g",
                mean(per_sample$diff), ci[1], ci[2], p_wilcox))
message(sprintf("CD16+ vs CD16- profile correlation (mean) = %.2f  (high = shared markers have little power)",
                mean(per_sample$r_pos_vs_neg)))

################################################################################
# Plot correlation values
################################################################################
plot_df <- per_sample %>%
  pivot_longer(c(r_cd16_pos, r_cd16_neg), names_to = "cluster", values_to = "r") %>%
  mutate(cluster = recode(cluster, r_cd16_pos = "CD16+", r_cd16_neg = "CD16-"))

p_label <- ifelse(p_wilcox < 0.001, "p < 0.001", paste0("p = ", signif(p_wilcox, 2)))

p <- ggplot(plot_df, aes(x = cluster, y = r)) +
  geom_line(aes(group = collection_id), color = "grey70") +
  geom_boxplot(aes(fill = cluster, color = cluster), width = 0.3,
               outlier.shape = NA, alpha = 0.4) +
  geom_point(aes(color = cluster), size = 2) +
  geom_signif(comparisons = list(c("CD16+", "CD16-")),
              annotations = p_label,                   # same p-value as reported above
              y_position  = max(plot_df$r) + 0.05,
              tip_length = 0, textsize = 4, color = "black") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  labs(x = NULL, y = "Spearman r with CTC profile", fill = "", color = "") +
  theme_classic()

p

ggsave(file.path(out_dir, "ctc_concordance_boxplot.pdf"), p, width = 6, height = 4.5)
write.csv(per_sample, file.path(out_dir, "concordance_per_sample.csv"), row.names = FALSE)

################################################################################
# Scatter plots: CTC profile vs each immune group, one panel per sample
################################################################################
# Each point is a marker (z-scored median). The dashed line is y = x; the solid
# lines are linear fits (shown for the trend; r in the label is Spearman).
scatter_df <- wide_z %>%
  pivot_longer(c(cd16_pos, cd16_neg), names_to = "cluster", values_to = "z_group") %>%
  mutate(cluster = recode(cluster, cd16_pos = "CD16+", cd16_neg = "CD16-"))

# Spearman r labels (from plot_df above), stacked in the corner of each panel
r_labels <- plot_df %>%
  mutate(label = sprintf("%s: r = %.2f", cluster, r),
         vpos  = ifelse(cluster == "CD16+", 1.5, 3))

p_scatter <- ggplot(scatter_df, aes(x = ctcs, y = z_group, color = cluster)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey60") +
  geom_point(size = 1.8, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.6) +
  geom_text(data = r_labels,
            aes(x = -Inf, y = Inf, label = label, vjust = vpos, color = cluster),
            hjust = -0.1, size = 3, inherit.aes = FALSE, show.legend = FALSE) +
  facet_wrap(~ collection_id, ncol = 4) +
  labs(x = "CTC marker median (z-score)", y = "Immune group marker median (z-score)",
       color = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", strip.background = element_blank())

# p_scatter

ggsave(file.path(out_dir, "ctc_concordance_scatter_per_sample.pdf"), p_scatter,
       width = 11, height = 3 * ceiling(nrow(per_sample) / 4))

################################################################################
################################################################################