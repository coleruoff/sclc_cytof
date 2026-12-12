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

min_cells <- 2          # minimum cells per sample x group
n_boot    <- 2000
out_dir   <- "figures/integration/cd16_validation"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

################################################################################
# Read in CTCs
################################################################################
ctcs <- readRDS("data/processed_data/sclc_analysis/cytof_objects/ctcs_with_subtype.rds")

################################################################################
# Read in immune runs and subset to cluster 4 and 5
################################################################################
immune <- readRDS("data/processed_data/immune_analysis/cytof_objects/immune_sclc_samples_with_clusters.rds")

immune <- immune[, immune$cluster1 %in% c(2,3,6)]

################################################################################
# Add group metadata
################################################################################
# Groups are the immune clusters themselves (no CD16 cutoff)
immune$group <- paste0("cluster", as.character(immune$cluster1))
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
message("Samples with CTCs, cluster 4 and cluster 5 cells: ", length(complete_samples))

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
  mutate(mu = mean(c(ctcs, cluster4, cluster5)),
         s  = sd(c(ctcs, cluster4, cluster5))) %>%
  ungroup() %>%
  mutate(across(c(ctcs, cluster4, cluster5), ~ (.x - mu) / s))

################################################################################
# Per-sample correlation of the CTC profile with each cluster
################################################################################
per_sample <- wide_z %>%
  group_by(collection_id) %>%
  summarise(n_markers    = n(),
            r_cluster4   = cor(ctcs, cluster4, method = "spearman"),
            r_cluster5   = cor(ctcs, cluster5, method = "spearman"),
            r_4_vs_5     = cor(cluster4, cluster5, method = "spearman"),  # sanity check
            .groups = "drop") %>%
  mutate(diff = r_cluster5 - r_cluster4)               # > 0: CTCs closer to cluster 5

################################################################################
# Bootstrap over samples for the mean difference + paired test
################################################################################
p_wilcox <- wilcox.test(per_sample$r_cluster5, per_sample$r_cluster4, paired = TRUE)$p.value
boot     <- replicate(n_boot, mean(sample(per_sample$diff, replace = TRUE)))
ci       <- quantile(boot, c(0.025, 0.975))

message(sprintf("Mean r: CTC~cluster 5 = %.2f, CTC~cluster 4 = %.2f",
                mean(per_sample$r_cluster5), mean(per_sample$r_cluster4)))
message(sprintf("Mean difference (cluster 5 minus cluster 4) = %.2f [95%% CI %.2f, %.2f], paired Wilcoxon p = %.3g",
                mean(per_sample$diff), ci[1], ci[2], p_wilcox))
message(sprintf("Cluster 4 vs cluster 5 profile correlation (mean) = %.2f  (high = shared markers have little power)",
                mean(per_sample$r_4_vs_5)))

################################################################################
# Plot correlation values
################################################################################
plot_df <- per_sample %>%
  pivot_longer(c(r_cluster4, r_cluster5), names_to = "cluster", values_to = "r") %>%
  mutate(cluster = recode(cluster, r_cluster4 = "Cluster 4", r_cluster5 = "Cluster 5"))

p_label <- ifelse(p_wilcox < 0.001, "p < 0.001", paste0("p = ", signif(p_wilcox, 2)))

p <- ggplot(plot_df, aes(x = cluster, y = r)) +
  geom_line(aes(group = collection_id), color = "grey70") +
  geom_boxplot(aes(fill = cluster, color = cluster), width = 0.3,
               outlier.shape = NA, alpha = 0.4) +
  geom_point(aes(color = cluster), size = 2) +
  geom_signif(comparisons = list(c("Cluster 4", "Cluster 5")),
              annotations = p_label,                   # same p-value as reported above
              y_position  = max(plot_df$r) + 0.05,
              tip_length = 0, textsize = 4, color = "black") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  labs(x = NULL, y = "Spearman r with CTC profile", fill = "", color = "") +
  theme_classic()

p

ggsave(file.path(out_dir, "ctc_vs_cluster_concordance_boxplot.pdf"), p, width = 6, height = 4.5)
write.csv(per_sample, file.path(out_dir, "concordance_per_sample_clusters.csv"), row.names = FALSE)

################################################################################
# Scatter plots: CTC profile vs each immune cluster, one panel per sample
################################################################################
# Each point is a marker (z-scored median). The dashed line is y = x; the solid
# lines are linear fits (shown for the trend; r in the label is Spearman).
scatter_df <- wide_z %>%
  pivot_longer(c(cluster4, cluster5), names_to = "cluster", values_to = "z_group") %>%
  mutate(cluster = recode(cluster, cluster4 = "Cluster 4", cluster5 = "Cluster 5"))

# Spearman r labels (from plot_df above), stacked in the corner of each panel
r_labels <- plot_df %>%
  mutate(label = sprintf("%s: r = %.2f", cluster, r),
         vpos  = ifelse(cluster == "Cluster 4", 1.5, 3))

p_scatter <- ggplot(scatter_df, aes(x = ctcs, y = z_group, color = cluster)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey60") +
  geom_point(size = 1.8, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.6) +
  geom_text(data = r_labels,
            aes(x = -Inf, y = Inf, label = label, vjust = vpos, color = cluster),
            hjust = -0.1, size = 3, inherit.aes = FALSE, show.legend = FALSE) +
  facet_wrap(~ collection_id, ncol = 4) +
  labs(x = "CTC marker median (z-score)", y = "Immune cluster marker median (z-score)",
       color = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", strip.background = element_blank())

# p_scatter

ggsave(file.path(out_dir, "ctc_vs_cluster_scatter_per_sample.pdf"), p_scatter,
       width = 11, height = 3 * ceiling(nrow(per_sample) / 4))

################################################################################
################################################################################