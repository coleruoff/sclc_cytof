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

cd16_cutoff <- 3.488845   # arcsinh CD16 value separating CD16+ from CD16- (cluster 4 only)
min_cells   <- 2          # minimum cells per sample x group
n_boot      <- 2000
out_dir     <- "figures/integration/cd16_validation"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Display labels for the three immune groups
lab <- c(c4_pos = "Cluster 4 CD16+", c4_neg = "Cluster 4 CD16-", c5 = "Cluster 5")

################################################################################
# Read in CTCs
################################################################################
ctcs <- readRDS("data/processed_data/sclc_analysis/cytof_objects/ctcs_with_subtype.rds")

################################################################################
# Read in immune runs and subset to cluster 4 and 5
################################################################################
immune <- readRDS("data/processed_data/immune_analysis/cytof_objects/immune_sclc_samples_with_clusters.rds")

immune <- immune[, immune$cluster1 %in% c(4, 5)]

################################################################################
# Add group metadata
################################################################################
# Cluster 4 is split by CD16 cutoff (looked up before marker names are cleaned);
# cluster 5 is kept as one group
cd16_expr <- assay(immune, "exprs")["CD16", ]

immune$group <- case_when(
  immune$cluster1 == 4 & cd16_expr >  cd16_cutoff ~ "c4_pos",
  immune$cluster1 == 4 & cd16_expr <= cd16_cutoff ~ "c4_neg",
  immune$cluster1 == 5                            ~ "c5")

ctcs$group <- "ctcs"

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
  filter(!is.na(group)) %>%
  group_by(collection_id, group) %>%
  filter(n() >= min_cells) %>%                         # drop poorly sampled groups
  summarise(across(all_of(use_markers), ~ median(.x, na.rm = TRUE)), .groups = "drop")

# Keep samples that have all four groups (CTCs + the three immune groups)
complete_samples <- med %>%
  count(collection_id) %>%
  filter(n == 4) %>%
  pull(collection_id)

med <- filter(med, collection_id %in% complete_samples)
message("Samples with CTCs and all three immune groups: ", length(complete_samples))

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
  mutate(mu = mean(c(ctcs, c4_pos, c4_neg, c5)),
         s  = sd(c(ctcs, c4_pos, c4_neg, c5))) %>%
  ungroup() %>%
  mutate(across(c(ctcs, c4_pos, c4_neg, c5), ~ (.x - mu) / s))

################################################################################
# Per-sample correlation of the CTC profile with each immune group
################################################################################
per_sample <- wide_z %>%
  group_by(collection_id) %>%
  summarise(n_markers = n(),
            r_c4_pos  = cor(ctcs, c4_pos, method = "spearman"),
            r_c4_neg  = cor(ctcs, c4_neg, method = "spearman"),
            r_c5      = cor(ctcs, c5,     method = "spearman"),
            # sanity check: how similar are the immune groups to each other?
            r_c4pos_vs_c4neg = cor(c4_pos, c4_neg, method = "spearman"),
            r_c4pos_vs_c5    = cor(c4_pos, c5,     method = "spearman"),
            r_c4neg_vs_c5    = cor(c4_neg, c5,     method = "spearman"),
            .groups = "drop")

################################################################################
# Statistics: overall test, then pairwise paired tests with bootstrap CIs
################################################################################
r_cols <- c("r_c4_pos", "r_c4_neg", "r_c5")

# Overall: do the three correlations differ across samples?
p_friedman <- friedman.test(as.matrix(per_sample[, r_cols]))$p.value
message(sprintf("Friedman test across the three groups: p = %.3g", p_friedman))

# Pairwise: paired Wilcoxon (BH-adjusted) + bootstrap CI over samples
pairs <- list(c("r_c4_pos", "r_c4_neg"), c("r_c4_pos", "r_c5"), c("r_c4_neg", "r_c5"))

pair_stats <- bind_rows(lapply(pairs, function(pr) {
  d    <- per_sample[[pr[1]]] - per_sample[[pr[2]]]
  boot <- replicate(n_boot, mean(sample(d, replace = TRUE)))
  tibble(group1 = lab[sub("r_", "", pr[1])],
         group2 = lab[sub("r_", "", pr[2])],
         mean_diff = mean(d),
         ci_low  = quantile(boot, 0.025),
         ci_high = quantile(boot, 0.975),
         p = wilcox.test(per_sample[[pr[1]]], per_sample[[pr[2]]], paired = TRUE)$p.value)
})) %>%
  mutate(p_adj = p.adjust(p, method = "BH"))

print(as.data.frame(pair_stats), digits = 3)

message(sprintf("Mean r with CTCs: %s = %.2f | %s = %.2f | %s = %.2f",
                lab["c4_pos"], mean(per_sample$r_c4_pos),
                lab["c4_neg"], mean(per_sample$r_c4_neg),
                lab["c5"],     mean(per_sample$r_c5)))
message(sprintf("Mean r between immune groups (high = shared markers have little power): c4+ vs c4- = %.2f | c4+ vs c5 = %.2f | c4- vs c5 = %.2f",
                mean(per_sample$r_c4pos_vs_c4neg), mean(per_sample$r_c4pos_vs_c5),
                mean(per_sample$r_c4neg_vs_c5)))

################################################################################
# Plot correlation values
################################################################################
plot_df <- per_sample %>%
  pivot_longer(all_of(r_cols), names_to = "cluster", values_to = "r") %>%
  mutate(cluster = factor(lab[sub("r_", "", cluster)], levels = lab))

fmt_p <- function(p) ifelse(p < 0.001, "p.adj < 0.001", paste0("p.adj = ", signif(p, 2)))

# Stack the three brackets above the data
rng   <- diff(range(plot_df$r))
y_pos <- max(plot_df$r) + rng * c(0.06, 0.16, 0.26)

p <- ggplot(plot_df, aes(x = cluster, y = r)) +
  geom_line(aes(group = collection_id), color = "grey70") +
  geom_boxplot(aes(fill = cluster, color = cluster), width = 0.3,
               outlier.shape = NA, alpha = 0.4) +
  geom_point(aes(color = cluster), size = 2) +
  geom_signif(comparisons = lapply(seq_len(nrow(pair_stats)),
                                   function(i) c(pair_stats$group1[i], pair_stats$group2[i])),
              annotations = fmt_p(pair_stats$p_adj),    # BH-adjusted paired Wilcoxon
              y_position  = y_pos,
              tip_length = 0, textsize = 3.5, color = "black") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) +
  labs(x = NULL, y = "Spearman r with CTC profile", fill = "", color = "") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

p

ggsave(file.path(out_dir, "ctc_vs_three_groups_boxplot.pdf"), p, width = 6, height = 5)
write.csv(per_sample, file.path(out_dir, "concordance_per_sample_three_groups.csv"), row.names = FALSE)
write.csv(pair_stats, file.path(out_dir, "concordance_pairwise_stats_three_groups.csv"), row.names = FALSE)

################################################################################
# Scatter plots: CTC profile vs each immune group, one panel per sample
################################################################################
# Each point is a marker (z-scored median). The dashed line is y = x; the solid
# lines are linear fits (shown for the trend; r in the label is Spearman).
scatter_df <- wide_z %>%
  pivot_longer(c(c4_pos, c4_neg, c5), names_to = "cluster", values_to = "z_group") %>%
  mutate(cluster = factor(lab[cluster], levels = lab))

# Spearman r labels (from plot_df above), stacked in the corner of each panel
r_labels <- plot_df %>%
  mutate(label = sprintf("%s: r = %.2f", cluster, r),
         vpos  = c(1.5, 3, 4.5)[as.integer(cluster)])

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

p_scatter

ggsave(file.path(out_dir, "ctc_vs_three_groups_scatter_per_sample.pdf"), p_scatter,
       width = 11, height = 3 * ceiling(nrow(per_sample) / 4))

################################################################################
################################################################################