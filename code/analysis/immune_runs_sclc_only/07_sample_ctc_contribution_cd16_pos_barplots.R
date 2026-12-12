source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/immune_runs_sclc_only"
plotDirectory <- "figures/analysis_figures/immune_runs_sclc_only"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)

################################################################################
# Read in CTCs and non-CTCs
################################################################################
cancer_enriched <- readRDS("data/processed_data/sclc_analysis/cytof_objects/cancer_enriched_with_clusters.rds")

# Subset to clusters with known CTC marker profiles
ctcs <- cancer_enriched[, cancer_enriched$cluster2 %in% c(2, 4, 5, 6, 7, 8)] # preprint clusters

# Non-CTC clusters
non_ctcs <- cancer_enriched[, cancer_enriched$cluster2 %in% c(1, 3)]

################################################################################
# Read in immune runs and subset to the CTC-like immune clusters
################################################################################
immune <- readRDS(glue("{dataDirectory}/cytof_objects/immune_sclc_samples_with_clusters.rds"))

# immune_clusters <- c(4, 5)     # change to c(2, 3, 6) to use those clusters instead
# immune <- immune[, immune$cluster1 %in% immune_clusters]

colData(immune) %>%
  as.data.frame() %>%
  count(collection_id)
################################################################################
# Add group metadata
################################################################################
# CD16+ / CD16- by CD16 cutoff
cd16_cutoff <- 3.488845
immune$group <- ifelse(assay(immune, "exprs")["CD16", ] > cd16_cutoff, "cd16_pos", "cd16_neg")

################################################################################
# Percent of CD16+ and CD16- cells in each sample
################################################################################
cd16_freq_df <- colData(immune) %>%
  as.data.frame() %>%
  mutate(collection_id = gsub("MDA-", "", collection_id)) %>%
  count(collection_id, group) %>%
  complete(collection_id, group = c("cd16_pos", "cd16_neg"), fill = list(n = 0)) %>%   # 0 if a sample has none
  group_by(collection_id) %>%
  mutate(n_immune = sum(n),
         percent   = 100 * n / n_immune) %>%
  ungroup()

################################################################################
# Contribution of each sample to the total CTCs
################################################################################
ctc_df <- colData(ctcs) %>%
  as.data.frame() %>%
  mutate(collection_id = gsub("MDA-", "", collection_id)) %>%
  count(collection_id, name = "n_ctcs") %>%
  mutate(ctc_percent = 100 * n_ctcs / sum(n_ctcs)) %>%
  arrange(desc(n_ctcs))

################################################################################
# Contribution of each sample to the total non-CTCs (clusters 1 and 3)
################################################################################
non_ctc_df <- colData(non_ctcs) %>%
  as.data.frame() %>%
  mutate(collection_id = gsub("MDA-", "", collection_id)) %>%
  count(collection_id, name = "n_non_ctcs") %>%
  mutate(non_ctc_percent = 100 * n_non_ctcs / sum(n_non_ctcs))

################################################################################
# Contribution of each sample to immune cluster 2
################################################################################
immune_c2_df <- colData(immune) %>%
  as.data.frame() %>%
  filter(as.character(cluster1) == "2") %>%
  mutate(collection_id = gsub("MDA-", "", collection_id)) %>%
  count(collection_id, name = "n_immune_c2") %>%
  mutate(immune_c2_percent = 100 * n_immune_c2 / sum(n_immune_c2))

################################################################################
# Contribution of each sample to immune clusters 2 + 3 together
################################################################################
immune_c23_df <- colData(immune) %>%
  as.data.frame() %>%
  filter(as.character(cluster1) %in% c("2", "3")) %>%
  mutate(collection_id = gsub("MDA-", "", collection_id)) %>%
  count(collection_id, name = "n_immune_c23") %>%
  mutate(immune_c23_percent = 100 * n_immune_c23 / sum(n_immune_c23))

################################################################################
# Combine and rank samples by CTC contribution
################################################################################
plot_df <- inner_join(cd16_freq_df, ctc_df, by = "collection_id")

sample_order <- ctc_df$collection_id[ctc_df$collection_id %in% plot_df$collection_id]
plot_df$collection_id <- factor(plot_df$collection_id, levels = sample_order)
plot_df$group <- factor(plot_df$group, levels = c("cd16_neg", "cd16_pos"))   # CD16+ at the bottom

message("Samples plotted: ", length(sample_order), " of ", nrow(ctc_df), " with CTCs")

################################################################################
# Plot: non-CTC contribution (top), CTC contribution (middle), and CD16+/CD16-
# percent (bottom), all on the same x-axis
################################################################################
p_non_ctc <- tibble(collection_id = sample_order) %>%
  left_join(non_ctc_df, by = "collection_id") %>%
  mutate(non_ctc_percent = replace_na(non_ctc_percent, 0),        # 0 if a sample has no non-CTCs
         collection_id   = factor(collection_id, levels = sample_order)) %>%
  ggplot(aes(x = collection_id, y = non_ctc_percent)) +
  geom_col(fill = "#457B9D", width = 0.8) +
  labs(x = NULL, y = "% of all\nnon-CTCs") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

p_immune_c2 <- tibble(collection_id = sample_order) %>%
  left_join(immune_c2_df, by = "collection_id") %>%
  mutate(immune_c2_percent = replace_na(immune_c2_percent, 0),    # 0 if a sample has no cluster 2 cells
         collection_id     = factor(collection_id, levels = sample_order)) %>%
  ggplot(aes(x = collection_id, y = immune_c2_percent)) +
  geom_col(fill = "#2A9D8F", width = 0.8) +
  labs(x = NULL, y = "% of immune\ncluster 2") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

p_immune_c23 <- tibble(collection_id = sample_order) %>%
  left_join(immune_c23_df, by = "collection_id") %>%
  mutate(immune_c23_percent = replace_na(immune_c23_percent, 0),  # 0 if a sample has no cluster 2/3 cells
         collection_id      = factor(collection_id, levels = sample_order)) %>%
  ggplot(aes(x = collection_id, y = immune_c23_percent)) +
  geom_col(fill = "#264653", width = 0.8) +
  labs(x = NULL, y = "% of immune\nclusters 2+3") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

p_ctc <- ctc_df %>%
  filter(collection_id %in% sample_order) %>%
  mutate(collection_id = factor(collection_id, levels = sample_order)) %>%
  ggplot(aes(x = collection_id, y = ctc_percent)) +
  geom_col(fill = "grey40", width = 0.8) +
  labs(x = NULL, y = "% of all\nCTCs") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

p_stack <- ggplot(plot_df, aes(x = collection_id, y = percent, fill = group)) +
  geom_col(width = 0.8) +
  geom_text(data = distinct(plot_df, collection_id, n_immune),
            aes(x = collection_id, y = 103, label = n_immune),
            inherit.aes = FALSE, size = 2.3, angle = 0) +   # cells behind each bar
  scale_fill_manual(values = c(cd16_pos = "#dd4b33", cd16_neg = "grey75"),
                    labels = c(cd16_pos = "CD16+", cd16_neg = "CD16-"), name = NULL) +
  scale_y_continuous(limits = c(0, 115), breaks = seq(0, 100, 25)) +
  labs(x = "Samples ranked by contribution to total CTCs (highest to lowest)",
       y = "% of CD16+/- Cells") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
        legend.position = "bottom")

p_final <- plot_grid(p_non_ctc, p_ctc, p_stack, ncol = 1, align = "v", axis = "lr",
                     rel_heights = c(1, 1, 2.2))

p_final

# ggsave("figures/cd16_vs_ctc_contribution.pdf", p_final, width = 9, height = 7)

################################################################################
# Same figure with the immune cluster 2 contribution added on top
################################################################################
p_final_c2 <- plot_grid(p_immune_c2, p_non_ctc, p_ctc, p_stack, ncol = 1, align = "v", axis = "lr",
                        rel_heights = c(1, 1, 1, 2.2))

p_final_c2

# ggsave("figures/cd16_vs_ctc_contribution_with_immune_cluster2.pdf", p_final_c2, width = 9, height = 8.5)

# Immune cluster 2 contribution on its own:
# p_immune_c2

################################################################################
# Same figure with immune clusters 2+3 added on top
################################################################################
p_final_c23 <- plot_grid(p_immune_c23, p_immune_c2, p_non_ctc, p_ctc, p_stack, ncol = 1,
                         align = "v", axis = "lr", rel_heights = c(1, 1, 1, 1, 2.2))

p_final_c23

# ggsave("figures/cd16_vs_ctc_contribution_with_immune_clusters.pdf", p_final_c23, width = 9, height = 10)

# Immune clusters 2+3 contribution on its own:
# p_immune_c23

# Stacked barplot only (no contribution panels):
# p_stack


temp <- plot_df %>%
  filter(group=="cd16_pos") %>%
  select(percent,ctc_percent)
cor.test(temp$percent,temp$ctc_percent)

################################################################################
################################################################################