source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/immune_runs_sclc_only_wo_ido1"
plotDirectory <- "figures/analysis_figures/immune_runs_sclc_only_wo_ido1"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)

################################################################################
# Settings: pick the immune clusters to show
################################################################################
single_cluster     <- 3          # one immune cluster shown on its own
highlight_clusters <- c(3, 10)    # any set of immune clusters, shown together (e.g. c(1, 4, 6))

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

# immune_clusters <- c(4, 5)     # change to c(2, 3, 6)  to use those clusters instead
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
# Combine and rank samples by CTC contribution
################################################################################
plot_df <- inner_join(cd16_freq_df, ctc_df, by = "collection_id")

sample_order <- ctc_df$collection_id[ctc_df$collection_id %in% plot_df$collection_id]
plot_df$collection_id <- factor(plot_df$collection_id, levels = sample_order)
plot_df$group <- factor(plot_df$group, levels = c("cd16_neg", "cd16_pos"))   # CD16+ at the bottom

message("Samples plotted: ", length(sample_order), " of ", nrow(ctc_df), " with CTCs")

################################################################################
# Contribution of each sample to any set of immune clusters
################################################################################
# Bar panel: percent of all cells in the chosen immune cluster(s) that come from
# each sample, in the same sample order as the other panels
immune_cluster_panel <- function(clusters, fill) {
  contribution_df <- colData(immune) %>%
    as.data.frame() %>%
    filter(as.character(cluster1) %in% as.character(clusters)) %>%
    mutate(collection_id = gsub("MDA-", "", collection_id)) %>%
    count(collection_id, name = "n_cells") %>%
    mutate(percent_of_clusters = 100 * n_cells / sum(n_cells))
  
  y_label <- paste0("% of immune\ncluster", ifelse(length(clusters) > 1, "s ", " "),
                    paste(clusters, collapse = "+"))
  
  tibble(collection_id = sample_order) %>%
    left_join(contribution_df, by = "collection_id") %>%
    mutate(percent_of_clusters = replace_na(percent_of_clusters, 0),   # 0 if a sample has none
           collection_id       = factor(collection_id, levels = sample_order)) %>%
    ggplot(aes(x = collection_id, y = percent_of_clusters)) +
    geom_col(fill = fill, width = 0.8) +
    labs(x = NULL, y = y_label) +
    theme_classic(base_size = 11) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
}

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

p_immune_single    <- immune_cluster_panel(single_cluster,     fill = "#2A9D8F")
p_immune_highlight <- immune_cluster_panel(highlight_clusters, fill = "#264653")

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
# Same figure with the single immune cluster added on top
################################################################################
p_final_single <- plot_grid(p_immune_single, p_non_ctc, p_ctc, p_stack, ncol = 1,
                            align = "v", axis = "lr", rel_heights = c(1, 1, 1, 2.2))

p_final_single

# ggsave("figures/cd16_vs_ctc_contribution_with_immune_cluster.pdf", p_final_single, width = 9, height = 8.5)

################################################################################
# Same figure with the chosen set of immune clusters added on top
################################################################################
p_final_highlight <- plot_grid(p_immune_highlight, p_immune_single, p_non_ctc, p_ctc, p_stack,
                               ncol = 1, align = "v", axis = "lr",
                               rel_heights = c(1, 1, 1, 1, 2.2))

p_final_highlight

ggsave(glue("{plotDirectory}/cd16_vs_ctc_contribution_with_immune_clusters.pdf"), p_final_highlight, width = 9, height = 10)

################################################################################
################################################################################