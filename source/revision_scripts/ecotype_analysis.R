# =============================================================================
# CTC subtype + immune cell state correlation networks
# - Ecotypes defined from immune-only nodes
# - Fixed node layout across all samples + stratified by treatment
# - All-by-all correlation heatmaps saved per group
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse); library(igraph); library(ggraph)
  library(tidygraph); library(RColorBrewer); library(cowplot)
  library(ComplexHeatmap); library(circlize)
})

set.seed(42)

# =============================================================================
# CONFIG
# =============================================================================

cor_method       <- "spearman"
cor_threshold    <- 0.3
include_negative <- FALSE
out_dir          <- "figures/treatment_networks"
dir.create(out_dir, showWarnings = FALSE)

# =============================================================================
# STEP 1: Prepare inputs
# =============================================================================
message("=== STEP 1: Preparing data ===")

# --- Subtype proportions ---
ctcs <- readRDS("data/cytof_objects/ctcs_with_subtype.rds")

long_patients <- as.data.frame(ctcs@colData) %>%
  distinct(patient_id, sample_num) %>%
  count(patient_id) %>% filter(n > 1) %>%
  pull(patient_id) %>% as.character()

subtype_proportion_df <- as.data.frame(
  ctcs[, ctcs$patient_id %in% long_patients]@colData
) %>%
  count(patient_id, sample_num, subtype) %>%
  group_by(patient_id, sample_num) %>%
  mutate(freq = n / sum(n) * 100,
         sample_id = paste0(patient_id, "-", sample_num)) %>%
  ungroup() %>%
  complete(sample_id, subtype, fill = list(n = 0)) %>%
  group_by(sample_id) %>%
  mutate(count = max(n[!is.na(patient_id)])) %>%
  filter(!is.na(patient_id)) %>%
  ungroup() %>%
  mutate(across(c(sample_id, patient_id), ~ gsub("MDA-", "", .x))) %>%
  rename(label = subtype) %>%
  mutate(class = "subtype") %>%
  select(patient_id, sample_id, sample_num, class, label, count, freq)

# --- Immune proportions ---
immune_proportions_df <- read.csv(
  "data/immune_cell_type_proportions/proportions_combined_long.csv"
) %>%
  filter(source == "atlas") %>%
  rename(patient_id = patient, sample_id = sample,
         label = cell_type, freq = pct_of_parent, class = parent) %>%
  filter(class != "Total immune cells") %>%
  mutate(sample_num = sapply(sample_id,
                             function(x) strsplit(x, "-")[[1]][2])) %>%
  filter(!grepl("NORMAL", patient_id)) %>%
  select(patient_id, sample_id, sample_num, class, label, count, freq)

# --- Align to common samples ---
common_samples <- intersect(subtype_proportion_df$sample_id,
                            immune_proportions_df$sample_id)
message("Common samples: ", length(common_samples))

prop_df <- bind_rows(
  subtype_proportion_df %>% filter(sample_id %in% common_samples),
  immune_proportions_df %>% filter(sample_id %in% common_samples)
)

# --- Combined freq_mat: samples x all features ---
freq_mat <- prop_df %>%
  mutate(feature = paste0(class, "_", label)) %>%
  select(sample_id, feature, freq) %>%
  complete(sample_id, feature, fill = list(freq = 0)) %>%
  pivot_wider(id_cols = sample_id, names_from = feature,
              values_from = freq) %>%
  column_to_rownames("sample_id")

# --- Immune-only freq_mat (for ecotype detection) ---
immune_features <- immune_proportions_df %>%
  mutate(feature = paste0(class, "_", label)) %>%
  pull(feature) %>% unique()

immune_features <- intersect(immune_features, colnames(freq_mat))
freq_mat_immune <- freq_mat[, immune_features, drop = FALSE]

message("Total features: ", ncol(freq_mat),
        " | Immune-only: ", ncol(freq_mat_immune))

# --- Treatment metadata ---
metadata_df <- read.csv("data/cytof_metadata.csv") %>%
  select(collection_id, treatment_status, tarla) %>%
  rename(sample_id = collection_id) %>%
  distinct() %>%
  mutate(sample_id = gsub("MDA-", "", sample_id)) %>%
  filter(sample_id %in% rownames(freq_mat)) %>%
  distinct(sample_id, .keep_all = TRUE) %>%
  mutate(treatment_status = ifelse(
    !is.na(tarla) & tarla == "post", "post-tarla", treatment_status
  ))

treatment_levels <- unique(metadata_df$treatment_status)
message("Treatment groups:")
print(table(metadata_df$treatment_status))

# =============================================================================
# STEP 2: Helper functions
# =============================================================================

cor_to_edges <- function(cor_mat) {
  as.data.frame(cor_mat) %>%
    rownames_to_column("from") %>%
    pivot_longer(-from, names_to = "to", values_to = "correlation") %>%
    filter(from != to) %>%
    rowwise() %>%
    mutate(pair_key = paste(sort(c(from, to)), collapse = "_")) %>%
    ungroup() %>%
    distinct(pair_key, .keep_all = TRUE) %>%
    select(from, to, correlation)
}

build_graph <- function(freq_sub, all_nodes) {
  cor_mat  <- cor(freq_sub, method = cor_method, use = "pairwise.complete.obs")
  edges_df <- cor_to_edges(cor_mat) %>%
    { if (include_negative) filter(., abs(correlation) >= cor_threshold)
      else filter(., correlation >= cor_threshold) }
  g <- graph_from_data_frame(edges_df, directed = FALSE,
                             vertices = data.frame(name = all_nodes))
  E(g)$weight     <- edges_df$correlation
  E(g)$abs_weight <- abs(edges_df$correlation)
  g
}

plot_network <- function(g, fixed_positions, node_community,
                         ecotype_colors, title_text, subtitle_text) {
  tg  <- as_tbl_graph(g)
  lay <- create_layout(tg, layout = "manual",
                       x = rep(0, vcount(g)), y = rep(0, vcount(g))) %>%
    select(-x, -y) %>%
    left_join(fixed_positions, by = "name") %>%
    { attr(., "graph") <- tg; . }
  lay$community <- node_community[lay$name]
  
  ggraph(lay) +
    { if (ecount(g) > 0)
      geom_edge_link(aes(width = abs_weight, alpha = abs_weight),
                     color = "grey60") } +
    scale_edge_width(range = c(0.3, 3), name = "Correlation\nstrength") +
    scale_edge_alpha(range = c(0.2, 0.85), guide = "none") +
    geom_node_point(aes(color = community), size = 8) +
    geom_node_text(aes(label = name), repel = TRUE, size = 3,
                   max.overlaps = 20, fontface = "bold") +
    scale_color_manual(values = ecotype_colors, name = "Ecotype") +
    theme_graph(base_family = "sans") +
    theme(legend.position = "right") +
    labs(title = title_text, subtitle = subtitle_text) +
    coord_fixed()
}

# Helper: save a ComplexHeatmap correlation heatmap
save_cor_heatmap <- function(freq_sub, title_str, filename) {
  cor_mat <- cor(freq_sub, method = cor_method, use = "pairwise.complete.obs")
  zlim    <- max(abs(cor_mat), na.rm = TRUE)
  
  # Split rows/columns by node_community membership
  row_split <- node_community[rownames(cor_mat)]
  
  pdf(file.path(out_dir, filename),
      width = max(10, ncol(cor_mat) * 0.4 + 4),
      height = max(10, nrow(cor_mat) * 0.4 + 4))
  draw(
    Heatmap(
      cor_mat,
      name             = paste0(cor_method, "\nr"),
      col              = colorRamp2(c(-zlim, 0, zlim),
                                    c("#2166AC", "#f7f7f7", "#B2182B")),
      cluster_rows     = TRUE,
      cluster_columns  = TRUE,
      row_split        = row_split,
      column_split     = row_split,
      row_names_gp     = gpar(fontsize = 7),
      column_names_gp  = gpar(fontsize = 7),
      column_names_rot = 45,
      na_col           = "grey90",
      border           = TRUE,
      column_title     = title_str,
      column_title_gp  = gpar(fontsize = 11, fontface = "bold"),
      row_title_gp     = gpar(fontsize = 9),
      cell_fun = function(j, i, x, y, width, height, fill) {
        if (i == j)
          grid.rect(x, y, width, height,
                    gp = gpar(fill = "grey80", col = NA))
      }
    )
  )
  dev.off()
  message("  Saved heatmap: ", filename)
}

# =============================================================================
# STEP 3: Compute ecotypes from IMMUNE-ONLY nodes
# =============================================================================
message("\n=== STEP 3: Ecotypes from immune-only nodes ===")

g_immune <- build_graph(freq_mat_immune, immune_features)

E(g_immune)$weight_for_clustering <- pmax(E(g_immune)$abs_weight, 1e-6)
community_immune <- cluster_louvain(g_immune,
                                    weights = E(g_immune)$weight_for_clustering)

# Immune-only community assignments
node_community_immune <- setNames(as.character(membership(community_immune)),
                                  V(g_immune)$name)

# Extend to ALL nodes: CTC subtype nodes get community "CTC subtypes"
subtype_features <- setdiff(colnames(freq_mat), immune_features)
node_community_full <- c(
  node_community_immune,
  setNames(rep("CTC subtypes", length(subtype_features)), subtype_features)
)

n_immune_communities <- length(unique(node_community_immune))
message("Immune ecotypes detected: ", n_immune_communities)
message("Ecotype membership:")
print(table(node_community_immune))

# Color palette: immune ecotypes + distinct color for CTC subtypes
immune_ecotype_colors <- setNames(
  brewer.pal(max(3, n_immune_communities), "Set1")[
    seq_len(n_immune_communities)],
  unique(node_community_immune)
)
all_ecotype_colors <- c(immune_ecotype_colors,
                        "CTC subtypes" = "#FFD700")   # gold for CTC nodes

node_community <- node_community_full
ecotype_colors  <- all_ecotype_colors

# =============================================================================
# STEP 4: Reference layout from ALL nodes (immune + CTC)
# =============================================================================
message("\n=== STEP 4: Reference layout ===")

all_nodes   <- colnames(freq_mat)
g_reference <- build_graph(freq_mat, all_nodes)
tg_reference <- as_tbl_graph(g_reference)

set.seed(42)
lw <- pmax(E(g_reference)$abs_weight, 1e-6)
xy <- layout_with_fr(g_reference, weights = lw)

fixed_positions <- create_layout(tg_reference, layout = "manual",
                                 x = xy[, 1], y = xy[, 2]) %>%
  as.data.frame() %>%
  select(name, x, y)

write.csv(fixed_positions, file.path(out_dir, "fixed_node_positions.csv"),
          row.names = FALSE)

# =============================================================================
# STEP 5: All-samples network + heatmap
# =============================================================================
message("\n=== STEP 5: All-samples network ===")

p_all <- plot_network(
  g_reference, fixed_positions, node_community, ecotype_colors,
  title_text    = "Correlation network: all samples",
  subtitle_text = paste0("n = ", nrow(freq_mat), " | r >= ", cor_threshold,
                         " (", cor_method, ")",
                         " | Ecotypes defined from immune nodes only",
                         " | Gold = CTC subtypes")
)
print(p_all)
ggsave(file.path(out_dir, "network_all_samples.pdf"), p_all,
       width = 12, height = 9)

save_cor_heatmap(freq_mat, "All samples — all features",
                 "heatmap_all_samples.pdf")

# =============================================================================
# STEP 6: Treatment-stratified networks + heatmaps
# =============================================================================
message("\n=== STEP 6: Treatment-stratified networks ===")

treatment_graphs <- list()
treatment_plots  <- list()

for (tx in treatment_levels) {
  samples_tx <- metadata_df %>%
    filter(treatment_status == tx) %>% pull(sample_id)
  freq_sub   <- freq_mat[rownames(freq_mat) %in% samples_tx, , drop = FALSE]
  n_tx       <- nrow(freq_sub)
  
  message("  ", tx, ": n = ", n_tx)
  if (n_tx < 4) message("  WARNING: < 4 samples — estimates unstable")
  
  g_tx <- build_graph(freq_sub, all_nodes)
  treatment_graphs[[tx]] <- g_tx
  
  p_tx <- plot_network(
    g_tx, fixed_positions, node_community, ecotype_colors,
    title_text    = tx,
    subtitle_text = paste0("n = ", n_tx, " | r >= ", cor_threshold,
                           " (", cor_method, ")")
  )
  treatment_plots[[tx]] <- p_tx
  
  fname <- paste0("network_", gsub("[^A-Za-z0-9_]", "_", tx), ".pdf")
  ggsave(file.path(out_dir, fname), p_tx, width = 12, height = 9)
  
  save_cor_heatmap(
    freq_sub,
    paste0(tx, " (n=", n_tx, ") — all features"),
    paste0("heatmap_", gsub("[^A-Za-z0-9_]", "_", tx), ".pdf")
  )
}

# =============================================================================
# STEP 7: Summary panel
# =============================================================================
message("\n=== STEP 7: Summary panel ===")

all_panel_plots <- c(
  list(`All samples` = p_all + theme(legend.position = "none")),
  lapply(treatment_plots, function(p) p + theme(legend.position = "none"))
)
shared_legend <- cowplot::get_legend(p_all)

combined_panel <- cowplot::plot_grid(
  cowplot::ggdraw() +
    cowplot::draw_label(
      "CTC subtype + immune cell state correlation networks",
      fontface = "bold", size = 16, x = 0.5, hjust = 0.5),
  cowplot::ggdraw() +
    cowplot::draw_label(
      paste0("Ecotypes from immune nodes only | Node positions fixed",
             " | r >= ", cor_threshold, " (", cor_method, ")"),
      size = 10, x = 0.5, hjust = 0.5),
  cowplot::plot_grid(
    cowplot::plot_grid(plotlist = all_panel_plots, nrow = 1, labels = "AUTO"),
    shared_legend, rel_widths = c(1, 0.12)
  ),
  ncol = 1, rel_heights = c(0.06, 0.04, 1)
)

ggsave(file.path(out_dir, "network_summary_panel.pdf"),
       combined_panel,
       width = 10 * length(all_panel_plots), height = 10)
message("Saved: network_summary_panel.pdf")

# =============================================================================
# STEP 8: Edge comparison table (all pairwise treatment combinations)
# =============================================================================
message("\n=== STEP 8: Edge-level comparisons ===")

get_cors <- function(tx) {
  samps <- metadata_df %>% filter(treatment_status == tx) %>% pull(sample_id)
  cor(freq_mat[rownames(freq_mat) %in% samps, ],
      method = cor_method, use = "pairwise.complete.obs")
}

edge_comparisons <- map_dfr(
  combn(treatment_levels, 2, simplify = FALSE),
  function(pair) {
    cor_to_edges(get_cors(pair[1])) %>% rename(r_g1 = correlation) %>%
      inner_join(
        cor_to_edges(get_cors(pair[2])) %>% rename(r_g2 = correlation),
        by = c("from", "to")
      ) %>%
      mutate(delta_r    = r_g2 - r_g1,
             comparison = paste0(pair[1], " vs ", pair[2]),
             group1 = pair[1], group2 = pair[2])
  }
) %>% arrange(comparison, desc(abs(delta_r)))

write.csv(edge_comparisons,
          file.path(out_dir, "edge_comparison_all_pairs.csv"), row.names = FALSE)

message("Top shifts per comparison:")
print(edge_comparisons %>% group_by(comparison) %>%
        slice_head(n = 3) %>%
        select(comparison, from, to, r_g1, r_g2, delta_r))

message("\n=== Done === Output: ", out_dir)