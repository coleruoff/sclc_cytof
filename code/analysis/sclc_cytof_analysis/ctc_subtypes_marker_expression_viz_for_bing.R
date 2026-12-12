source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/sclc_cytof_analysis"
plotDirectory <- "figures/analysis_figures/sclc_cytof_analysis/for_bing"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)

####################################################################################
# CONFIG
####################################################################################

subtype_colors <- c("A"="#DD4B33", "N"="#F1FAEE", "P"="#A8DADC", "I"="#457B9D")

ctcs <- readRDS(glue("{dataDirectory}/cytof_objects/ctcs_with_subtype.rds"))

# samples_to_use <- c("MDA-SC454-1","MDA-SC454-7","MDA-SC501-4","MDA-SC501-6","MDA-SC467-5","MDA-SC487-6","MDA-SC524-1")
samples_to_use <- c("MDA-SC501-4","MDA-SC501-6","MDA-SC487-6","MDA-SC524-1")

# markers_to_use <- readRDS(glue("{dataDirectory}/state_markers.rds"))
markers_to_use <- c("ASCL1","NeuroD1","DLL3","POU2F3","p-YAP","CD44","Vimentin")

####################################################################################
# Create heatmap
####################################################################################
# heatmap_mat <- create_expression_heatmap(ctcs[,colData(ctcs)$collection_id %in% samples_to_use],markers = markers_to_use,group = "collection_id")
heatmap_mat <- create_expression_heatmap(ctcs,markers = markers_to_use,group = "collection_id")

col_fun = colorRamp2(c(-3, -1, 0, 1, 3), 
                     c("#313695",  # deep blue
                       "#74add1",  # light blue
                       "#f7f7f7",  # white (center, 0)
                       "#f46d43",  # light red
                       "#a50026"))

# heatmap_mat <- heatmap_mat[samples_to_use,]
heatmap_mat <- heatmap_mat[,markers_to_use]

ht <- Heatmap(t(heatmap_mat),
              # column_names_rot = 0,
              col = col_fun,
              cluster_columns = F, cluster_rows=F, column_title = "",column_names_centered = T,
              row_names_gp = gpar(fontsize = 10),column_names_gp = gpar(fontsize = 10),
              heatmap_legend_param = list(
                title = "   Scaled\nExpression",      
                title_gp = gpar(fontsize = 8), 
                labels_gp = gpar(fontsize = 6),
                legend_height = unit(3, "cm"),
                grid_width = unit(.5,"cm")))

ht
pdf(glue("{plotDirectory}/ctc_marker_expression_heatmap.pdf"), width=10,height=6)
draw(ht)
dev.off()


ctcs[,colData(ctcs)$collection_id %in% samples_to_use] %>% 
  colData() %>% 
  as.data.frame() %>% 
  count(collection_id)
################################################################################
# Plot unscaled median expression
################################################################################
heatmap_mat <- create_expression_heatmap(ctcs[,colData(ctcs)$collection_id %in% samples_to_use],markers = markers_to_use,group = "collection_id",scale = F)

col_fun = colorRamp2(c(0, 1, 3), 
                     c(  # light blue
                       "#f7f7f7",  # white (center, 0)
                       "#f46d43",  # light red
                       "#a50026"))




ht <- Heatmap(t(heatmap_mat),
              column_names_rot = 0,
              col = col_fun,
              cluster_columns = F,
              cluster_rows = F,
              column_title = "",
              column_names_centered = T,
              row_names_gp = gpar(fontsize = 10),
              column_names_gp = gpar(fontsize = 10),
              heatmap_legend_param = list(
                title = "   Median\nExpression",
                title_gp = gpar(fontsize = 8),
                labels_gp = gpar(fontsize = 6),
                legend_height = unit(3, "cm"),
                grid_width = unit(.5, "cm")
              ),
              cell_fun = function(j, i, x, y, width, height, fill) {
                grid.text(sprintf("%.2f", t(heatmap_mat)[i, j]),
                          x, y,
                          gp = gpar(fontsize = 7))
              })


ht
################################################################################
# Plot subtype proportion barplots
####################################################################################
plot_df <- colData(ctcs) %>% 
  as.data.frame() %>% 
  filter(collection_id %in% samples_to_use) %>% 
  count(collection_id,subtype) %>% 
  group_by(collection_id) %>% 
  mutate(total=sum(n)) %>% 
  mutate(freq=n/total*100)

plot_df$subtype[plot_df$subtype=="Mes"] <- "I"

plot_df$subtype <- factor(plot_df$subtype, levels=c("A","N","P","I"))

plot_df$collection_id <- factor(plot_df$collection_id, levels=samples_to_use)

subtype_order <- c("A", "N", "P", "I")
n_subtypes    <- length(subtype_order)

run_fisher_equal <- function(sample_id, df, subtype_order) {
  
  sample_counts <- df %>%
    filter(collection_id == sample_id)
  
  total <- sum(sample_counts$n)
  expected_per_subtype <- total / n_subtypes  # e.g. 13/4 = 3.25 each
  
  map_dfr(subtype_order, function(st) {
    
    obs_i   <- sample_counts$n[sample_counts$subtype == st]
    obs_rest <- total - obs_i
    if (length(obs_i) == 0) obs_i <- 0
    
    # Expected under equal proportions
    exp_i    <- expected_per_subtype
    exp_rest <- total - exp_i
    
    tbl <- matrix(c(obs_i,    obs_rest,
                    exp_i,    exp_rest),
                  nrow = 2,
                  dimnames = list(
                    c("observed", "expected"),
                    c("subtype_i", "rest")
                  ))
    
    ft <- fisher.test(tbl)
    
    data.frame(
      collection_id = sample_id,
      subtype       = st,
      n_subtype     = obs_i,
      n_total       = total,
      prop_observed = round(obs_i / max(total, 1), 3),
      prop_expected = round(1 / n_subtypes, 3),
      or            = as.numeric(ft$estimate),
      ci_lower      = ft$conf.int[1],
      ci_upper      = ft$conf.int[2],
      pval          = ft$p.value
    )
  })
}

all_samples <- unfactor(unique(plot_df$collection_id))

# debugonce(run_fisher_equal)

results <- map_dfr(all_samples,
                   ~ run_fisher_equal(.x, plot_df, subtype_order)) %>%
  group_by(subtype) %>%
  mutate(padj = p.adjust(pval, method = "BH")) %>%
  ungroup() %>%
  mutate(signif = case_when(
    padj < 0.001 ~ "***",
    padj < 0.01  ~ "**",
    padj < 0.05  ~ "*",
    TRUE         ~ "ns"
  )) %>%
  arrange(subtype, padj)

print(results)


plot_df <- inner_join(plot_df,results,by=c("collection_id","subtype")) %>% 
  select(collection_id,subtype,n,freq,signif)


plot_df$collection_id <- factor(plot_df$collection_id, levels=samples_to_use)
ggplot(plot_df, aes(x = collection_id, y = freq, fill = subtype)) +
  geom_col(position = position_dodge(width = 0.9), width = 0.85) +
  geom_text(aes(label = signif),
            position = position_dodge(width = 0.9),
            vjust = -0.4, size = 4, fontface = "bold") +
  scale_fill_manual(values = subtype_colors) +
  labs(x = NULL, y = "Frequency (%)", fill = "Subtype") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10))



p <- ggplot(plot_df, aes(x = collection_id, y = freq, fill = subtype)) +
  geom_col(aes(x=collection_id,y=freq,fill=subtype),position = 'dodge',color="gray20")+
  geom_text(aes(label = signif),
            position = position_dodge(width = 0.9),
            vjust = -0.4, size = 4, fontface = "bold") +
  # geom_text(aes(label = glue("n = {n}")),
  #           position = position_dodge(width = 0.9),
  #           vjust = 1, size = 4, fontface = "bold") +
  scale_fill_manual(values = subtype_colors)+
  theme_classic()+
  labs(x="Sample",
       y="Percentage",
       fill="Subtype")+
  theme(axis.text.x = element_text(size=14, angle=0,hjust=.5,vjust=0),
        axis.text.y = element_text(size=16),
        axis.title = element_text(size=14),
        legend.title = element_text(size=20),
        legend.text = element_text(size=18),
        strip.text = element_text(size=20))

p
pdf(glue("{plotDirectory}/ctc_subtype_barplots.pdf"), width=10,height=6)
print(p)
dev.off()

################################################################################
# Plot marker distribution of each patient separately
################################################################################
# Patients to plot (use unique(ctcs$collection_id) for all of them)
patients_to_plot <- samples_to_use

# Unscaled (arcsinh) expression of every cell, with the same subtype names as the barplot
distribution_df <- data.frame(collection_id = ctcs$collection_id,
                              subtype = ctcs$subtype,
                              t(assay(ctcs, "exprs")[markers_to_use,]),
                              check.names = FALSE) %>%
  filter(collection_id %in% patients_to_plot) %>%
  mutate(subtype = ifelse(subtype == "Mes", "I", subtype)) %>%
  pivot_longer(all_of(markers_to_use), names_to = "antigen", values_to = "expression") %>%
  mutate(antigen = factor(antigen, levels = markers_to_use),
         subtype = factor(subtype, levels = c("A", "N", "P", "I")))

# One page per patient: a panel for each marker, with the cells split by subtype
pdf(glue("{plotDirectory}/ctc_marker_distributions_by_patient.pdf"),
    width = 14, height = 3 * ceiling(length(markers_to_use) / 4))

for(curr_patient in patients_to_plot){
  
  p <- distribution_df %>% 
    filter(collection_id == curr_patient) %>% 
    ggplot(aes(x = subtype, y = expression, fill = subtype)) +
    geom_violin(scale = "width", color = "grey30", linewidth = 0.3) +     # outline keeps the light fills visible
    geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", linewidth = 0.3) +
    scale_fill_manual(values = subtype_colors) +
    facet_wrap(~ antigen, scales = "free_y", ncol = 4) +
    labs(title = curr_patient, x = "Subtype", y = "Expression (arcsinh)") +
    theme_classic(base_size = 14) +
    theme(legend.position = "none", strip.background = element_blank(),
          strip.text = element_text(face = "bold"))
  
  print(p)
  
}

dev.off()


################################################################################
# Check why POU2F3 median is high but few/no cells are called P
################################################################################
highlight_samples <- c("MDA-SC501-4","MDA-SC501-6","MDA-SC487-6","MDA-SC524-1")
tf_markers        <- c("ASCL1", "NeuroD1", "POU2F3")
scale_tfs         <- TRUE     # TRUE = z-score each TF across all cells (what the subtype call used)

highlight_colors <- setNames(c("#E63946", "#F4A261", "#2A9D8F", "#6A4C93"), highlight_samples)

tf_df <- data.frame(collection_id = ctcs$collection_id,
                    subtype = ifelse(ctcs$subtype == "Mes", "I", ctcs$subtype),
                    t(assay(ctcs, "exprs")[tf_markers,]),
                    check.names = FALSE)

if(scale_tfs) tf_df[,tf_markers] <- scale(tf_df[,tf_markers])

axis_label <- ifelse(scale_tfs, "scaled expression", "expression (arcsinh)")

################################################################################
# 1. TF scatter: highlighted samples (one panel each, colored by subtype) over all other cells
################################################################################
plot_tf_scatter <- function(x_marker){
  hl <- filter(tf_df, collection_id %in% highlight_samples) %>% 
    mutate(collection_id = factor(collection_id, levels = highlight_samples))
  
  ggplot(tf_df, aes(x = .data[[x_marker]], y = POU2F3)) +
    geom_point(color = "grey85", size = 0.3) +
    geom_point(data = hl, aes(color = subtype), size = 1) +
    scale_color_manual(values = subtype_colors) +
    facet_wrap(~ collection_id, nrow = 1) +
    labs(x = glue("{x_marker} {axis_label}"), y = glue("POU2F3 {axis_label}"), color = "Subtype") +
    theme_classic(base_size = 12) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
}

p_scatter <- plot_grid(plot_tf_scatter("NeuroD1"), plot_tf_scatter("ASCL1"), ncol = 1)
p_scatter

ggsave(glue("{plotDirectory}/highlighted_samples_tf_scatter.pdf"), p_scatter, width = 14, height = 8)

################################################################################
# 2. TF distribution in every sample, ordered by median POU2F3
################################################################################
sample_order <- tf_df %>% 
  group_by(collection_id) %>% 
  summarise(median_pou2f3 = median(POU2F3)) %>% 
  arrange(median_pou2f3) %>% 
  pull(collection_id)

tf_long <- tf_df %>% 
  pivot_longer(all_of(tf_markers), names_to = "marker", values_to = "expression") %>% 
  mutate(collection_id = factor(collection_id, levels = sample_order),
         marker = factor(marker, levels = tf_markers),
         box_fill = ifelse(collection_id %in% highlight_samples, as.character(collection_id), "other"))

p_distribution <- ggplot(tf_long, aes(x = collection_id, y = expression, fill = box_fill)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.3) +
  scale_fill_manual(values = c(highlight_colors, other = "grey80"), breaks = highlight_samples, name = NULL) +
  facet_wrap(~ marker, ncol = 1, scales = "free_y") +
  labs(x = NULL, y = stringr::str_to_sentence(axis_label)) +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
        strip.background = element_blank(), strip.text = element_text(face = "bold"))

p_distribution

ggsave(glue("{plotDirectory}/tf_distribution_by_sample.pdf"), p_distribution, width = 14, height = 8)

################################################################################
# 3. Subtype composition of the highlighted samples next to their median POU2F3
################################################################################
p_composition <- tf_df %>% 
  filter(collection_id %in% highlight_samples) %>% 
  count(collection_id, subtype) %>% 
  group_by(collection_id) %>% 
  mutate(percent = 100 * n / sum(n)) %>% 
  ungroup() %>% 
  ggplot(aes(x = factor(collection_id, levels = highlight_samples), y = percent, fill = subtype)) +
  geom_col(color = "grey30", linewidth = 0.3) +
  scale_fill_manual(values = subtype_colors) +
  labs(x = NULL, y = "% of CTCs", fill = "Subtype") +
  theme_classic(base_size = 14)

p_composition

ggsave(glue("{plotDirectory}/highlighted_samples_subtype_composition.pdf"), p_composition, width = 6, height = 5)

################################################################################
# 4. Median expression heatmap scaled across ALL samples (highlighted samples in color)
################################################################################
heatmap_mat <- create_expression_heatmap(ctcs, markers = markers_to_use, group = "collection_id")
heatmap_mat <- heatmap_mat[,markers_to_use]

col_fun_scaled <- colorRamp2(c(-3, -1, 0, 1, 3), 
                             c("#313695", "#74add1", "#f7f7f7", "#f46d43", "#a50026"))

ordered_samples <- rownames(heatmap_mat)[order(heatmap_mat[,"POU2F3"])]

ht <- Heatmap(t(heatmap_mat),
              col = col_fun_scaled,
              cluster_columns = F, cluster_rows = F,
              column_order = order(heatmap_mat[,"POU2F3"]),      # samples ordered by POU2F3
              column_names_rot = 90,
              column_names_gp = gpar(fontsize = 8, 
                                     fontface = ifelse(ordered_samples %in% highlight_samples, "bold", "plain"),
                                     col = ifelse(ordered_samples %in% highlight_samples, 
                                                  highlight_colors[ordered_samples], "black")),
              row_names_gp = gpar(fontsize = 10),
              heatmap_legend_param = list(
                title = "   Scaled\nExpression",
                title_gp = gpar(fontsize = 8),
                labels_gp = gpar(fontsize = 6),
                legend_height = unit(3, "cm"),
                grid_width = unit(.5, "cm")))

ht

pdf(glue("{plotDirectory}/ctc_marker_expression_heatmap_all_samples.pdf"), width = 14, height = 5)
draw(ht)
dev.off

################################################################################
# 5. Per cell: is POU2F3 ever the highest TF? (POU2F3 minus the max of the other TFs)
################################################################################
tf_df <- tf_df %>% 
  mutate(pou2f3_minus_other = POU2F3 - pmax(ASCL1, NeuroD1),
         top_tf = c("ASCL1", "NeuroD1", "POU2F3")[max.col(cbind(ASCL1, NeuroD1, POU2F3))])

diff_summary <- tf_df %>% 
  filter(collection_id %in% highlight_samples) %>% 
  group_by(collection_id) %>% 
  summarise(median_pou2f3 = round(median(POU2F3), 2),
            percent_pou2f3_top = round(100 * mean(pou2f3_minus_other > 0), 1)) %>% 
  mutate(label = glue("median POU2F3 = {median_pou2f3}\n{percent_pou2f3_top}% of cells POU2F3-high"),
         collection_id = factor(collection_id, levels = highlight_samples))

p_diff <- tf_df %>% 
  filter(collection_id %in% highlight_samples) %>% 
  mutate(collection_id = factor(collection_id, levels = highlight_samples)) %>% 
  ggplot(aes(x = pou2f3_minus_other, fill = collection_id)) +
  # geom_histogram(bins = 50, color = "grey30", linewidth = 0.2) +
  geom_histogram(bins = 30, color = "grey30", linewidth = 0.2) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_text(data = diff_summary, aes(x = Inf, y = Inf, label = label), 
            hjust = 1.05, vjust = 1.2, size = 3, inherit.aes = FALSE) +
  scale_fill_manual(values = highlight_colors, guide = "none") +
  facet_wrap(~ collection_id, nrow = 1, scales = "free_y") +
  labs(x = "POU2F3 - max(ASCL1, NeuroD1)  (scaled)\n<0 = another TF is higher", y = "Cells") +
  theme_classic(base_size = 12) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))

p_diff

ggsave(glue("{plotDirectory}/highlighted_samples_pou2f3_vs_other_tfs.pdf"), p_diff, width = 14, height = 4)

################################################################################
# 6. POU2F3 in each highlighted sample vs all other cells, and vs the max of the other TFs
################################################################################
all_cells_median_pou2f3 <- median(tf_df$POU2F3)

hl_df <- tf_df %>% 
  filter(collection_id %in% highlight_samples) %>% 
  mutate(collection_id = factor(collection_id, levels = highlight_samples),
         other_tf_max = pmax(ASCL1, NeuroD1))

# each patient's median POU2F3
patient_medians <- hl_df %>% 
  group_by(collection_id) %>% 
  summarise(median_pou2f3 = median(POU2F3))

# reference: POU2F3 in all cells, repeated in every panel
reference_df <- tf_df %>% 
  select(POU2F3) %>% 
  tidyr::crossing(collection_id = factor(highlight_samples, levels = highlight_samples))

p_pou2f3_all_cells <- ggplot() +
  geom_density(data = reference_df, aes(x = POU2F3), fill = "grey85", color = NA) +
  geom_density(data = hl_df, aes(x = POU2F3, fill = collection_id), alpha = 0.7, color = "grey30") +
  geom_density(data = hl_df, aes(x = other_tf_max), fill = NA, color = "black", linewidth = 0.8) +
  geom_vline(xintercept = all_cells_median_pou2f3, linetype = "dashed", color = "grey40") +    # median of all cells
  geom_vline(data = patient_medians, aes(xintercept = median_pou2f3), linewidth = 1) +          # median of each patient
  geom_text(data = patient_medians, aes(x = median_pou2f3, y = Inf, label = round(median_pou2f3, 2)),
            hjust = -0.2, vjust = 1.5, size = 3.5) +
  scale_fill_manual(values = highlight_colors, guide = "none") +
  facet_wrap(~ collection_id, nrow = 4) +
  labs(x = glue("{axis_label}\ncolor = POU2F3 in sample | black line = max(ASCL1, NeuroD1) in sample | grey = POU2F3 in all cells\ndashed = median POU2F3 of all cells | solid = median POU2F3 of that sample"),
       y = "Density") +
  theme_classic(base_size = 12) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))

p_pou2f3_all_cells

ggsave(glue("{plotDirectory}/highlighted_samples_pou2f3_all_cells.pdf"), p_pou2f3_all_cells, width = 7, height = 10)

################################################################################
# 7. Distribution of each TF in each highlighted sample, with median lines
################################################################################
marker_colors      <- c(ASCL1 = "#F4A261", NeuroD1 = "#2A9D8F", POU2F3 = "#E76F9A")   # fill
marker_colors_dark <- c(ASCL1 = "#A8541A", NeuroD1 = "#145C54", POU2F3 = "#9B2354")   # median line (darker shade)

hl_long <- tf_df %>% 
  filter(collection_id %in% highlight_samples) %>% 
  pivot_longer(all_of(tf_markers), names_to = "marker", values_to = "expression") %>% 
  mutate(collection_id = factor(collection_id, levels = highlight_samples),
         marker = factor(marker, levels = tf_markers))

marker_medians <- hl_long %>% 
  group_by(collection_id, marker) %>% 
  summarise(median_expression = median(expression), .groups = "drop")

p_markers <- ggplot(hl_long, aes(x = expression, fill = marker, color = marker)) +
  geom_density(alpha = 0.45, linewidth = 0.5) +
  geom_vline(data = marker_medians, aes(xintercept = median_expression, color = marker), linewidth = 1) +
  scale_fill_manual(values = marker_colors, name = "Marker") +
  scale_color_manual(values = marker_colors_dark, guide = "none") +      # outlines and median lines in the darker shade
  facet_wrap(~ collection_id, nrow = 4) +
  labs(x = axis_label, y = "Density") +
  theme_classic(base_size = 12) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))

p_markers

ggsave(glue("{plotDirectory}/highlighted_samples_tf_densities.pdf"), p_markers, width = 7, height = 10)

################################################################################
# 8. Per-cell paired lines across the TFs (each line = one cell)
################################################################################
max_cells_per_sample <- 500     # subsample for readability; set to Inf to plot all cells

set.seed(1)
paired_df <- tf_df %>% 
  mutate(cell = row_number()) %>% 
  filter(collection_id %in% highlight_samples) %>% 
  group_by(collection_id) %>% 
  slice_sample(n = max_cells_per_sample, replace = FALSE) %>%      # samples smaller than the cap keep all cells
  ungroup() %>% 
  pivot_longer(all_of(tf_markers), names_to = "marker", values_to = "expression") %>% 
  mutate(collection_id = factor(collection_id, levels = highlight_samples),
         marker = factor(marker, levels = tf_markers))

paired_medians <- paired_df %>% 
  group_by(collection_id, marker) %>% 
  summarise(expression = median(expression), .groups = "drop")

p_paired <- ggplot(paired_df, aes(x = marker, y = expression)) +
  geom_line(aes(group = cell, color = subtype), alpha = 0.15, linewidth = 0.3) +
  geom_line(data = paired_medians, aes(group = 1), color = "black", linewidth = 1.2) +
  geom_point(data = paired_medians, color = "black", size = 3) +
  scale_color_manual(values = subtype_colors, name = "Called subtype") +
  guides(color = guide_legend(override.aes = list(alpha = 1, linewidth = 1))) +
  facet_wrap(~ collection_id, nrow = 1) +
  labs(x = NULL, y = stringr::str_to_sentence(axis_label)) +
  theme_classic(base_size = 12) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))

p_paired

ggsave(glue("{plotDirectory}/highlighted_samples_tf_paired_lines.pdf"), p_paired, width = 14, height = 5)