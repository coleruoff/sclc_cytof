preprint_ctcs <- readRDS("data/cytof_objects/ctcs_with_subtype.rds")
immune_ctcs <- readRDS(glue("data/cytof_objects/immune_runs/immune_runs_ctcs_with_subtype.rds"))

rownames(preprint_ctcs) <- cleanup_marker_names(rownames(preprint_ctcs))
rownames(immune_ctcs) <- cleanup_marker_names(rownames(immune_ctcs))

shared_markers <- intersect(rownames(preprint_ctcs),rownames(immune_ctcs))

rowData(preprint_ctcs) <- NULL
rowData(immune_ctcs) <- NULL


colData(preprint_ctcs)$panel <- "panel1"
colData(immune_ctcs)$panel <- "panel2"

common_cols <- intersect(
  colnames(colData(preprint_ctcs)),
  colnames(colData(immune_ctcs))
)

colData(preprint_ctcs) <- colData(preprint_ctcs)[, common_cols]
colData(immune_ctcs) <- colData(immune_ctcs)[, common_cols]

common_cols <- intersect(
  colnames(int_colData(preprint_ctcs)),
  colnames(int_colData(immune_ctcs))
)

int_colData(preprint_ctcs) <- int_colData(preprint_ctcs)[, common_cols]
int_colData(immune_ctcs) <- int_colData(immune_ctcs)[, common_cols]

merged_ctcs <- cbind(preprint_ctcs[shared_markers,],immune_ctcs[shared_markers,])


merged_ctcs$collection_id <- gsub("MDA-","",merged_ctcs$collection_id)

sce_merged <- merged_ctcs

dim(sce_merged)
################################################################################
# ============================================================
# Subtype-level cross-panel marker correlation plots
# ============================================================
# Uses the merged, batch-corrected SCE (sce_merged) from CytoNorm.
# For each subtype, plots panel 1 vs panel 2 median marker expression,
# annotated with Pearson and CCC.
# ============================================================

library(SingleCellExperiment)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)

# ------------------------------------------------------------
# Config
# ------------------------------------------------------------
# Expected: sce_merged with assay "exprs" (arcsinh-transformed)
# and colData columns: panel, subtype, patient_id
EXCLUDE_TFS <- F
TFS <- c("ASCL1", "NEUROD1", "POU2F3")

# ------------------------------------------------------------
# 1. Pull data into long format
# ------------------------------------------------------------
markers <- rownames(sce_merged)
markers <- c("NEUROD1","PDL1","TWIST1","DLL3","VIMENTIN","CD44","ECAD","MUC1","CD24","POU2F3","ASCL1")
if (EXCLUDE_TFS) markers <- setdiff(markers, TFS)

mat <- assay(sce_merged, "exprs")[markers, , drop = FALSE]
cd  <- as.data.frame(colData(sce_merged))

long_df <- as.data.frame(t(as.matrix(mat))) %>%
  mutate(panel   = cd$panel,
         subtype = cd$subtype) %>%
  pivot_longer(cols = all_of(markers),
               names_to = "marker", values_to = "expression")

# ------------------------------------------------------------
# 2. Median expression per (subtype, panel, marker)
# ------------------------------------------------------------
med_df <- long_df %>%
  group_by(subtype, panel, marker) %>%
  summarise(median_expr = median(expression), .groups = "drop") %>%
  pivot_wider(names_from = panel, values_from = median_expr) %>%
  filter(!is.na(panel1), !is.na(panel2))

# ------------------------------------------------------------
# 3. Per-subtype Pearson and CCC
# ------------------------------------------------------------
ccc <- function(x, y) {
  mx <- mean(x); my <- mean(y)
  vx <- var(x);  vy <- var(y)
  cxy <- cov(x, y)
  (2 * cxy) / (vx + vy + (mx - my)^2)
}

# Bootstrap CI for CCC
ccc_bootstrap <- function(x, y, n_boot = 2000, seed = 1) {
  set.seed(seed)
  n <- length(x)
  vals <- replicate(n_boot, {
    idx <- sample.int(n, replace = TRUE)
    ccc(x[idx], y[idx])
  })
  quantile(vals, c(0.025, 0.975), na.rm = TRUE)
}

# Format p-values cleanly
fmt_p <- function(p) {
  if (p < 1e-4) "p < 1e-4"
  else if (p < 1e-3) sprintf("p = %.1e", p)
  else sprintf("p = %.3f", p)
}

stats_df <- med_df %>%
  group_by(subtype) %>%
  summarise(
    pearson    = cor(panel1, panel2),
    pearson_p  = cor.test(panel1, panel2)$p.value,
    # ccc_value  = ccc(panel1, panel2),
    # ccc_lo     = ccc_bootstrap(panel1, panel2)[1],
    # ccc_hi     = ccc_bootstrap(panel1, panel2)[2],
    n_markers  = n(),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(label = sprintf("Pearson r = %.3f  (%s)\n",
                         pearson, fmt_p(pearson_p),
                         
                         n_markers)) %>%
  ungroup()

print(stats_df)

stats_df$pearson_p <- p.adjust(stats_df$pearson_p,method = "BH")

print(stats_df)
# ------------------------------------------------------------
# 4. Plot — one panel per subtype with stats annotation
# ------------------------------------------------------------
# Place the annotation in the upper-left of each facet
annot_df <- med_df %>%
  group_by(subtype) %>%
  summarise(x = min(panel1, na.rm = TRUE),
            y = max(panel2, na.rm = TRUE),
            .groups = "drop") %>%
  left_join(stats_df, by = "subtype")

p <- ggplot(med_df, aes(x = panel1, y = panel2)) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", color = "grey60") +
  geom_point(size = 2.5, alpha = 0.85, color = "black") +
  geom_text_repel(aes(label = marker),
                  size = 3, max.overlaps = 25,
                  segment.alpha = 0.4) +
  geom_text(data = annot_df,
            aes(x = x, y = y, label = label),
            hjust = 0, vjust = 1, size = 3.5,
            fontface = "bold", lineheight = 0.95) +
  facet_wrap(~ subtype, scales = "free") +
  theme_bw(base_size = 12) +
  labs(#title = "Subtype marker expression: SCLC Panel vs Immune Panel",
       # subtitle = "Median arcsinh expression per shared marker. Dashed line = y = x.",
       x = "SCLC Panel Median Expression",
       y = "Immune Panel Median Expression") +
  theme_classic()+
  theme(strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(face = "bold",size=15),
        panel.grid.minor = element_blank())
  
p
ggsave("figures/subtype_correlation_plots.pdf", p, width = 8, height = 8)
ggsave("figures/subtype_correlation_plots.tiff", p, width = 8, height = 8, dpi = 600)
ggsave("figures/subtype_correlation_plots.png", p, width = 11, height = 9, dpi = 300)
ggsave("figures/subtype_correlation_plots.tiff", p, width = 11, height = 9, dpi = 300)

cat("\nWrote subtype_correlation_plots.pdf and .png\n")




panel1_med_mat <- med_df %>% 
  select(subtype,marker,panel1) %>% 
  pivot_wider(id_cols = subtype,names_from = marker,values_from = panel1) %>% 
  column_to_rownames("subtype")


ht1 <- Heatmap(t(scale(panel1_med_mat)),cluster_rows = F,cluster_columns = F)

panel2_med_mat <- med_df %>% 
  select(subtype,marker,panel2) %>% 
  pivot_wider(id_cols = subtype,names_from = marker,values_from = panel2) %>% 
  column_to_rownames("subtype")


ht2 <- Heatmap(t(scale(panel2_med_mat)),cluster_rows = F,cluster_columns = F)
   
ht1+ht2           
        
