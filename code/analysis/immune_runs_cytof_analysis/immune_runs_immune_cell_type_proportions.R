sce <- readRDS(glue("data/cytof_objects/immune_runs/immune_runs_object.rds"))








# Reorder factors
colData(sce)$condition <- factor(colData(sce)$condition, levels=c("normal", "cancer"))
sce@metadata$experiment_info$condition <- factor(sce@metadata$experiment_info$condition, levels=c("normal", "cancer"))

################################################################################
# Remove clustering markers that are not in SCE object
################################################################################

markers_to_use <- c("ASCL1", "NeuroD1", "POU2F3", "E-Cad", "EpCAM","MUC-1","Vimentin","p-YAP1",
                      "KI67", "SSTR2","HLA-DR","TIGIT","IDO1", "DLL3","PDL1",
                      "CD8a",  "CD14", "CD44", "CD38", "CD24", "CD3", "CD4", "CD11b", "CD33", "CD16","TWIST1")

markers_to_use <- cleanup_marker_names(markers_to_use) 

markers_to_remove <- markers_to_use[which(!markers_to_use %in% rownames(sce))]

if(length(markers_to_remove)>0){
  message(glue("{length(markers_to_remove)} CLUSTER_MARKERS not in all CyTOF runs."))
  
  markers_to_remove <- paste(markers_to_remove,collapse = " ")
  
  message(glue("Removing {markers_to_remove} from CLUSTER_MARKERS"))
  
  markers_to_use <- markers_to_use[which(markers_to_use %in% rownames(sce))]
}

cat(markers_to_use,"\n")
cat(nrow(sce),"\n")
cat(ncol(sce),"\n")

################################################################################
# Cluster cells using FlowSOM then run UMAP
################################################################################

sce <- CATALYST::cluster(sce, features = markers_to_use,
                         xdim = 10, ydim = 10, maxK = 20, seed = 42)

sce <- runDR(sce, "UMAP", cells = 5e3, features = markers_to_use)

sce@metadata$delta_area

colData(sce)$cluster1 <- cluster_ids(sce, glue("meta14"))


plotDR(sce, color_by = "cluster1")
plotDR(sce, color_by = "HLADR",facet_by = "cluster1")

plotDR(sce, color_by = "CD14",facet_by = "cluster1")

plotDR(sce, color_by = "CD3")


CD4_t_cells <- 1
CD8_t_cells <- 6
NK_cells <- 8
b_cells <- 11
macrophages <- 5



#######
lineage_markers <- c("CD3", "CD4", "CD8A", "CD14", "CD16",
                     "CD11B", "CD33", "HLADR", "CD38", "CD44",
                     "CD24", "TIGIT", "PDL1", "IDO1", "KI67")

# Keep only those present in the data
lineage_markers <- intersect(lineage_markers, rownames(sce))
cat("Clustering on:", paste(lineage_markers, collapse = ", "), "\n")

# ------------------------------------------------------------
# 2. FlowSOM clustering
# ------------------------------------------------------------
# Build a flowFrame from the arcsinh-transformed assay
expr_mat <- t(as.matrix(assay(sce, "exprs")[lineage_markers, ]))
colnames(expr_mat) <- lineage_markers
ff <- flowFrame(expr_mat)

set.seed(42)
fsom <- FlowSOM(
  ff,
  colsToUse = lineage_markers,
  xdim = 10, ydim = 10,         # 100 SOM nodes
  nClus = 20,                    # collapse to 20 metaclusters
  scale = FALSE,                 # already arcsinh-transformed
  seed = 42
)

# Per-cell cluster assignment
sce$cluster <- as.character(GetMetaclusters(fsom))
cat("Cluster sizes:\n"); print(table(sce$cluster))

# ------------------------------------------------------------
# 3. Median expression per cluster — the basis for annotation
# ------------------------------------------------------------
all_markers <- rownames(sce)
all_markers <- intersect(CLUSTER1_MARKERS,rownames(sce))

cluster_medians <- as.data.frame(t(as.matrix(assay(sce, "exprs")))) %>%
  mutate(cluster = sce$cluster) %>%
  group_by(cluster) %>%
  summarise(across(all_of(all_markers), median), .groups = "drop")

# ------------------------------------------------------------
# 4. Score each cluster against canonical immune phenotypes
# ------------------------------------------------------------
# Each phenotype is a list of markers that should be +, -, or low
# Positivity is determined per-marker using the 60th percentile across
# clusters as the threshold (relative ranking is more robust than
# absolute cutoffs for CyTOF).
#
# You can edit / extend this list to match your biology of interest.

phenotypes <- list(
  
  # ---- T cells -------------------------------------------------
  "CD4 T helper" = list(
    pos = c("CD3", "CD4"),
    neg = c("CD8a", "CD16", "CD14", "CD33", "CD11b", "HLA-DR")
  ),
  
  "CD4 T helper (HLA-DR+)" = list(
    pos = c("CD3", "CD4", "HLA-DR"),
    neg = c("CD16", "CD14", "CD33", "CD11b")
  ),
  
  "CD8 T effector" = list(
    pos = c("CD3", "CD8a"),
    neg = c("CD4", "CD16", "CD14", "CD33", "CD11b", "HLA-DR")
  ),
  
  "CD8 T effector (HLA-DR+)" = list(
    pos = c("CD3", "CD8a", "HLA-DR"),
    neg = c("CD16", "CD14", "CD33", "CD11b")
  ),
  
  "DN T (gd-like)" = list(
    pos = c("CD3"),
    neg = c("CD4", "CD8a", "CD16", "CD14", "CD33", "CD11b", "HLA-DR")
  ),
  
  "T (CD4/CD8 unresolved)" = list(
    pos = c("CD3"),
    neg = c("CD16", "CD14", "CD33", "CD11b", "HLA-DR")
  ),
  
  # ---- NK cells ------------------------------------------------
  "NK (CD16+ CD11b+)" = list(
    pos = c("CD16", "CD11b"),
    neg = c("CD3", "CD4", "CD8a", "CD14", "HLA-DR")
  ),
  
  "NK (CD16-)" = list(
    pos = c(),
    neg = c("CD3", "CD4", "CD8a", "CD14", "CD11b", "HLA-DR")
  ),
  
  "NK CD16-dim" = list(
    pos = c("CD11b"),
    neg = c("CD3", "CD4", "CD14", "CD33")
  ),
  
  # ---- Myeloid -------------------------------------------------
  "M-MDSC (CD33+ CD11b-)" = list(
    pos = c("CD33"),
    neg = c("CD3", "CD8a", "CD16", "CD11b")
  ),
  
  "M-MDSC (CD14+ CD33+ CD11b+ HLA-DR+)" = list(
    pos = c("CD14", "CD33", "CD11b", "HLA-DR"),
    neg = c("CD3")
  ),
  
  # ---- B cells -------------------------------------------------
  "B cell" = list(
    pos = c("HLA-DR"),
    neg = c("CD3", "CD4", "CD8a", "CD16", "CD14", "CD33", "CD11b")
  ),
  
  "B cell (CD4-)" = list(
    pos = c("HLA-DR"),
    neg = c("CD3", "CD8a", "CD16", "CD14", "CD33", "CD11b")
  ),
  
  # ---- Dendritic cells ----------------------------------------
  "DC-like" = list(
    pos = c("CD33", "HLA-DR"),
    neg = c("CD3", "CD8a", "CD16", "CD11b")
  )
)

# Determine "positive" thresholds: use 60th percentile across clusters per marker
thresholds <- apply(cluster_medians[, all_markers], 2, function(x) quantile(x, 0.60))

score_cluster <- function(cluster_row, phenotype, thresholds) {
  pos_score <- if (length(phenotype$pos) > 0) {
    mean(sapply(phenotype$pos, function(m) {
      if (!m %in% names(cluster_row)) return(0)
      as.numeric(cluster_row[[m]] >= thresholds[m])
    }))
  } else 1
  
  neg_score <- if (length(phenotype$neg) > 0) {
    mean(sapply(phenotype$neg, function(m) {
      if (!m %in% names(cluster_row)) return(0)
      as.numeric(cluster_row[[m]] <  thresholds[m])
    }))
  } else 1
  
  # Combined: both positive and negative criteria must be met
  (pos_score + neg_score) / 2
}

score_mat <- sapply(names(phenotypes), function(pname) {
  apply(cluster_medians, 1, function(r) {
    score_cluster(as.list(r), phenotypes[[pname]], thresholds)
  })
})
rownames(score_mat) <- cluster_medians$cluster

# Best-matching phenotype per cluster
best_match <- apply(score_mat, 1, function(s) {
  names(which.max(s))
})
best_score <- apply(score_mat, 1, max)

annotation_df <- data.frame(
  cluster = cluster_medians$cluster,
  n_cells = as.numeric(table(sce$cluster)[cluster_medians$cluster]),
  best_match = best_match,
  match_score = round(best_score, 2),
  second_best = sapply(seq_len(nrow(score_mat)), function(i) {
    s <- sort(score_mat[i, ], decreasing = TRUE)
    paste0(names(s)[2], " (", round(s[2], 2), ")")
  })
)
annotation_df <- annotation_df %>% arrange(desc(n_cells))

cat("\nCluster annotations:\n")
print(annotation_df)
write.csv(annotation_df, "cluster_annotations.csv", row.names = FALSE)

# ------------------------------------------------------------
# 5. Heatmap of cluster medians for manual verification
# ------------------------------------------------------------
# Z-score across clusters per marker for visualization
hm_mat <- as.matrix(cluster_medians[, all_markers])
rownames(hm_mat) <- cluster_medians$cluster
hm_mat_z <- scale(hm_mat)  # z-score per marker

# Annotate rows with the best-match label
row_annot <- data.frame(
  cell_type = best_match,
  n_cells   = annotation_df$n_cells[match(rownames(hm_mat_z), annotation_df$cluster)]
)
rownames(row_annot) <- cluster_medians$cluster

pdf("immune_cluster_heatmap.pdf", width = 12, height = 10)
pheatmap(hm_mat_z,
         annotation_row = row_annot,
         labels_row = paste0(rownames(hm_mat_z), " (", row_annot$cell_type, ")"),
         color = colorRampPalette(c("steelblue", "white", "firebrick"))(50),
         breaks = seq(-3, 3, length.out = 51),
         cluster_cols = T,
         cluster_rows = T,
         main = "Cluster median expression (z-scored per marker)")
dev.off()

# ------------------------------------------------------------
# 6. Score heatmap — visualize how confidently each cluster
#    matches each candidate phenotype
# ------------------------------------------------------------
pdf("phenotype_score_heatmap.pdf", width = 10, height = 8)
pheatmap(score_mat,
         color = colorRampPalette(c("white", "steelblue", "navy"))(50),
         display_numbers = TRUE, number_format = "%.2f",
         cluster_rows = TRUE, cluster_cols = TRUE,
         main = "Phenotype match scores per cluster (1 = perfect match)")
dev.off()

# ------------------------------------------------------------
# 7. Save annotated SCE
# ------------------------------------------------------------
sce$cell_type <- best_match[as.character(sce$cluster)]
# saveRDS(sce, "sce_annotated.rds")

cat("\nOutputs:\n",
    "  cluster_annotations.csv\n",
    "  immune_cluster_heatmap.pdf\n",
    "  phenotype_score_heatmap.pdf\n",
    "  sce_annotated.rds\n")


long_patients <- colData(sce) %>% 
  as.data.frame() %>% 
  count(patient_id,sample_num) %>% 
  count(patient_id) %>% 
  filter(n>1) %>% 
  pull(patient_id)


plot_df <- colData(sce) %>% 
  as.data.frame() %>% 
  filter(patient_id %in% long_patients) %>% 
  count(patient_id,sample_num,cell_type) %>% 
  group_by(patient_id,sample_num) %>% 
  mutate(total=sum(n)) %>% 
  mutate(freq = n/total)


ggplot(plot_df)+
  geom_col(aes(x=sample_num,y=freq,fill=cell_type))+
  facet_wrap(~patient_id, scales="free_x")


df_renumbered <- plot_df %>%
  select(patient_id,sample_num) %>% 
  distinct() %>% 
  group_by(patient_id) %>%
  arrange(sample_num, .by_group = TRUE) %>%
  mutate(new_sample_id = row_number()) %>%
  ungroup() %>% 
  mutate(sample_id = paste0(patient_id,"-",sample_num)) %>%  
  select(sample_id,new_sample_id)

plot_df2 <- plot_df %>% 
  mutate(sample_id = paste0(patient_id,"-",sample_num)) %>%  
  inner_join(.,df_renumbered)

plot_df2$new_sample_id <- as.character(plot_df2$new_sample_id)

ggboxplot(plot_df2, x="new_sample_id",y="freq",fill="cell_type")+
  facet_wrap(~cell_type)+
  stat_compare_means(comparisons = list(c(1,2),c(2,3),c(1,3)))

ggpaired(plot_df2, x="new_sample_id",y="freq",fill="cell_type",id="patient_id")+
  facet_wrap(~cell_type)+
  stat_compare_means(comparisons = list(c(1,2),c(2,3),c(1,3)))








