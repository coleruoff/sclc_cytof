# =============================================================================
# Random forest CTC subtype classifier — Option C
# Train on primary CTCs (all shared markers), select informative features,
# retrain on top markers, apply to secondary CTCs
# =============================================================================
# Inputs:
#   sce_primary   : labelled primary CTCs with colData$CTC_subtype (or $subtype)
#   sce_secondary : unlabelled secondary CTCs
# =============================================================================

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(tidyverse)
  library(ranger)          # fast random forest implementation
  library(ComplexHeatmap)
  library(circlize)
  library(cowplot)
  library(uwot)
})

set.seed(42)

# =============================================================================
# CONFIG
# =============================================================================

subtype_col          <- "subtype"      # colData column in sce_primary
n_top_features       <- 3             # markers to keep after feature selection
n_trees              <- 1000           # RF trees (more = more stable)
confidence_threshold <- 0.5            # min class probability for hard label
oob_subsample        <- TRUE           # use out-of-bag for internal validation

subtype_colors <- c(
  "A"         = "#dd4b33",
  "N"         = "#F1FAEE",
  "P"         = "#A8DADC",
  "Mes"       = "#457B9D",
  "Ambiguous" = "grey70"
)

out_dir <- "rf_ctc_projection"
dir.create(out_dir, showWarnings = FALSE)

# =============================================================================
# STEP 1: Standardize marker names and align datasets
# =============================================================================
message("=== STEP 1: Setup and marker alignment ===")

std <- function(x) str_remove_all(x, "[\\s\\-_\\.]") %>% toupper()

std_sce <- function(s) {
  rownames(s) <- std(rownames(s))
  if ("Marker" %in% colnames(rowData(s)))
    rowData(s)$Marker <- std(rowData(s)$Marker)
  s
}

sce_primary   <- std_sce(sce_primary)
sce_secondary <- std_sce(sce_secondary)

# Known name mismatches — add any others you've found
rename_map <- c(TWIST1 = "TWIST", TMUC1 = "MUC1", PYAP1 = "PYAP")
for (old in names(rename_map)) {
  i <- which(rownames(sce_secondary) == old)
  if (length(i)) rownames(sce_secondary)[i] <- rename_map[old]
}

# Ensure cell IDs exist
if (!length(colnames(sce_primary)))
  colnames(sce_primary)   <- paste0("primary_",   seq_len(ncol(sce_primary)))
if (!length(colnames(sce_secondary)))
  colnames(sce_secondary) <- paste0("secondary_", seq_len(ncol(sce_secondary)))

# All shared markers — train on everything, let RF select
shared_markers <- intersect(rownames(sce_primary), rownames(sce_secondary))
message("Shared markers (", length(shared_markers), "): ",
        paste(sort(shared_markers), collapse = ", "))
stopifnot("Need >= 3 shared markers" = length(shared_markers) >= 3)

labels_primary <- as.character(colData(sce_primary)[[subtype_col]])
subtypes       <- sort(unique(labels_primary))

message("Primary cells:   ", ncol(sce_primary),
        " | Subtypes: ", paste(subtypes, collapse = ", "))
message("Secondary cells: ", ncol(sce_secondary))
message("Cells per subtype (primary):")
print(table(labels_primary))

# Extract expression matrices: cells x markers
expr_primary   <- t(assay(sce_primary[shared_markers, ],   "exprs"))
expr_secondary <- t(assay(sce_secondary[shared_markers, ], "exprs"))

# Replace any NA/Inf with column median (RF cannot handle NA)
impute_mat <- function(mat) {
  for (j in seq_len(ncol(mat))) {
    bad <- !is.finite(mat[, j])
    if (any(bad))
      mat[bad, j] <- median(mat[!bad, j], na.rm = TRUE)
  }
  mat
}

expr_primary   <- impute_mat(expr_primary)
expr_secondary <- impute_mat(expr_secondary)

# =============================================================================
# STEP 2: Train initial RF on ALL shared markers (for feature selection)
# =============================================================================
message("\n=== STEP 2: Initial RF for feature importance ===")

train_df <- as.data.frame(expr_primary) %>%
  mutate(subtype = factor(labels_primary))

rf_full <- ranger(
  subtype ~ .,
  data            = train_df,
  num.trees       = n_trees,
  importance      = "impurity",   # Gini impurity-based importance
  probability     = TRUE,
  oob.error       = TRUE,
  seed            = 42
)

# Out-of-bag classification error (honest estimate of training performance)
oob_preds  <- colnames(rf_full$predictions)[apply(rf_full$predictions, 1, which.max)]
oob_acc    <- mean(oob_preds == labels_primary)
oob_conf   <- table(Predicted = oob_preds, True = labels_primary)

message("OOB accuracy (all markers): ", round(oob_acc * 100, 1), "%")
message("OOB confusion matrix:")
print(oob_conf)

# Feature importance — higher = more useful for classification
importance_df <- data.frame(
  marker     = names(rf_full$variable.importance),
  importance = rf_full$variable.importance
) %>%
  arrange(desc(importance)) %>%
  mutate(rank = row_number(),
         cumulative_pct = cumsum(importance) / sum(importance) * 100)

message("\nFeature importance (top 15):")
print(head(importance_df, 15))

# Plot importance
p_imp <- ggplot(importance_df %>% head(min(20, nrow(importance_df))),
                aes(x = reorder(marker, importance), y = importance,
                    fill = importance)) +
  geom_col() +
  coord_flip() +
  scale_fill_gradient(low = "#C6DBEF", high = "#08519C", guide = "none") +
  labs(title    = "RF feature importance (all shared markers)",
       subtitle  = paste0("OOB accuracy = ", round(oob_acc * 100, 1), "%"),
       x = NULL, y = "Gini importance") +
  theme_bw(base_size = 11)

ggsave(file.path(out_dir, "01_feature_importance_full.pdf"),
       p_imp, width = 7, height = 6)
message("Saved: 01_feature_importance_full.pdf")

# =============================================================================
# STEP 3: Select top N features and assess accuracy vs n_features
# =============================================================================
message("\n=== STEP 3: Feature selection ===")

# Sweep over increasing numbers of top features to find the point of
# diminishing returns in OOB accuracy
n_sweep <- min(length(shared_markers), 20)

acc_by_n <- map_dfr(seq_len(n_sweep), function(n) {
  
  cat(n,"\n")
  top_feats <- importance_df$marker[seq_len(n)]
  
  rf_n <- ranger(
    subtype ~ .,
    data      = train_df[, c(top_feats, "subtype")],
    num.trees = 500,
    seed      = 42
    # no probability = TRUE here — returns factor predictions directly
  )
  
  # For non-probability ranger, predictions is already a factor vector
  data.frame(n_features = n,
             oob_acc    = mean(as.character(rf_n$predictions) == labels_primary))
})

message("OOB accuracy by number of top features:")
print(acc_by_n)

p_acc <- ggplot(acc_by_n, aes(x = n_features, y = oob_acc * 100)) +
  geom_line(linewidth = 1, color = "#2166AC") +
  geom_point(size = 3, color = "#2166AC") +
  geom_vline(xintercept = n_top_features, linetype = "dashed",
             color = "#B2182B") +
  annotate("text", x = n_top_features + 0.3,
           y = min(acc_by_n$oob_acc) * 100 + 1,
           label = paste0("Selected n=", n_top_features),
           hjust = 0, color = "#B2182B", size = 3.5) +
  scale_y_continuous(limits = c(NA, 100)) +
  labs(title    = "OOB accuracy vs number of features",
       subtitle = "Dashed = chosen n_top_features",
       x = "Number of top features",
       y = "OOB accuracy (%)") +
  theme_bw(base_size = 12)

ggsave(file.path(out_dir, "02_accuracy_vs_nfeatures.pdf"),
       p_acc, width = 7, height = 5)
message("Saved: 02_accuracy_vs_nfeatures.pdf")

# Select final feature set
top_markers <- importance_df$marker[seq_len(n_top_features)]
message("\nSelected top ", n_top_features, " markers: ",
        paste(top_markers, collapse = ", "))

# =============================================================================
# STEP 4: Retrain RF on top markers only
# =============================================================================
message("\n=== STEP 4: Final RF on top ", n_top_features, " markers ===")

train_df_top <- train_df[, c(top_markers, "subtype")]

rf_final <- ranger(
  subtype ~ .,
  data        = train_df_top,
  num.trees   = n_trees,
  importance  = "impurity",
  probability = TRUE,
  oob.error   = TRUE,
  seed        = 42
)

oob_preds_final <- colnames(rf_final$predictions)[
  apply(rf_final$predictions, 1, which.max)
]
oob_acc_final <- mean(oob_preds_final == labels_primary)
oob_conf_final <- table(Predicted = oob_preds_final, True = labels_primary)

message("OOB accuracy (top ", n_top_features, " markers): ",
        round(oob_acc_final * 100, 1), "%")
message("OOB confusion matrix:")
print(oob_conf_final)

# Per-subtype OOB accuracy
per_subtype_acc <- map_dfr(subtypes, function(st) {
  idx <- labels_primary == st
  data.frame(
    subtype  = st,
    n_cells  = sum(idx),
    oob_acc  = round(mean(oob_preds_final[idx] == st) * 100, 1)
  )
})
message("Per-subtype OOB accuracy:")
print(per_subtype_acc)

# OOB confusion heatmap
pdf(file.path(out_dir, "03_oob_confusion.pdf"), width = 6, height = 5)
draw(
  Heatmap(
    prop.table(oob_conf_final, margin = 2),   # column = true label
    name             = "Fraction\npredicted",
    col              = colorRamp2(c(0, 0.5, 1),
                                  c("white", "#FDD0A2", "#B2182B")),
    cluster_rows     = FALSE,
    cluster_columns  = FALSE,
    row_names_gp     = gpar(fontsize = 10),
    column_names_gp  = gpar(fontsize = 10),
    cell_fun = function(j, i, x, y, width, height, fill) {
      grid.text(round(prop.table(oob_conf_final, 2)[i, j], 2),
                x, y, gp = gpar(fontsize = 9))
    },
    column_title = paste0("OOB confusion matrix (top ", n_top_features,
                          " markers)\nRows=predicted, Cols=true | ",
                          "OOB acc=", round(oob_acc_final * 100, 1), "%"),
    border = TRUE
  )
)
dev.off()
message("Saved: 03_oob_confusion.pdf")

# =============================================================================
# STEP 5: Apply classifier to secondary CTCs
# =============================================================================
message("\n=== STEP 5: Classifying secondary CTCs ===")

# Restrict secondary to same top markers
# Any top marker absent from secondary gets imputed with primary median
missing_in_secondary <- setdiff(top_markers, rownames(sce_secondary))
if (length(missing_in_secondary) > 0) {
  message("Top markers absent from secondary (will impute with primary median): ",
          paste(missing_in_secondary, collapse = ", "))
}

test_df <- as.data.frame(expr_secondary[, intersect(top_markers,
                                                    colnames(expr_secondary)),
                                        drop = FALSE])

# Add any missing markers as their primary median
for (m in missing_in_secondary) {
  test_df[[m]] <- median(expr_primary[, m], na.rm = TRUE)
}
test_df <- test_df[, top_markers, drop = FALSE]   # ensure correct column order

# Predict class probabilities
rf_pred <- predict(rf_final, data = test_df, type = "response")
prob_mat <- rf_pred$predictions   # cells x subtypes matrix

# Assign label and confidence
assigned_label <- colnames(prob_mat)[apply(prob_mat, 1, which.max)]
confidence     <- apply(prob_mat, 1, max)

# Apply threshold
assigned_subtype <- ifelse(confidence >= confidence_threshold,
                           assigned_label, "Ambiguous")

message("Secondary CTC subtype distribution:")
print(table(assigned_subtype))
message("\nConfidence distribution:")
print(round(quantile(confidence, c(0, 0.1, 0.25, 0.5, 0.75, 0.9, 1)), 3))
message("Ambiguous (< ", confidence_threshold, "): ",
        sum(assigned_subtype == "Ambiguous"), "/", length(assigned_subtype),
        " (", round(mean(assigned_subtype == "Ambiguous") * 100, 1), "%)")

# Store in secondary SCE
colData(sce_secondary)$CTC_subtype_rf   <- assigned_subtype
colData(sce_secondary)$rf_confidence    <- confidence
for (st in colnames(prob_mat))
  colData(sce_secondary)[[paste0("prob_", st)]] <- prob_mat[, st]

# =============================================================================
# STEP 6: Validate — compare marker profiles primary vs secondary
# =============================================================================
message("\n=== STEP 6: Profile validation ===")

subtypes_present <- setdiff(unique(assigned_subtype), "Ambiguous")

get_median_profile <- function(expr_mat, labels, sts, markers) {
  mat <- sapply(sts, function(st) {
    idx <- labels == st & !is.na(labels)
    if (!any(idx)) return(rep(NA_real_, length(markers)))
    colMeans(expr_mat[idx, markers, drop = FALSE], na.rm = TRUE)
  })
  rownames(mat) <- markers
  mat
}

zscore_row <- function(mat) {
  t(apply(mat, 1, function(x) {
    mu <- mean(x, na.rm = TRUE); s <- sd(x, na.rm = TRUE)
    if (is.na(s) || s == 0) return(rep(NA_real_, length(x)))
    (x - mu) / s
  }))
}

# Profile on all shared markers (not just top features)
prof_p <- get_median_profile(expr_primary,   labels_primary,
                             subtypes_present, shared_markers)
prof_s <- get_median_profile(expr_secondary, assigned_subtype,
                             subtypes_present, shared_markers)

cors <- sapply(subtypes_present, function(st)
  cor(prof_p[, st], prof_s[, st], method = "pearson",
      use = "pairwise.complete.obs"))

message("Profile correlations (all shared markers):")
print(round(cors, 3))
message("Mean r = ", round(mean(cors, na.rm = TRUE), 3))

# Heatmap
zp <- zscore_row(prof_p); zs <- zscore_row(prof_s)
colnames(zp) <- paste0(colnames(zp), "\n(primary)")
colnames(zs) <- paste0(colnames(zs), "\n(secondary)")
comb  <- cbind(zp, zs)[, c(rbind(colnames(zp), colnames(zs)))]
zlim  <- max(abs(comb), na.rm = TRUE)

col_ha <- HeatmapAnnotation(
  Source  = rep(c("Primary", "Secondary"), length(subtypes_present)),
  Subtype = rep(subtypes_present, each = 2),
  r = anno_text(
    c(rbind(rep("", length(subtypes_present)),
            paste0("r=", round(cors, 2)))),
    gp = gpar(fontsize = 8)
  ),
  col = list(
    Source  = c("Primary" = "#333333", "Secondary" = "#888888"),
    Subtype = subtype_colors[subtypes_present]
  )
)

pdf(file.path(out_dir, "04_profile_concordance.pdf"),
    width = max(8, length(subtypes_present) * 2.5), height = 8)
draw(
  Heatmap(comb,
          name             = "Z-score",
          col              = colorRamp2(c(-zlim, 0, zlim),
                                        c("#2166AC", "white", "#B2182B")),
          top_annotation   = col_ha,
          cluster_rows     = TRUE,
          cluster_columns  = FALSE,
          column_names_rot = 45,
          row_names_gp     = gpar(fontsize = 8),
          na_col           = "grey90",
          border           = TRUE,
          column_title     = paste0(
            "Marker profile concordance: primary vs RF-classified secondary\n",
            "Classifier trained on top ", n_top_features, " features"
          )),
  merge_legends = TRUE
)
dev.off()
message("Saved: 04_profile_concordance.pdf")

# =============================================================================
# STEP 7: Feature importance for final model (biological check)
# =============================================================================
message("\n=== STEP 7: Final model feature importance ===")

imp_final <- data.frame(
  marker     = names(rf_final$variable.importance),
  importance = rf_final$variable.importance
) %>% arrange(desc(importance))

p_imp_final <- ggplot(imp_final,
                      aes(x = reorder(marker, importance),
                          y = importance, fill = importance)) +
  geom_col() +
  coord_flip() +
  scale_fill_gradient(low = "#C6DBEF", high = "#08519C", guide = "none") +
  labs(title    = paste0("Feature importance: final model (top ",
                         n_top_features, " markers)"),
       subtitle = paste0("OOB accuracy = ", round(oob_acc_final * 100, 1), "%"),
       x = NULL, y = "Gini importance") +
  theme_bw(base_size = 11)

ggsave(file.path(out_dir, "05_feature_importance_final.pdf"),
       p_imp_final, width = 6, height = 5)
message("Saved: 05_feature_importance_final.pdf")

# =============================================================================
# STEP 8: Confidence plot and class probability heatmap
# =============================================================================
message("\n=== STEP 8: Confidence and probability plots ===")

# Confidence boxplot
p_conf <- data.frame(subtype = assigned_subtype, conf = confidence) %>%
  ggplot(aes(x = subtype, y = conf, fill = subtype)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, size = 0.8, alpha = 0.4) +
  geom_hline(yintercept = confidence_threshold, linetype = "dashed") +
  scale_fill_manual(values = subtype_colors) +
  labs(title    = "RF classification confidence per subtype",
       subtitle = paste0("Max class probability | Threshold = ",
                         confidence_threshold),
       x = NULL, y = "Confidence (max class probability)") +
  theme_bw(base_size = 12) +
  theme(legend.position = "none")

ggsave(file.path(out_dir, "06_confidence.pdf"), p_conf, width = 6, height = 5)

# Class probability heatmap for secondary cells
# Downsample for display if too many cells
n_display <- min(500, nrow(prob_mat))
set.seed(42)
display_idx <- sample(seq_len(nrow(prob_mat)), n_display)

prob_display <- prob_mat[display_idx, ]
label_display <- assigned_subtype[display_idx]

col_anno <- HeatmapAnnotation(
  `Assigned\nsubtype` = label_display,
  Confidence          = confidence[display_idx],
  col = list(
    `Assigned\nsubtype` = subtype_colors,
    Confidence = colorRamp2(c(0, 0.5, 1),
                            c("#D73027", "#FEE090", "#1A9850"))
  )
)

pdf(file.path(out_dir, "07_class_probabilities.pdf"), width = 8, height = 4)
draw(
  Heatmap(
    t(prob_display),
    name             = "Class\nprobability",
    col              = colorRamp2(c(0, 0.5, 1),
                                  c("white", "#FDD0A2", "#B2182B")),
    top_annotation   = col_anno,
    cluster_rows     = FALSE,
    cluster_columns  = TRUE,
    show_column_names = FALSE,
    row_names_gp     = gpar(fontsize = 11, fontface = "bold"),
    column_split     = label_display,
    border           = TRUE,
    column_title_gp  = gpar(fontsize = 9),
    column_title     = paste0("RF class probabilities: secondary CTCs\n",
                              "(n=", n_display, " cells displayed)")
  ),
  merge_legends = TRUE
)
dev.off()
message("Saved: 07_class_probabilities.pdf")

# =============================================================================
# STEP 9: Joint UMAP
# =============================================================================
message("\n=== STEP 9: Joint UMAP ===")

combined_expr <- rbind(expr_primary[, top_markers, drop = FALSE],
                       expr_secondary[, top_markers, drop = FALSE])

set.seed(42)
umap_out <- uwot::umap(combined_expr, n_neighbors = 15,
                       min_dist = 0.3, metric = "euclidean")

umap_df <- data.frame(
  UMAP1   = umap_out[, 1],
  UMAP2   = umap_out[, 2],
  source  = c(rep("Primary",   ncol(sce_primary)),
              rep("Secondary", ncol(sce_secondary))),
  subtype = c(labels_primary, assigned_subtype),
  conf    = c(rep(NA_real_, ncol(sce_primary)), confidence)
)

p_u1 <- ggplot(umap_df, aes(UMAP1, UMAP2, color = subtype, shape = source)) +
  geom_point(size = 1, alpha = 0.7) +
  scale_color_manual(values = subtype_colors) +
  scale_shape_manual(values = c("Primary" = 16, "Secondary" = 17)) +
  labs(title    = "Joint UMAP: primary and secondary CTCs",
       subtitle = paste0("Top ", n_top_features, " RF features")) +
  theme_bw(base_size = 11)

p_u2 <- umap_df %>% filter(source == "Secondary") %>%
  ggplot(aes(UMAP1, UMAP2, color = conf)) +
  geom_point(size = 1.5, alpha = 0.8) +
  scale_color_gradient2(low = "#D73027", mid = "#FEE090", high = "#1A9850",
                        midpoint = 0.5, limits = c(0, 1), name = "Confidence") +
  labs(title = "Secondary CTCs: RF confidence") +
  theme_bw(base_size = 11)

p_u3 <- ggplot(umap_df, aes(UMAP1, UMAP2, color = subtype)) +
  geom_point(size = 0.8, alpha = 0.6) +
  scale_color_manual(values = subtype_colors) +
  facet_wrap(~ source) +
  theme_bw(base_size = 10) +
  theme(legend.position  = "bottom",
        strip.background = element_rect(fill = "grey92"))

pdf(file.path(out_dir, "08_joint_umap.pdf"), width = 14, height = 10)
print(cowplot::plot_grid(p_u1, p_u2, p_u3, ncol = 2, labels = "AUTO"))
dev.off()
message("Saved: 08_joint_umap.pdf")

# =============================================================================
# STEP 10: Save
# =============================================================================
message("\n=== STEP 10: Saving outputs ===")

saveRDS(rf_final, file.path(out_dir, "rf_model.rds"))
saveRDS(sce_secondary, file.path(out_dir, "sce_secondary_classified.rds"))

write.csv(
  data.frame(
    cell_id    = colnames(sce_secondary),
    subtype_rf = assigned_subtype,
    confidence = round(confidence, 3),
    as.data.frame(round(prob_mat, 3))
  ),
  file.path(out_dir, "per_cell_classifications.csv"), row.names = FALSE
)

write.csv(imp_final,
          file.path(out_dir, "feature_importance.csv"), row.names = FALSE)

write.csv(
  data.frame(
    subtype         = subtypes_present,
    profile_cor_r   = round(cors, 3),
    oob_acc_primary = per_subtype_acc$oob_acc[
      match(subtypes_present, per_subtype_acc$subtype)]
  ),
  file.path(out_dir, "validation_summary.csv"), row.names = FALSE
)

message("\n=== Done ===")
message("OOB accuracy (final model): ", round(oob_acc_final * 100, 1), "%")
message("Top features: ", paste(top_markers, collapse = ", "))
message("Profile correlations: ", paste(round(cors, 2), collapse = " | "))
message("Output: ", out_dir)



plot_df <- sce_secondary@colData %>% 
  as.data.frame() %>% 
  select(sample_id,CTC_subtype_rf) %>% 
  filter(CTC_subtype_rf!="Ambiguous")

plot_df$sample_id <- sapply(as.character(plot_df$sample_id), function(x) strsplit(x,"_")[[1]][1])

plot_df <- plot_df %>% 
  count(sample_id,CTC_subtype_rf) %>% 
  group_by(sample_id) %>% 
  mutate(total=sum(n)) %>% 
  mutate(freq=n/total)


plot_df$CTC_subtype_rf <- factor(plot_df$CTC_subtype_rf,levels=c("A","N","P","Mes"))

ggplot(plot_df)+
  geom_col(aes(x=sample_id,y=freq,fill=CTC_subtype_rf))+
  geom_text(aes(x=sample_id,label=total),y=1.03)+
  scale_fill_manual(values=subtype_colors)+
  theme_classic()







