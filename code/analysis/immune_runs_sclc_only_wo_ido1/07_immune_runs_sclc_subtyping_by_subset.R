source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/immune_runs_sclc_only_wo_ido1"
plotDirectory <- "figures/analysis_figures/immune_runs_sclc_only_wo_ido1"

dir.create(dataDirectory, recursive = T, showWarnings = F)
dir.create(plotDirectory, recursive = T, showWarnings = F)

################################################################################
# Read in CyTOF data with cluster assignments
################################################################################

sce <- readRDS(glue("{dataDirectory}/cytof_objects/immune_sclc_samples_wo_ido1_with_clusters.rds"))

subsets_to_plot <- list(c(3,10),
                        c(3),
                        c(10),
                        c(9))

################################################################################
# Settings shared by every subset
################################################################################
num_subclusters <- 4

# SCLC subtype TFs and the subtype each one marks
tf_markers <- c("NEUROD1", "POU2F3", "ASCL1")
tf_labels  <- c(NEUROD1 = "N", POU2F3 = "P", ASCL1 = "A")

# Subtype colors
subtype_colors <- c("A" = "#dd4b33", "N" = "#F1FAEE", "P" = "#A8DADC", "Mes" = "#457B9D")

# Markers for the subtype expression heatmap
markers_to_use <- c("ASCL1","NEUROD1","POU2F3","PDL1","TWIST1","DLL3","VIMENTIN","CD44","ECAD","MUC1","CD24")
markers_to_use <- cleanup_marker_names(markers_to_use)
markers_to_use <- intersect(markers_to_use, rownames(sce))

# col_fun = colorRamp2(c(-2, 0, 2), c("royalblue4","lightgray", "firebrick4"))
col_fun_tf <- colorRamp2(c(-2, -1, 0, 1, 2),
                         c("#313695",  # deep blue
                           "#74add1",  # light blue
                           "#f7f7f7",  # white (center, 0)
                           "#f46d43",  # light red
                           "#a50026"))

col_fun_expression <- colorRamp2(c(-3, -1, 0, 1, 3),
                                 c("#313695",  # deep blue
                                   "#74add1",  # light blue
                                   "#f7f7f7",  # white (center, 0)
                                   "#f46d43",  # light red
                                   "#a50026"))

# TF heatmap with k-means column splits (extra arguments, e.g. column_title, go to Heatmap)
create_tf_heatmap <- function(mat, annotation, ...){
  Heatmap(mat, column_km = num_subclusters, top_annotation = annotation, name="Expression",
          cluster_columns = T, cluster_rows = F, show_column_names=F, col = col_fun_tf,
          row_dend_reorder = F,
          row_names_gp = gpar(fontsize=20), column_title_gp = gpar(fontsize=20),
          heatmap_legend_param = list(
            title = "   Scaled\nExpression",
            title_gp = gpar(fontsize = 18),
            labels_gp = gpar(fontsize = 14),
            legend_height = unit(3, "cm"),
            grid_width = unit(.5,"cm")),
          ...)
}

################################################################################
# Run the subtype analysis and save the figures for each subset of clusters
################################################################################
for(curr_subset in subsets_to_plot){
  
  subset_name <- paste0("clusters_", paste(curr_subset, collapse = "_"))
  message("Running ", subset_name)
  
  #Subset to clusters
  ctcs <- sce[,sce$cluster1 %in% curr_subset]
  ctcs$collection_id <- paste0("MDA-",ctcs$collection_id)
  
  ##############################################################################
  # Create heatmap
  ##############################################################################
  # Standardize expression within each protein (cells x proteins)
  heatmap_scaled <- scale(t(assay(ctcs, "exprs")))
  rownames(heatmap_scaled) <- ctcs$cell_id
  
  # Subset to only SCLC subtype TFs (TFs x cells)
  all_samples_heatmap <- t(heatmap_scaled[,tf_markers])
  
  # Create collection ID annotation
  colors_to_use <- colorRampPalette(brewer.pal(12,"Paired"))(length(unique(ctcs$collection_id)))
  names(colors_to_use) <- unique(ctcs$collection_id)
  sample_anno <- HeatmapAnnotation("Sample ID" = ctcs$collection_id,
                                   col = list("Sample ID"= colors_to_use),
                                   show_annotation_name = T,
                                   annotation_legend_param = list(ncol=3))
  
  ##############################################################################
  # Assign subtype to each cell based on kmeans clustering
  ##############################################################################
  # Draw once (to a null device) to get the column order of each k-means cluster
  set.seed(42)
  pdf(NULL)
  all_samples_ht <- draw(create_tf_heatmap(all_samples_heatmap, sample_anno))
  dev.off()
  
  clusters <- column_order(all_samples_ht)
  
  # Mean TF expression in each cluster (clusters x TFs)
  tf_mat <- t(sapply(clusters, function(curr_cells) rowMeans(all_samples_heatmap[,curr_cells,drop=F])))
  
  # Label each cluster by its highest TF, and the cluster with the lowest max as Mes
  cluster_labels <- unname(tf_labels[colnames(tf_mat)[max.col(tf_mat, ties.method = "first")]])
  cluster_labels[which.min(apply(tf_mat, 1, max))] <- "Mes"
  
  # Rename clusters
  names(clusters) <- cluster_labels
  
  # Add subtypes to colData (cells are in the same order as the heatmap columns)
  subtypes <- character(ncol(ctcs))
  for(i in seq_along(clusters)){
    subtypes[clusters[[i]]] <- names(clusters)[i]
  }
  stopifnot(all(subtypes != ""))
  ctcs$subtype <- subtypes
  
  # Save data with subtype assignments
  saveRDS(ctcs, glue("{dataDirectory}/cytof_objects/immune_runs_sclc_ctcs_{subset_name}_with_subtype.rds"))
  
  ##############################################################################
  # Plot and save heatmap with updated subtype labels
  ##############################################################################
  set.seed(42)
  # pdf(glue("{plotDirectory}/immune_runs_sclc_ctcs_{subset_name}_subtype_heatmap.pdf"), width=20,height=10)
  png(glue("{plotDirectory}/immune_runs_sclc_ctcs_{subset_name}_subtype_heatmap.png"), width=20,height=10, units = "in",res=600)
  draw(create_tf_heatmap(all_samples_heatmap, sample_anno, column_title = paste0("SCLC-",names(clusters))))
  dev.off()
  
  ##############################################################################
  # Create and save protein x subtype heatmap
  ##############################################################################
  scaled_heatmap <- create_expression_heatmap(ctcs, "subtype", markers_to_use,"", scale = T)
  
  ht <- Heatmap(t(scaled_heatmap),column_names_rot = 0,col = col_fun_expression,
                cluster_columns = F, cluster_rows=F, column_title = "",column_names_centered = T,
                row_names_gp = gpar(fontsize = 16),column_names_gp = gpar(fontsize = 20),
                heatmap_legend_param = list(
                  title = "   Scaled\nExpression",
                  title_gp = gpar(fontsize = 15),
                  labels_gp = gpar(fontsize = 14),
                  legend_height = unit(3, "cm"),
                  grid_width = unit(.5,"cm")))
  
  # pdf(glue("{plotDirectory}/immune_runs_ctcs_{subset_name}_subtype_expression_heatmap.pdf"), width=20,height=10)
  png(glue("{plotDirectory}/immune_runs_ctcs_{subset_name}_subtype_expression_heatmap.png"), width=20,height=10, units = "in",res=600)
  draw(ht)
  dev.off()
  
  ##############################################################################
  # Plot and save raw distribution of each marker for each subtype
  ##############################################################################
  # Unscaled (arcsinh) expression of every cell, subtypes in a fixed order
  distribution_df <- data.frame(subtype = ctcs$subtype,
                                t(assay(ctcs, "exprs")[markers_to_use,]),
                                check.names = FALSE) %>%
    pivot_longer(-subtype, names_to = "antigen", values_to = "expression") %>%
    mutate(antigen = factor(antigen, levels = markers_to_use),
           subtype = factor(subtype, levels = intersect(names(subtype_colors), unique(subtype))))
  
  distribution_plot <- ggplot(distribution_df, aes(x = subtype, y = expression, fill = subtype)) +
    geom_violin(scale = "width", color = "grey30", linewidth = 0.3) +      # outline keeps the light fills visible
    geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", linewidth = 0.3) +
    scale_fill_manual(values = subtype_colors) +
    facet_wrap(~ antigen, scales = "free_y", ncol = 4) +
    labs(x = "SCLC Subtype", y = "Expression (arcsinh)") +
    theme_classic(base_size = 14) +
    theme(legend.position = "none", strip.background = element_blank(),
          strip.text = element_text(face = "bold"))
  
  ggsave(glue("{plotDirectory}/immune_runs_ctcs_{subset_name}_subtype_marker_distributions.jpeg"),
         distribution_plot, width = 14, height = 3 * ceiling(length(markers_to_use) / 4), dpi = 300)
  
}