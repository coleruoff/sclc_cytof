################################################################################
# This script plots a heatmap of the SCLC subtype TFs expression. Then assigns each cell
# to a heatmap based on the expression of the TFs.
################################################################################


ctc_subtype_detection <- function(sce,
                                  experiment_name,
                                  output_dir,
                                  ctc_clusters){
  set.seed(42)
  ################################################################################
  # Read in CyTOF data with cluster assignments
  ################################################################################
  cancer_enriched <- sce
  
  # ctc_clusters <- readline(prompt = "Enter CTC clusters, separated by a comma (e.g. '2,3,4,5') and press [Enter]: ")
  
  #Subset to clusters with known CTC marker profiles
  ctcs <- cancer_enriched[,cancer_enriched$cluster2 %in% ctc_clusters]
  
  
  
  cat(glue("Number of CTCs: {ncol(ctcs)}\n"))
  cat(glue("CTCs out of all CD45-CD56+ cells: {ncol(ctcs)/12106}\n"))
  
  cat(ctc_clusters,"\n")
  
  saveRDS(ctcs, glue("{output_dir}/{experiment_name}_ctcs_no_subtype.rds"))
  
  # ctcs$patient_id <- paste0("MDA-",ctcs$patient_id)
  # ctcs$collection_id <- paste0("MDA-",ctcs$collection_id)
  ################################################################################
  # Create heatmap
  ################################################################################
  
  # Select expression data
  y <- assay(ctcs, "exprs")
  
  #Create tidy dataframe for each sample
  df <- data.frame(t(y), colData(ctcs), check.names = FALSE)
  value <- ifelse("exprs" == "exprs", "expression", "exprs")
  gg_df <- melt(df, value.name = "expression", variable.name = "antigen", 
                id.vars = names(colData(ctcs)))
  
  # Create heatmap of protein expression for each cell
  heatmap <- gg_df %>% 
    select(cell_id,antigen,expression) %>% 
    pivot_wider(names_from = antigen, values_from = expression) %>% 
    column_to_rownames("cell_id")
  
  # Standardize expression within each protein
  heatmap_scaled <- scale(heatmap)
  
  cat(nrow(heatmap),"\n")
  
  # Subset to only SCLC subtype TFs 
  heatmap_tf_scaled <- heatmap_scaled[,colnames(heatmap_scaled) %in% c("POU2F3","NEUROD1","ASCL1")]
  
  #Set up metadata table to create annotations
  heatmap_metadata <- data.frame(colData(ctcs)) %>%
    dplyr::select(cell_id,collection_id,sample_id,patient_id,condition,sample_num, treatment_status,experiment_id) %>%
    select(-c(sample_id)) %>%
    distinct()
  
  all_samples_heatmap <- t(heatmap_tf_scaled)
  naive_heatmap <- all_samples_heatmap[,colnames(all_samples_heatmap) %in% ctcs[,ctcs$treatment_status == "naive"]$cell_id]
  treated_heatmap <- all_samples_heatmap[,colnames(all_samples_heatmap) %in% ctcs[,ctcs$treatment_status == "treated"]$cell_id]
  
  #############################################################################
  # Create heatmap with all samples
  #############################################################################
  # col_fun = colorRamp2(c(-2, 0, 2), c("royalblue4","lightgray", "firebrick4"))
  col_fun = colorRamp2(c(-2, -1, 0, 1, 2), 
                       c("#313695",  # deep blue
                         "#74add1",  # light blue
                         "#f7f7f7",  # white (center, 0)
                         "#f46d43",  # light red
                         "#a50026"))
  
  # Create experiment ID annotation
  # colors_to_use <- colorRampPalette(brewer.pal(12,"Paired"))(length(unique(heatmap_metadata$experiment_id)))
  # names(colors_to_use) <- unique(heatmap_metadata$experiment_id)
  # experiment_anno <- HeatmapAnnotation("Experiment ID" = heatmap_metadata$experiment_id, 
  #                                  col = list("Experiment ID"= colors_to_use),
  #                                  show_annotation_name = T,
  #                                  annotation_legend_param = list(ncol=3))
  
  # Create collection ID annotation
  colors_to_use <- colorRampPalette(brewer.pal(12,"Paired"))(length(unique(heatmap_metadata$collection_id)))
  names(colors_to_use) <- unique(heatmap_metadata$collection_id)
  sample_anno <- HeatmapAnnotation("Sample ID" = heatmap_metadata$collection_id,
                                   col = list("Sample ID"= colors_to_use),
                                   show_annotation_name = T,
                                   annotation_legend_param = list(ncol=3))

  # Create patient ID annotation
  colors_to_use <- colorRampPalette(brewer.pal(12,"Paired"))(length(unique(heatmap_metadata$patient_id)))
  names(colors_to_use) <- unique(heatmap_metadata$patient_id)
  patient_anno <- HeatmapAnnotation("Patient ID" = heatmap_metadata$patient_id,
                                    col = list("Patient ID"= colors_to_use),
                                    show_annotation_name = T,
                                    annotation_legend_param = list(ncol=2))
  # 
  
  num_subclusters <- 4
  
  ht <- Heatmap(all_samples_heatmap, column_km = num_subclusters, top_annotation = sample_anno, name="Expression",
                cluster_columns = T, cluster_rows = F, show_column_names=F,col = col_fun,
                row_dend_reorder = F, #column_title = c("SCLC-P", "SCLC-Mes","SCLC-A","SCLC-N"),
                row_names_gp = gpar(fontsize=20),column_title_gp = gpar(fontsize=20),
                heatmap_legend_param = list(
                  title = "   Scaled\nExpression",
                  title_gp = gpar(fontsize = 18),
                  labels_gp = gpar(fontsize = 14),
                  legend_height = unit(3, "cm"),
                  grid_width = unit(.5,"cm")))
  
  # ht <- Heatmap(all_samples_heatmap, column_km = num_subclusters,name="Expression",
  #               cluster_columns = T, cluster_rows = F, show_column_names=F,col = col_fun,
  #               row_dend_reorder = F, #column_title = c("SCLC-P", "SCLC-Mes","SCLC-A","SCLC-N"),
  #               row_names_gp = gpar(fontsize=20),column_title_gp = gpar(fontsize=20),
  #               heatmap_legend_param = list(
  #                 title = "   Scaled\nExpression",
  #                 title_gp = gpar(fontsize = 18),
  #                 labels_gp = gpar(fontsize = 14),
  #                 legend_height = unit(3, "cm"),
  #                 grid_width = unit(.5,"cm")))
  
  all_samples_ht <- draw(ht)
  # expression("SCLC-A"^"-"~"P"^"-"~"N"^"-")
  
  #############################################################################
  # Save figures
  #############################################################################
  # ALL SAMPLES
  pdf(glue("figures/{experiment_name}_all_samples_ctcs_subtype_heatmap.pdf"), width=16,height=10)
  print(all_samples_ht)
  dev.off()
  
  png(glue("figures/{experiment_name}_all_samples_ctcs_subtype_heatmap.png"), width=16,height=10,units="in",res=300)
  print(all_samples_ht)
  dev.off()
  
  #############################################################################
  # Assign subtype to each cell based on kmeans clustering
  #############################################################################
  # Get column row from heatmap
  clusters <- column_order(all_samples_ht)
  
  # Get mean TF value for each cluster
  mean_vals <- matrix(NA,nrow=4,ncol=3)
  colnames(mean_vals) <- c("NEUROD1","POU2F3","ASCL1")
  for(i in 1:4){
    mean_vals[i,]<- rowMeans(all_samples_heatmap[,clusters[[i]]])
  }

  # Assign subtype to cluster with max mean value of TF
  cluster_assignments <- c()
  for(curr_marker in c("NEUROD1","POU2F3","ASCL1")){
    cluster_assignments[curr_marker] <- which(mean_vals[,curr_marker]==max(mean_vals[,curr_marker]))
  }
  names(cluster_assignments) <- sapply(names(cluster_assignments), function(x) substr(x, 1, 1))

  # assign Mes to remaining unassigned cluster
  cluster_assignments["Mes"] <- which(!c(1:4) %in% cluster_assignments)
  cluster_assignments <- sort(cluster_assignments)

  # Rename clusters
  # names(clusters) <- c("P","Mes","A","N")
  names(clusters) <- names(cluster_assignments)

  # names(clusters) <- 1:5
  # names(clusters) <- c("P","I","A","N")
  
  # Create dataframe of cell IDs and associated subtypes
  subtypes_df <- list()
  for(curr_subtype in names(clusters)){
    subtypes_df <- append(subtypes_df, list(cbind(colnames(all_samples_heatmap[,clusters[[curr_subtype]]]),curr_subtype)))
  }
  subtypes_df <- do.call(rbind,subtypes_df)
  colnames(subtypes_df) <- c("cell_id","subtype")
  
  # Add original order of cell in colData, then merge based on cell ID. Finally rearragne to orignal order
  colData(ctcs)$original_order  <- 1:nrow(colData(ctcs))
  subtype_order <- merge(colData(ctcs), subtypes_df, by="cell_id")
  subtype_order <- subtype_order[order(subtype_order$original_order), ]
  
  # Check that cell order is back to orginal order
  all(subtype_order$cell_id == colData(ctcs)$cell_id)
  
  # Add subtypes to colData
  colData(ctcs)$subtype <- subtype_order$subtype

  # Save data with subtype assignments
  saveRDS(ctcs, glue("{output_dir}/{experiment_name}_ctcs_with_subtype.rds"))
  
  # colData(ctcs) %>% 
  #   as.data.frame() %>% 
  #   count(subtype)
  
  message(glue("CTCs object saved to: {output_dir}/{experiment_name}_ctcs_with_subtype.rds"))
  
}
