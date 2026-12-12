################################################################################
# This script reads in data with updated clusters and then plots a heatmap 
# consisting of proteins as rows and cell clusters as columns. Each cell in the
# heatmap represents the scaled expression of that protein in the respective cluster
################################################################################


cluster2_heatmap <- function(sce,
                             experiment_name,
                             output_dir,
                             markers_to_use){
  
  
  set.seed(42)
  ################################################################################
  # Read in data
  ################################################################################
  cancer_enriched <- sce
  
  # cancer_enriched <- cancer_enriched[,colData(cancer_enriched)$cluster2 %in% c(1,2,3)]
  
  ################################################################################
  # Remove heatmap markers that are not in SCE object
  ################################################################################
  markers_to_remove <- markers_to_use[which(!markers_to_use %in% rownames(cancer_enriched))]
  
  if(length(markers_to_remove)>0){
    # message(glue("{length(markers_to_remove)} HEATMAP_MARKERS not in all CyTOF runs."))
    
    markers_to_remove <- paste(markers_to_remove,collapse = " ")
    
    # message(glue("Removing {markers_to_remove} from HEATMAP_MARKERS"))
    
    markers_to_use <- markers_to_use[which(markers_to_use %in% rownames(cancer_enriched))]
  }
  
  ################################################################################
  # Create cluster x protein heatmap
  ################################################################################
  
  scaled_heatmap <- create_expression_heatmap(cancer_enriched, "cluster2", markers_to_use,scale = T)
  
  ################################################################################
  
  # Reorder by CD16 expression
  # scaled_heatmap <- scaled_heatmap[as.numeric(names(sort(scaled_heatmap[,"CD16"]))),]
  
  col_fun = colorRamp2(c(-3, -1, 0, 1, 3),
                       c("#313695",  # deep blue
                         "#74add1",  # light blue
                         "#f7f7f7",  # white (center, 0)
                         "#f46d43",  # light red
                         "#a50026"))
  
  
  col_fun = colorRamp2(c(-3, -1, 0, 1, 3),
                       c("#313695",  # deep blue
                         "#74add1",  # light blue
                         "#f7f7f7",  # white (center, 0)
                         "#f46d43",  # light red
                         "#a50026"))
  
  ht <- Heatmap(t(scaled_heatmap),column_names_rot = 0,col = col_fun,
                cluster_columns = F, cluster_rows=F, column_title = "",column_names_centered = T,
                row_names_gp = gpar(fontsize = 10),column_names_gp = gpar(fontsize = 10),
                heatmap_legend_param = list(
                  title = "   Scaled\nExpression",      
                  title_gp = gpar(fontsize = 8), 
                  labels_gp = gpar(fontsize = 6),
                  legend_height = unit(3, "cm"),
                  grid_width = unit(.5,"cm")))
  
  ################################################################################
  # Save figure
  ################################################################################
  message(glue("Plotting secondary cluster heatmap figure"))
  
  pdf(glue("figures/{experiment_name}_cancer_enriched_cluster_expression_heatmap.pdf"),width=10,height=6)
  print(ht)
  dev.off()
  
  png(glue("figures/{experiment_name}_cancer_enriched_cluster_expression_heatmap.png"),width=10,height=6,units="in",res=300)
  print(ht)
  dev.off()
  
  
}
