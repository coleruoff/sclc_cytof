################################################################################
# This script creates a heatmap displaying the scaled expression for each 
# protein in each of the 4 subtypes detected
################################################################################

ctc_subtype_heatmap <- function(sce,
                                experiment_name,
                                output_dir,
                                markers_to_use){
  
  set.seed(42)
  ################################################################################
  # Read in data
  ################################################################################
  ctcs <- sce
  
  ################################################################################
  # Remove heatmap markers that are not in SCE object
  ################################################################################
  markers_to_remove <- markers_to_use[which(!markers_to_use %in% rownames(ctcs))]
  
  if(length(markers_to_remove)>0){
    # message(glue("{length(markers_to_remove)} HEATMAP_MARKERS not in all CyTOF runs."))
    
    markers_to_remove <- paste(markers_to_remove,collapse = " ")
    
    # message(glue("Removing {markers_to_remove} from HEATMAP_MARKERS"))
    
    markers_to_use <- markers_to_use[which(markers_to_use %in% rownames(ctcs))]
  }
  
  ################################################################################
  # Create protein x subtype heatmap 
  ################################################################################
  
  scaled_heatmap <- create_expression_heatmap(ctcs, "subtype", markers_to_use,"", scale = T)
  
  
  col_fun = colorRamp2(c(-3, -1, 0, 1, 3), 
                       c("#313695",  # deep blue
                         "#74add1",  # light blue
                         "#f7f7f7",  # white (center, 0)
                         "#f46d43",  # light red
                         "#a50026"))
  
  ht <- Heatmap(t(scaled_heatmap),column_names_rot = 0,col = col_fun,
                cluster_columns = F, cluster_rows=F, column_title = "",column_names_centered = T,
                row_names_gp = gpar(fontsize = 16),column_names_gp = gpar(fontsize = 20),
                heatmap_legend_param = list(
                  title = "   Scaled\nExpression",      
                  title_gp = gpar(fontsize = 15), 
                  labels_gp = gpar(fontsize = 14),
                  legend_height = unit(3, "cm"),
                  grid_width = unit(.5,"cm")))
  
  
  write.csv(x = scaled_heatmap,"temp/immune_subtype_heatmap.csv")
  ################################################################################
  # Save figure
  ################################################################################
  pdf(glue("figures/{experiment_name}_subtype_expression_heatmap.pdf"), width=10,height=10)
  print(ht)
  dev.off()
  
  png(glue("figures/{experiment_name}_subtype_expression_heatmap.png"), width=10,height=10,units="in",res=300)
  print(ht)
  dev.off()
  
}