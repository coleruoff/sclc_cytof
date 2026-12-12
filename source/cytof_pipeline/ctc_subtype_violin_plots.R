################################################################################
# This script creates boxplots for expression of seleceted proteins in the 
# 4 subtypes
################################################################################

ctc_subtype_violin_plots <- function(sce,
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
  # Create boxplots for SCLC TFs in each subtype
  ################################################################################
  p1_markers <- c("NEUROD1","ASCL1","POU2F3","p-Rb")
  
  p1 <- create_marker_boxplots(ctcs,p1_markers,"subtype")
  
  p1 <- p1+
    rremove("legend")+
    labs(x="Subtype",
         y="Expression")+
    scale_fill_manual(
      values = c("A" = "#dd4b33","N" = "#F1FAEE","P"= "#A8DADC", "Mes" = "#457B9D"))
  
  ################################################################################
  # Create boxplots for selected proteins in each subtype
  ################################################################################
  # markers_to_use <- c("ASCL1", "NeuroD1", "POU2F3", "DLL3", "Alcam", "E-Cad", "EpCAM", "MUC-1", "Vimentin", "Twist", "SLUG", "PD-L1", "p-YAP", "CD44", "CD24")
  
  p2 <- create_marker_boxplots(ctcs,markers_to_use,"subtype")
  
  p2 <- p2+
    rremove("legend")+
    labs(x="Subtype",
         y="Expression")+
    scale_fill_manual(
      values = c("A" = "#dd4b33","N" = "#F1FAEE","P"= "#A8DADC", "Mes" = "#457B9D"))
  
  
  ################################################################################
  # Save figures
  ################################################################################
  pdf(glue("figures/{experiment_name}_ctcs_subtype_tf_expression_boxplot.pdf"), width=16,height=16)
  print(p1)
  dev.off()
  
  png(glue("figures/{experiment_name}_ctcs_subtype_tf_expression_boxplot.png"), width=16,height=16,units="in",res=300)
  print(p1)
  dev.off()
  
  pdf(glue("figures/{experiment_name}_ctcs_subtype_expression_boxplot.pdf"), width=12,height=12)
  print(p2)
  dev.off()
  
  png(glue("figures/{experiment_name}_ctcs_subtype_expression_boxplot.png"), width=12,height=12,units="in",res=300)
  print(p2)
  dev.off()
  
  
  
  
}
