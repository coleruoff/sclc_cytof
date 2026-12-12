################################################################################
# This script generates boxplots for selected proteins displaying the 
# distribution of expression across all cells in the given comparison groups
################################################################################

cluster2_violin_plots <- function(sce,
                                  experiment_name,
                                  output_dir,
                                  markers_to_use,
                                  ctc_clusters){
  
  set.seed(42)
  ################################################################################
  # Read in data
  ################################################################################
  cancer_enriched <- sce
  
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
  # Plot boxplots for SCLC TFs expression from clusters
  ################################################################################
  p1_markers <- c("NEUROD1","ASCL1","POU2F3")
  
  cancer_enriched$ctc <- ifelse(cancer_enriched$cluster2 %in% ctc_clusters,"CTCs", "Non-CTCs")
  
  p1 <- create_marker_boxplots(cancer_enriched,p1_markers,"cluster2",fill = "ctc", nrow_to_use=1)
  
  p1 <- p1+
    labs(y="Expression",
         x="",
         fill="")+
    scale_fill_manual(
      values = c("CTCs" = "#f46d43","Non-CTCs" = "#74add1"))+
    rremove("legend")
  
  ################################################################################
  # Plot boxplots for selected proteins expression from clusters
  ################################################################################
  # markers_to_use <- c("ASCL1", "NeuroD1", "POU2F3", "DLL3", "Alcam", "E-Cad", "EpCAM", "MUC-1", "Vimentin", "Twist", "SLUG", "PD-L1", "p-YAP", "CD44", "CD24")
  # markers_to_use <- c("ASCL1", "NeuroD1", "POU2F3", "DLL3", "Alcam", "E-Cad", "MUC-1", "Vimentin", "PD-L1", "CD24")
  
  p2 <- create_marker_boxplots(cancer_enriched,markers_to_use,"cluster2",fill="ctc", nrow_to_use=2)
  
  p2 <- p2+
    labs(y="Expression",
         x="",
         fill="")+
    scale_fill_manual(
      values = c("CTCs" = "#f46d43","Non-CTCs" = "#74add1"))+
    # rremove("legend")+
    theme(strip.text = element_text(size=20),
          legend.text = element_text(size=16),
          axis.text = element_text(size=14),
          axis.title = element_text(size=20))
  
  ################################################################################
  # Save figures
  ################################################################################
  message(glue("Plotting secondary cluster violin plot figures"))
  
  pdf(glue("figures/{experiment_name}_cancer_enriched_cluster_tf_expression_boxplot.pdf"), width=16,height=16)
  print(p1)
  dev.off()
  
  png(glue("figures/{experiment_name}_cancer_enriched_cluster_tf_expression_boxplot.png"), width=16,height=16,units="in",res=300)
  print(p1)
  dev.off()
  
  pdf(glue("figures/{experiment_name}_cancer_enriched_cluster_expression_boxplot.pdf"), width=16,height=10)
  print(p2)
  dev.off()
  
  png(glue("figures/{experiment_name}_cancer_enriched_cluster_expression_boxplot.png"), width=16,height=10,units="in",res=300)
  print(p2)
  dev.off()
  
  
}


