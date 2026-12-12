################################################################################
# This script generates boxplots for selected proteins displaying the 
# distribution of expression across all cells in the given comparison groups
################################################################################

cluster1_violin_plots <- function(sce,
                                  experiment_name,
                                  output_dir,
                                  markers_to_use){
  
  set.seed(42)
  ################################################################################
  # Read in data
  ################################################################################
  
  cancer_enriched_clusters <- readRDS(glue("{output_dir}/{experiment_name}_cancer_enriched_clusters.rds"))
  
  ################################################################################
  # Remove heatmap markers that are not in SCE object
  ################################################################################
  markers_to_remove <- markers_to_use[which(!markers_to_use %in% rownames(sce))]
  
  if(length(markers_to_remove)>0){
    # message(glue("{length(markers_to_remove)} HEATMAP_MARKERS not in all CyTOF runs."))
    
    markers_to_remove <- paste(markers_to_remove,collapse = " ")
    
    # message(glue("Removing {markers_to_remove} from HEATMAP_MARKERS"))
    
    markers_to_use <- markers_to_use[which(markers_to_use %in% rownames(sce))]
  }
  
  ################################################################################
  # Create cluster boxplots using SCLC subtype TFs.
  ################################################################################
  
  sce$cancer_enriched <- ifelse(sce$cluster1 %in% cancer_enriched_clusters, "cancer_enriched", "non-cancer_enriched")
  
  p1_markers <- c("NEUROD1","ASCL1","POU2F3")
  
  p1 <- create_marker_boxplots(sce, p1_markers, group="cluster1",fill="cancer_enriched")
  
  p1 <- p1 +
    labs(y="Expression",
         x="",
         fill="")+
    scale_fill_manual(
      values = c("cancer_enriched" = "#E57373", "non-cancer_enriched" = "#64B5F6"),
      labels = c("cancer_enriched" = "Cancer Enriched", "non-cancer_enriched" = "Non-Cancer Enriched"))+
    rremove("legend")
  
  ################################################################################
  # Create cancer-enriched vs normal enriched boxplots using SCLC subtype TFs 
  ################################################################################
  p2 <- create_marker_boxplots(sce, markers_to_use, "cluster1","cancer_enriched")
  
  p2 <- p2+
    stat_compare_means(label = "p.signif", tip.length = 0, comparisons = list(c("cancer_enriched","non-cancer_enriched")))+
    labs(y="Expression",
         x="",
         fill="")+
    ylim(0,10)+
    scale_fill_manual(
      values = c("cancer_enriched" = "#E57373", "non-cancer_enriched" = "#64B5F6"),
      labels = c("cancer_enriched" = "Cancer Enriched", "non-cancer_enriched" = "Non-Cancer Enriched"))+
    scale_x_discrete(labels = c("cancer_enriched" = "Cancer Enriched", "non-cancer_enriched" = "Normal Enriched"))+
    rremove("legend")
  
  ################################################################################
  # Create cluster boxplots using selected markers
  ################################################################################
  
  p3 <- create_marker_boxplots(sce, markers_to_use, "cluster1","cancer_enriched")
  
  p3 <- p3+
    labs(y="Expression",
         x="",
         fill="")+
    scale_fill_manual(
      values = c("cancer_enriched" = "#E57373", "non-cancer_enriched" = "#64B5F6"),
      labels = c("cancer_enriched" = "Cancer Enriched", "non-cancer_enriched" = "Non-Cancer Enriched"))+
    rremove("legend")
  
  ################################################################################
  # Save figures
  ################################################################################
  
  message(glue("Plotting initial cluster violin plot figures"))
  
  pdf(glue("figures/{experiment_name}_cluster_tf_expression_boxplot.pdf"), width=10,height=10)
  print(p1)
  dev.off()
  
  png(glue("figures/{experiment_name}_cluster_tf_expression_boxplot.png"), width=10,height=10,units="in",res=300)
  print(p1)
  dev.off()
  
  pdf(glue("figures/{experiment_name}_ce_vs_nonce_tf_expression_boxplot.pdf"), width=20,height=10)
  print(p2)
  dev.off()
  
  png(glue("figures/{experiment_name}_ce_vs_nonce_tf_expression_boxplot.png"), width=20,height=10,units="in",res=300)
  print(p2)
  dev.off()
  
  pdf(glue("figures/{experiment_name}_cluster_expression_boxplot.pdf"), width=20,height=10)
  print(p3)
  dev.off()
  
  png(glue("figures/{experiment_name}_cluster_expression_boxplot.png"), width=20,height=10,units="in",res=300)
  print(p3)
  dev.off()
  
}