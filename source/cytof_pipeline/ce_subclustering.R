################################################################################
# This script re-clusters the cells from the initial cancer-enriched clusters 
# and plots the new clusters as a UMAP
################################################################################

ce_subclustering <- function(sce,
                             experiment_name,
                             output_dir,
                             markers_to_use){
  
  set.seed(42)
  
  cancer_enriched_clusters <- readRDS(glue("{output_dir}/{experiment_name}_cancer_enriched_clusters.rds"))
  
  ################################################################################
  # Subset to cancer cells in cancer_enriched cluster
  ################################################################################
  cancer_enriched <- sce[,colData(sce)$cluster1 %in% cancer_enriched_clusters]
  cancer_enriched <- cancer_enriched[,colData(cancer_enriched)$condition == "cancer"]
  
  ################################################################################
  # Remove clustering markers that are not in SCE object
  ################################################################################
  markers_to_remove <- markers_to_use[which(!markers_to_use %in% rownames(cancer_enriched))]
  
  if(length(markers_to_remove)>0){
    # message(glue("{length(markers_to_remove)} CLUSTER_MARKERS not in all CyTOF runs."))
    
    markers_to_remove <- paste(markers_to_remove,collapse = " ")
    
    # message(glue("Removing {markers_to_remove} from CLUSTER_MARKERS"))
    
    markers_to_use <- markers_to_use[which(markers_to_use %in% rownames(cancer_enriched))]
  }
  
  ################################################################################
  # Cluster cells using FlowSOM then run UMAP
  ################################################################################
  
  cancer_enriched <- CATALYST::cluster(cancer_enriched, features = markers_to_use,
                                       xdim = 10, ydim = 10, maxK = 20, seed = 42)
  
  cancer_enriched <- runDR(cancer_enriched, "UMAP", cells = 5e3, features = markers_to_use)
  
  saveRDS(cancer_enriched, glue("{output_dir}/{experiment_name}_cancer_enriched_with_umap.rds"))
  
  ################################################################################
  # Identify optimal number of clusters and assign cells
  ################################################################################
  delta_plot <- cancer_enriched@metadata$delta_area
  print(delta_plot)
  
  pdf(glue("figures/{experiment_name}_cluster2_delta_plot.pdf"), width=6,height=3)
  print(delta_plot)
  dev.off()
  
  png(glue("figures/{experiment_name}_cluster2_delta_plot.png"), width=6,height=3,units="in",res=300)
  print(delta_plot)
  dev.off()
  
}

cluster2_with_k <- function(sce,
                experiment_name,
                output_dir,
                markers_to_use,
                user_k_value){
  
  # user_k_value <- readline(prompt = "Enter your k value and press [Enter]: ")
  cancer_enriched <- sce
  
  # Add new cluster assignments to colData
  colData(cancer_enriched)$cluster2 <- cluster_ids(cancer_enriched, glue("meta{user_k_value}"))
  
  # Save data with cluster assignments
  saveRDS(cancer_enriched, glue("{output_dir}/{experiment_name}_cancer_enriched_with_clusters.rds"))
  
  ################################################################################
  # Create UMAP figures
  ################################################################################
  xy <- reducedDim(cancer_enriched, "UMAP")[, 1:2]
  colnames(xy) <- c("x", "y")
  df <- data.frame(colData(cancer_enriched), xy, check.names = FALSE)
  
  # Generate and save cluster colors
  cluster_colors <- c(
    "#E57373",  # muted red
    "#FFB74D",  # muted orange
    "#81C784",  # muted green
    "#BA68C8",  # muted purple
    "#FFF176",  # soft yellow
    "#F48FB1",  # muted pink
    "#A1887F",  # warm tan
    "#64B5F6",  # muted blue
    "#4DB6AC"   # soft teal
  )
  
  # saveRDS(cluster_colors, "data/cluster_colors.rds")
  
  # cluster_colors <- readRDS("data/cluster_colors.rds")
  
  # Plot UMAP
  p1 <- ggplot(df)+
    geom_point(aes(x=x, y=y, color=cluster2),size=.1)+
    xlab("UMAP 1")+
    ylab("UMAP 2")+
    labs(color = "Clusters")+
    # scale_color_manual(name = "Clusters",values=cluster_colors)+
    theme_classic() +
    guides(color = guide_legend(override.aes = list(size=5)))+
    theme(panel.grid.minor = element_blank(), 
          strip.text = element_text(face = "bold", size=8), 
          axis.text = element_text(color = "black", size=8),
          axis.title = element_text(size=8),
          legend.text = element_text(size=6),
          legend.title = element_text(size=8))
  
  ################################################################################
  # Save figures
  ################################################################################
  pdf(glue("figures/{experiment_name}_cancer_enriched_cluster.pdf"), width=6,height=5)
  print(p1)
  dev.off()
  
  png(glue("figures/{experiment_name}_cancer_enriched_cluster.png"), width=6,height=5,units="in",res=300)
  print(p1)
  dev.off()
  
}