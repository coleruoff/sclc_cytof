################################################################################
# This script reads in the CyTOF data and clusters the cells into sub-populations. 
# The cells are initially clustering using the FlowSOM algorithm then merged 
# into consensus clusters. The clusters are then visualized using UMAP.
################################################################################

initial_cluster_samples <- function(sce,
                                    experiment_name,
                                    output_dir,
                                    markers_to_use){
  
  set.seed(42)
  ################################################################################
  # Read in data
  ################################################################################
  # sce <- readRDS("data/cytof_objects/immune_runs/immune_runs_object.rds")
  
  # Reorder factors
  colData(sce)$condition <- factor(colData(sce)$condition, levels=c("normal", "cancer"))
  sce@metadata$experiment_info$condition <- factor(sce@metadata$experiment_info$condition, levels=c("normal", "cancer"))
  
  ################################################################################
  # Remove clustering markers that are not in SCE object
  ################################################################################
  markers_to_remove <- markers_to_use[which(!markers_to_use %in% rownames(sce))]

  
  
  if(length(markers_to_remove)>0){
    message(glue("{length(markers_to_remove)} CLUSTER_MARKERS not in all CyTOF runs."))

    markers_to_remove <- paste(markers_to_remove,collapse = " ")

    message(glue("Removing {markers_to_remove} from CLUSTER_MARKERS"))

    markers_to_use <- markers_to_use[which(markers_to_use %in% rownames(sce))]
  }


  ################################################################################
  # Cluster cells using FlowSOM then run UMAP
  ################################################################################

  sce <- CATALYST::cluster(sce, features = markers_to_use,
                           xdim = 10, ydim = 10, maxK = 20, seed = 42)
  
  sce <- runDR(sce, "UMAP", cells = 5e3, features = markers_to_use)
  
  saveRDS(sce, glue("{output_dir}/{experiment_name}_object_with_umap.rds"))

  ################################################################################
  # Identify optimal number of clusters and assign cells
  ################################################################################
  delta_plot <- sce@metadata$delta_area
  print(delta_plot)
  
  pdf(glue("figures/{experiment_name}_cluster1_delta_plot.pdf"), width=6,height=3)
  print(delta_plot)
  dev.off()
  
}

cluster1_with_k <- function(sce,
                           experiment_name,
                           output_dir,
                           markers_to_use,
                           user_k_value=NULL){
    # user_k_value <- readline(prompt = "Enter your k value and press [Enter]: ")
    
    cat(output_dir)
    # Add new cluster assignments to colData
    colData(sce)$cluster1 <- cluster_ids(sce, glue("meta{user_k_value}"))
    
    # Save data with cluster assignments
    saveRDS(sce, glue("{output_dir}/{experiment_name}_object_with_cluster.rds"))
    message(glue("Object saved to: {output_dir}/{experiment_name}_object_with_cluster.rds"))
    
    ################################################################################
    # Create UMAP figures
    ################################################################################
    xy <- reducedDim(sce, "UMAP")[, 1:2]
    colnames(xy) <- c("x", "y")
    df <- data.frame(colData(sce), xy, check.names = FALSE)
    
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
    
    saveRDS(cluster_colors, "data/cluster_colors.rds")
    
    # Plot UMAP
    p1 <- ggplot(df)+
      geom_point(aes(x=x, y=y, color=cluster1),size=.1)+
      xlab("UMAP 1")+
      ylab("UMAP 2")+
      labs(color = "Clusters")+
      # scale_color_manual(name = "Clusters",values=cluster_colors)+
      theme_classic() +
      guides(color = guide_legend(override.aes = list(size=5)))+
      theme(panel.grid.minor = element_blank(), 
            strip.text = element_text(face = "bold", size=8), 
            axis.text = element_text(color = "black", size=12),
            axis.title = element_text(size=12),
            legend.text = element_text(size=10),
            legend.title = element_text(size=12))
    
    # Plot UMAP faceted by condition
    facet_names <- c('normal'="Normal",'cancer'="Cancer")
    p2 <- ggplot(df)+
      geom_point(aes(x=x, y=y, color=cluster1),size=1)+
      facet_wrap(~condition,labeller=as_labeller(facet_names))+
      xlab("UMAP 1")+
      ylab("UMAP 2")+
      labs(color = "Clusters")+
      # scale_color_manual(name = "Clusters",values=cluster_colors)+
      guides(color = guide_legend(override.aes = list(size=5)))+
      scale_alpha_manual(values = c("cancer_enriched" = 1, "non-cancer_enriched" = 0.05))+
      theme_classic() +
      guides(alpha = "none")+
      theme(panel.grid.minor = element_blank(), 
            strip.text = element_text(face = "bold", size=14), 
            strip.background = element_blank(),
            axis.text = element_text(color = "black", size=12),
            axis.title = element_text(size=12),
            legend.text = element_text(size=10),
            legend.title = element_text(size=12))  
    
    ################################################################################
    # Save figures
    ################################################################################
    pdf(glue("figures/{experiment_name}_cluster.pdf"), width=12,height=10)
    print(p1)
    dev.off()
    
    pdf(glue("figures/{experiment_name}_normal_vs_cancer_cluster.pdf"), width=18,height=10)
    print(p2)
    dev.off()
    
    message(glue("Plotting initial clustering figures"))
  }

