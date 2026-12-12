################################################################################
# This script reads in the CyTOF data and clusters the cells into sub-populations. 
# The cells are initially clustering using the FlowSOM algorithm then merged 
# into consensus clusters. The clusters are then visualized using UMAP.
################################################################################
# markers_to_use <- CLUSTER1_MARKERS


initial_cluster_samples <- function(sce,
                                    experiment_name,
                                    output_dir,
                                    markers_to_use){
  
  # sce <- readRDS("cytof_batch_out/sce_corrected.rds")
  # sce <- readRDS("results/sce_panel2.rds")
  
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

  cat(markers_to_use,"\n")
  cat(nrow(sce),"\n")
  cat(ncol(sce),"\n")
  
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
  
  
  print(plotDR(sce,color_by = "meta12"))
  plotDR(sce,color_by = "meta12",facet_by = "experiment_id")
  plotDR(sce,color_by = "CD3")
  
  # colData(sce) %>% 
  #   as.data.frame() %>% 
  #   count(experiment_id)
  # 
  # for (mk in flagged) {
  #   v <- assay(sce, "exprs_corrected")[mk, ]
  #   tab <- sort(table(round(v, 4)), decreasing = TRUE)[1:5]
  #   cat(mk, ": top value frequencies =", tab, "\n")
  # }
  # 
  # # 2. Color UMAP by batch — streaks of a single batch = over-correction
  # plotDR(sce, "UMAP", color_by = "experiment_id")
  # 
  # # 3. Color by each flagged marker on the corrected assay
  # plotDR(sce, "UMAP", color_by = flagged, assay = "exprs_corrected")
  # 
  
  pdf(glue("figures/{experiment_name}_cluster1_delta_plot.pdf"), width=6,height=3)
  print(delta_plot)
  dev.off()
  
  png(glue("figures/{experiment_name}_cluster1_delta_plot.png"),width=6,height=3,units="in",res=300)
  print(delta_plot)
  dev.off()
  
}

cluster1_with_k <- function(sce,
                           experiment_name,
                           output_dir,
                           user_k_value=NULL){
    # user_k_value <- readline(prompt = "Enter your k value and press [Enter]: ")
    
    cat(output_dir)
    cat(user_k_value, "\n")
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
      "#4DB6AC",  # soft teal
      "#7986CB",  # indigo
      "#90A4AE",  # blue-gray
      "#D4A373",  # muted brown
      "#4DB6AC"
    )
    
    saveRDS(cluster_colors, "data/cluster_colors.rds")
    
    
    
    default_colors <- scales::hue_pal()(12)
    
    # Reorder so cluster 7 gets a more vibrant position
    # Default hue_pal gives vibrant colors at positions 1, 4, 7, 10 (red, green, teal, purple)
    # Swap cluster 7's color with cluster 1 (red) or cluster 4 (green)
    new_order <- c(1, 2, 3, 4, 5, 6, 1, 8, 9, 10, 11, 12)  # cluster 7 gets color #1 (red)
    names(default_colors) <- as.character(1:12)
    
    reordered_colors <- setNames(default_colors[new_order], as.character(1:12))
    
    default_colors <- scales::hue_pal()(12)
    print(data.frame(cluster = 1:12, color = default_colors))
    # scales::show_col(default_colors)
    
    default_colors <- scales::hue_pal()(12)
    
    # Swap cluster 7 with cluster 1 (most vibrant red-pink)
    tmp <- default_colors[7]
    default_colors[7] <- default_colors[1]
    default_colors[1] <- tmp
    
    names(default_colors) <- as.character(1:12)
    # scales::show_col(default_colors)
    
    # Plot UMAP
    p1 <- ggplot(df)+
      geom_point(aes(x=x, y=y, color=cluster1),size=.1)+
      xlab("UMAP 1")+
      ylab("UMAP 2")+
      labs(color = "Clusters")+
      scale_color_manual(values = cluster_colors, name = "Clusters")+
      theme_classic() +
      guides(color = guide_legend(override.aes = list(size=5)))+
      theme(panel.grid.minor = element_blank(), 
            strip.text = element_text(face = "bold", size=8), 
            axis.text = element_text(color = "black", size=12),
            axis.title = element_text(size=12),
            legend.text = element_text(size=10),
            legend.title = element_text(size=12))
    
    
    df$cancer_enriched <- ifelse(df$cluster1 %in% c(7), "cancer_enriched", "non-cancer_enriched")
    
    p1_opacity <- ggplot(df)+
      geom_point(aes(x=x, y=y, color=cluster1,alpha=cancer_enriched),size=.1)+
      xlab("UMAP 1")+
      ylab("UMAP 2")+
      labs(color = "Clusters")+
      scale_alpha_manual(values = c("cancer_enriched" = 1, "non-cancer_enriched" = 0.15))+
      scale_color_manual(values = default_colors, name = "Clusters")+
      theme_classic() +
      guides(color = guide_legend(override.aes = list(size=5)))+
      guides(alpha = "none")+
      theme(panel.grid.minor = element_blank(), 
            strip.text = element_text(face = "bold", size=14), 
            strip.background = element_blank(),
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
    
    pdf(glue("figures/{experiment_name}_cluster_opacity.pdf"), width=12,height=10)
    print(p1_opacity)
    dev.off()
    
    pdf(glue("figures/{experiment_name}_normal_vs_cancer_cluster.pdf"), width=18,height=10)
    print(p2)
    dev.off()
    
    png(glue("figures/{experiment_name}_cluster.png"), width=12,height=10,units="in",res=300)
    print(p1)
    dev.off()
    
    png(glue("figures/{experiment_name}_cluster_opacity.png"), width=12,height=10,units="in",res=300)
    print(p1_opacity)
    dev.off()
    
    png(glue("figures/{experiment_name}_normal_vs_cancer_cluster.png"), width=18,height=10,units="in",res=300)
    print(p2)
    dev.off()
    
    message(glue("Plotting initial clustering figures"))
  }

