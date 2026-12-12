################################################################################
# This script fits a logistic regression mixed-effect model for each cluster to 
# determine which condition the cluster is enriched in (i.e. Cancer vs Normal).
# Then a forest plot displaying the log odds ratio is saved.
################################################################################

cluster_diff_abundance <- function(sce,
                                   experiment_name,
                                   output_dir,
                                   markers_to_use){
  
  ################################################################################
  # Fit logistic regression mixed-effect model for each cluster
  ################################################################################
  
  data_df <- sce@colData %>% 
    as.data.frame() %>% 
    select(cluster1,condition,sample_id) 
  
  results_list <- list()
  for(curr_cluster in sort(unique(data_df$cluster1))){
    
    # binarize cluster 
    data_df$cluster <- as.factor(as.integer(data_df$cluster1 == curr_cluster))
    
    formula_str <- glue("cluster ~ condition + (1 | sample_id)")
    
    # fit model
    model <- glmer(
      formula = as.formula(formula_str),
      family = binomial(link = "logit"),
      data = data_df)
    
    # extract odds ratio, pvalue, CI and store in res
    cancer_or <- exp(fixef(model)["conditioncancer"])
    
    tidy_out <- tidy(model,effects='fixed')
    curr_pval <- tidy_out$p.value[2]
    
    lower_or <- exp(confint(model, parm = "beta_", method = "Wald")[2,][1])
    upper_or <- exp(confint(model, parm = "beta_", method = "Wald")[2,][2])
    
    res <- data.frame("cluster"=curr_cluster,"or"=cancer_or,"pval"=curr_pval,up_or=upper_or,low_or=lower_or)
    
    results_list <- append(results_list, list(res))
    
  }
  
  # Combine into one data frame
  all_results <- bind_rows(results_list)
  
  ################################################################################
  # Create plot dataframe
  ################################################################################
  
  plot_df <- all_results %>% 
    mutate(padj = p.adjust(pval), method = "BH") %>% 
    mutate(signif = ifelse(padj < 0.05, 16,1)) %>% 
    mutate(log_or = log(or)) %>% 
    mutate(log_upper_or = log(up_or)) %>% 
    mutate(log_lower_or = log(low_or)) %>% 
    mutate(star_height = ifelse(log_or > 0, log_or+.1,log_or-.1))
  
  
  plot_df$cluster <- factor(plot_df$cluster, levels = levels(data_df$cluster1))
  
  p1 <- ggplot(plot_df,aes(y=log_or,x=(cluster),color=cluster))+
    geom_point(aes(shape = factor(signif)),size=9,fill="white",show.legend = F)+
    scale_shape_manual(values = c("1" = 1, "16" = 16)) +
    geom_errorbar(aes(ymin = log_lower_or, ymax = log_upper_or), width= 0.1, linewidth = .5, show.legend = F)+
    geom_hline(yintercept = 0, linetype = 2)+
    ylim(-5,5)+
    annotate("text", x=8.4, y=-2.5, label = "Normal", angle=270,size=5) +
    annotate("text", x=8.4, y=2.5, label = "Cancer", angle=270,size=5) +
    labs(x="Cluster",
         y="log(OR)")+
    theme_classic()+
    theme(axis.text = element_text(size=18,angle = 0, hjust = 1),
          axis.title = element_text(size=20),
          axis.text.x = element_text(angle = 0, hjust = .5))
  
  ################################################################################
  # Save figures
  ################################################################################
  pdf(glue("figures/{experiment_name}_cluster1_condition_or_results.pdf"), width=10,height=5)
  print(p1)
  dev.off()
  
  png(glue("figures/{experiment_name}_cluster1_condition_or_results.png"), width=10,height=5,units="in",res=300)
  print(p1)
  dev.off()
  
  
  message(glue("Plotting differential abundance figure"))
  
  ################################################################################
  # Extract p-values
  ################################################################################
  cluster_adj_pvalues <- as.numeric(sprintf("%.4f",plot_df$padj))
  names(cluster_adj_pvalues) <- paste0("Cluster ", 1:nrow(plot_df))
  
  ################################################################################
  # Extract cancer-enriched clusters
  ################################################################################
  cancer_enriched_clusters <- plot_df %>% 
    filter(log_or > 0 & pval < .05) %>% 
    pull(cluster) %>% 
    unique() %>% 
    as.numeric()
  

  # cancer_enriched_clusters <- c(7,9,10)
  cancer_enriched_clusters <- c(7)
  
  
  ce_clusters_text <- paste0(cancer_enriched_clusters,collapse = ",")
  cat(glue("Cancer enriched clusters: {ce_clusters_text}"))
  cat("\n")
  ################################################################################
  # Cell counts
  ################################################################################
  
  total_cells_count <- ncol(sce)
  cat(glue("Total CD45-CD56+ Cells: {total_cells_count}"))
  cat("\n")
  
  cancer_enriched_count <- sum(colData(sce)$cluster1 %in% cancer_enriched_clusters)
  cat(glue("Total Cancer Enriched Cells: {cancer_enriched_count}"))
  cat("\n")
  
  cat(glue("Percent of CD45-CD56+ Cells in Cancer Enriched Clusters: {cancer_enriched_count/total_cells_count}\n"))
  cat("\n")
  
  ce_cluster_cancer_count <- sum(colData(sce)$cluster1 %in% cancer_enriched_clusters & colData(sce)$condition == "cancer")
  cat(glue("Cancer Enriched Cancer Cells: {ce_cluster_cancer_count}"))
  cat("\n")
  
  cluster7_count <- sum(colData(sce)$cluster1 == 7)
  cat(glue("Total Cluster 7 Cells: {cluster7_count}"))
  cat("\n")
  
  cluster7_cancer_count <- sum(colData(sce)$cluster1 == 7 & colData(sce)$condition == "cancer")
  cat(glue("Cluster 7 Cancer Cells: {cluster7_cancer_count}"))
  cat("\n")
  
  total_cluster7_percent <- sum(colData(sce)$cluster1 == 7)/ncol(sce)
  cat(glue("Cluster 7 out of all CD45-CD56+ Cells: {total_cluster7_percent}"))
  cat("\n")
  
  ce_cluster7_percent <- sum(colData(sce)$cluster1 == 7)/sum(colData(sce)$cluster1 %in% cancer_enriched_clusters)
  cat(glue("Cluster 7 Out of All Cancer Enriched Clusters: {ce_cluster7_percent}\n"))
  cat("\n")
  
  cluster7_cancer_percent <- cluster7_cancer_count/ce_cluster_cancer_count
  cat(glue("Cluster 7 Cancer Cells Out of All Cancer Enriched Clusters Cancer Cells: {cluster7_cancer_percent}\n"))
  cat("\n")
  
  
  saveRDS(cancer_enriched_clusters, glue("{output_dir}/{experiment_name}_cancer_enriched_clusters.rds"))
  
  message(glue("Cancer enriched clusters saved to: {output_dir}/{experiment_name}_cancer_enriched_clusters.rds"))
  
}



