################################################################################
# This script fits a logistic regression mixed-effect model for each cluster to 
# determine which condition the cluster is enriched in (i.e. Cancer vs Normal).
# Then a forest plot displaying the log odds ratio is saved.
################################################################################
source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/sclc_cytof_analysis"
plotDirectory <- "figures/analysis_figures/sclc_cytof_analysis"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)

################################################################################
# Read in data
################################################################################
sce <- readRDS(glue("{dataDirectory}/cytof_objects/sclc_all_samples_with_clusters.rds"))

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

cluster_colors <- readRDS(glue("{dataDirectory}/cluster_colors.rds"))

plot_df <- all_results %>% 
  mutate(padj = p.adjust(pval), method = "BH") %>% 
  mutate(signif = ifelse(padj < 0.05, 16,1)) %>% 
  mutate(log_or = log(or)) %>% 
  mutate(log_upper_or = log(up_or)) %>% 
  mutate(log_lower_or = log(low_or)) %>% 
  mutate(star_height = ifelse(log_or > 0, log_or+.1,log_or-.1))


p1 <- ggplot(plot_df,aes(y=log_or,x=(cluster),color=cluster))+
  geom_hline(yintercept = 0, linetype = 2,alpha=0.5,linewidth = .5)+
  geom_point(aes(shape = factor(signif)),size=3,fill="white",show.legend = F)+
  scale_shape_manual(values = c("1" = 1, "16" = 16)) +
  geom_errorbar(aes(ymin = log_lower_or, ymax = log_upper_or), width= 0.1, linewidth = 0.3, show.legend = F)+
  
  scale_color_manual(values=cluster_colors)+
  ylim(-5,5)+
  annotate("text", x=8.4, y=-2.5, label = "Normal", angle=270,size=3) +
  annotate("text", x=8.4, y=2.5, label = "Cancer", angle=270,size=3) +
  labs(x="Cluster",
       y="log(OR)")+
  theme_classic()+
  theme(axis.text = element_text(size=6,angle = 0, hjust = 1),
        axis.title = element_text(size=8),
        axis.text.x = element_text(angle = 0, hjust = .5),
          axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3))
p1
################################################################################
# Save figures
################################################################################
pdf_mm(glue("{plotDirectory}/all_samples_cluster_condition_or_results.pdf"), width=100,height=60)
print(p1)
dev.off()

################################################################################
# Extract p-values
################################################################################
cluster_adj_pvalues <- as.numeric(sprintf("%.4f",plot_df$padj))
names(cluster_adj_pvalues) <- paste0("Cluster ", 1:nrow(plot_df))

cluster_adj_pvalues

################################################################################
# Extract cancer-enriched clusters
################################################################################
cancer_enriched_clusters <- plot_df %>% 
  filter(log_or > 0) %>% 
  pull(cluster) %>% 
  unique() %>% 
  as.numeric()

saveRDS(cancer_enriched_clusters, glue("{dataDirectory}/sclc_cancer_enriched_clusters.rds"))



