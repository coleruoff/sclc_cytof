source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/immune_runs_sclc_only_wo_ido1"
plotDirectory <- "figures/analysis_figures/immune_runs_sclc_only_wo_ido1"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)

################################################################################

sce <- readRDS(glue("{dataDirectory}/cytof_objects/immune_sclc_samples_with_clusters.rds"))



plot_df <- colData(sce) %>% 
  as.data.frame() %>% 
  count(collection_id,cluster1) %>% 
  group_by(cluster1) %>% 
  mutate(total = sum(n),
         freq = (n/total)*100) %>% 
  filter(cluster1 %in% c(2,))


ggplot(plot_df)+
  geom_col(aes(x=collection_id,y=freq,fill=collection_id))+
  facet_wrap(~cluster1,ncol=1)+
  theme(axis.text.x=element_text(angle=45,hjust=1))
