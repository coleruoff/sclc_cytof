


cancer_enriched <- readRDS("data/processed_data/sclc_analysis/cytof_objects/cancer_enriched_with_clusters.rds")


cancer_enriched <- readRDS("data/processed_data/sclc_analysis/cytof_objects/cancer_enriched_with_clusters.rds")



samples_in_p678 <- cancer_enriched$collection_id %>% unique() %>% sort() %>% as.character()

plot_df$collection_id %>% unique() %>% sort()
# plot_df %>% filter(collection_id=="SC254-5")
immune_runs_samples



plot_df <- colData(cancer_enriched) %>% 
  as.data.frame() %>% 
  count(cluster2,collection_id) %>% 
  group_by(cluster2) %>% 
  mutate(freq=(n/sum(n)*100)) %>% 
  filter(collection_id %in% immune_runs_samples)
         


plot_df$cluster2 <- paste0("Cluster s",plot_df$cluster2)


plot_df$collection_id <- factor(plot_df$collection_id, levels=unique(plot_df$collection_id))

ggplot(plot_df)+
  geom_col(aes(x=collection_id,y=freq,fill = collection_id))+
  geom_text(aes(x=collection_id,label=n,y=freq+1))+
  facet_wrap(~cluster2,scales="free",nrow=3)+
  labs(x="",
       y="Proportion (%)")+
  guides(fill="none")+
  theme_classic()+
  theme(axis.text.x=element_text(angle=45,hjust=1),
        strip.text = element_text(size=16))
