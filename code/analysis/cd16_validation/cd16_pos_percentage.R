sce <- readRDS("data/processed_data/immune_analysis/cytof_objects/immune_all_samples_object.rds")

cd16_cutoff <- 3.488845

sce$group <- ifelse(assay(sce, "exprs")["CD16", ] > cd16_cutoff, "cd16_pos", "cd16_neg")

plot_df <- colData(sce) %>% 
  as.data.frame() %>% 
  filter(condition=="cancer") %>% 
  count(collection_id,group) %>% 
  distinct() %>% 
  group_by(collection_id) %>% 
  mutate(total=sum(n),
         freq=(n/total)*100) %>% 
  filter(group == "cd16_pos") %>% 
  select(collection_id,freq)



ggplot(plot_df)+
  geom_col(aes(x=reorder(collection_id,desc(freq)),y=freq,fill=collection_id))+
  theme(axis.text.x=element_text(angle=45,hjust=1))+
  labs(x="Sample ID",y="CD16+ Percentage")
