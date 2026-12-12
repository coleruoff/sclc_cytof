# when you get a chance, could you make a barplot for only the DLL3 levels in CTCs of these patients?  Samples


samples_to_use <- paste0("MDA-",c("SC254","SC442","SC524","SC454","SC487"))

sce <- readRDS("data/processed_data/sclc_analysis/cytof_objects/ctcs_with_subtype.rds")




y <- assay(sce, "exprs")

df <- data.frame(t(y), colData(sce), check.names = FALSE)

value <- ifelse("exprs" == "exprs", "expression", "exprs")

gg_df <- melt(df, value.name = "expression", variable.name = "antigen", 
              id.vars = names(colData(sce)))



plot_df <- gg_df %>% 
  filter(patient_id %in% samples_to_use & antigen=="DLL3") %>% 
  group_by(collection_id) %>% 
  # mutate(scaled_expr = scale(expression)) %>% 
  mutate(mean_expr = mean(expression)) %>% 
  select(collection_id,patient_id,antigen,mean_expr) %>% 
  distinct()

n <- 10

palette <- brewer.pal(5, "PuRd")


p <- ggplot(plot_df)+
  geom_col(aes(x=collection_id,y=mean_expr,fill=patient_id),color='black')+
  theme_classic()+
  scale_fill_manual(values=palette)+
  labs(x="Sample ID",
       y="Mean DLL3 Expression",
       fill="Patient")

p
ggsave("figures/sclc_analysis/patient_dll3_barplot.pdf",
       p,
       height=5,width=12)
 
