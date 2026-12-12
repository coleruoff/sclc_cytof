source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/immune_runs_sclc_only_wo_ido1"
plotDirectory <- "figures/analysis_figures/immune_runs_sclc_only_wo_ido1"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)

################################################################################
#show that CD16+ and CD16- cells separate in the umap and that the SCLC markers and mutually exclusive between the 
################################################################################

CD16_pos_threshold <- 3.488845

sce <- readRDS(glue("{dataDirectory}/cytof_objects/immune_sclc_samples_wo_ido1_with_clusters.rds"))

y <- assay(sce, "exprs")

df <- data.frame(t(y), colData(sce), check.names = FALSE)

value <- ifelse("exprs" == "exprs", "expression", "exprs")

gg_df <- melt(df, value.name = "expression", variable.name = "antigen", 
              id.vars = names(colData(sce)))


cd16_pos_df <- gg_df %>%
  filter(antigen=="CD16") %>%
  mutate(cd16_pos = ifelse(expression > CD16_pos_threshold,"cd16_pos","cd16_neg")) %>%
  select(cell_id,cd16_pos)


colData(sce)$cd16_pos <- colData(sce) %>% 
  as.data.frame() %>% 
  left_join(.,cd16_pos_df,by="cell_id") %>% 
  pull(cd16_pos)

y <- assay(sce, "exprs")

df <- data.frame(t(y), colData(sce), check.names = FALSE)

value <- ifelse("exprs" == "exprs", "expression", "exprs")

gg_df <- melt(df, value.name = "expression", variable.name = "antigen", 
              id.vars = names(colData(sce)))

plot_df <- colData(sce) %>% 
  as.data.frame() %>% 
  count(cluster1,cd16_pos) %>% 
  group_by(cluster1) %>% 
  mutate(freq=(n/sum(n))*100)


p <- ggplot(plot_df)+
  geom_col(aes(x=cluster1,y=freq,fill=cd16_pos))+
  theme_classic()

pdf(glue("{plotDirectory}/immune_runs_cluster1_cd16_pos_proportions.pdf"), width=6,height=5)
print(p)
dev.off()


colData(sce) %>% 
  as.data.frame() %>% 
  count(cluster1,cd16_pos) %>% 
  group_by(cluster1) %>% 
  mutate(freq=(n/sum(n))*100) %>% 
  filter(cd16_pos=="cd16_pos") %>% 
  pull(freq) %>% 
  summary()

