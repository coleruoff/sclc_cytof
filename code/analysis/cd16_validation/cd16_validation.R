
#show that CD16+ and CD16- cells separate in the umap and that the SCLC markers and mutually exclusive between the 

sce <- readRDS("data/processed_data/immune_analysis/cytof_objects/immune_sclc_samples_with_clusters.rds")

rownames(sce)
# og_sce <- readRDS("data/processed_data/sclc_analysis/cytof_objects/sclc_all_samples_with_clusters.rds")


# intersect(rownames(sce),cleanup_marker_names(rownames(og_sce)))
# sce <- sce[,!colData(sce)$collection_id %in% c("SC591-1","SC254-5")]


y <- assay(sce, "exprs")

df <- data.frame(t(y), colData(sce), check.names = FALSE)

value <- ifelse("exprs" == "exprs", "expression", "exprs")

gg_df <- melt(df, value.name = "expression", variable.name = "antigen", 
              id.vars = names(colData(sce)))



plot_df <- gg_df %>% 
  filter(antigen %in% c("CD16","SSTR2")) %>% 
  select(cell_id,antigen,expression) %>% 
  pivot_wider(id_cols = c("cell_id"),names_from = "antigen",values_from = "expression") 


ggplot(plot_df)+
  geom_point(aes(x=CD16,y=SSTR2))

# library(dplyr)
# 
# # Otsu thresholding function
# otsu_threshold <- function(x, bins = 256) {
#   
#   x <- x[is.finite(x)]
#   
#   if (length(unique(x)) < 2) {
#     return(NA_real_)
#   }
#   
#   h <- hist(x, breaks = bins, plot = FALSE)
#   
#   counts <- h$counts
#   values <- h$mids
#   
#   # Normalize histogram
#   prob <- counts / sum(counts)
#   
#   # Cumulative probabilities
#   w1 <- cumsum(prob)
#   w2 <- 1 - w1
#   
#   # Cumulative means
#   mu1 <- cumsum(prob * values) / w1
#   mu2 <- (sum(prob * values) - cumsum(prob * values)) / w2
#   
#   # Between-class variance
#   variance <- w1 * w2 * (mu1 - mu2)^2
#   
#   # Find optimal threshold
#   threshold <- values[which.max(variance)]
#   
#   return(threshold)
# }


# Classify CD16 expression for each patient
# df_cd16 <- gg_df %>%
#   filter(antigen == "CD16") %>%
#   group_by(patient_id) %>%
#   mutate(
#     cd16_threshold = otsu_threshold(expression),
#     cd16_status = ifelse(
#       expression > cd16_threshold,
#       "CD16+",
#       "CD16-"
#     )
#   ) %>%
#   ungroup()

# ggplot(gg_df %>% 
#          filter(antigen %in% c("CD16")) %>% 
#          group_by(collection_id,group,antigen) %>% 
#          mutate(mean_expr = mean(expression)) %>% 
#          select(collection_id,group,antigen,mean_expr) %>% 
#          distinct())+
#   geom_density(aes(x=mean_expr))

# 
# gg_df %>%
#   filter(antigen=="CD16") %>%
#   select(patient_id,antigen,expression)
#   ggplot() +
#   geom_density(aes(x=expression,fill=patient_id),alpha=.2)




colData(sce) %>% 
  as.data.frame() %>% 
  count(cd16_pos,cluster1) %>% 
  group_by(cluster1) %>% 
  mutate(total=sum(n),freq=n/total)


cd16_pos_df <- gg_df %>%
  filter(antigen=="CD16") %>%
  mutate(cd16_pos = ifelse(expression > 3.488845,"cd16_pos","cd16_neg")) %>%
  select(cell_id,cd16_pos)


colData(sce)$cd16_pos <- colData(sce) %>% 
  as.data.frame() %>% 
  left_join(.,cd16_pos_df,by="cell_id") %>% 
  pull(cd16_pos)

# 
# colData(sce) %>% 
#   as.data.frame() %>% 
#   count(cluster1) %>% 
#   mutate(total=sum(n),freq=n/total) 
# 
# 
# plot_df <- colData(sce) %>% 
#   as.data.frame() %>% 
#   filter(cluster1==5) %>% 
#   count(patient_id) %>% 
#   mutate(total=sum(n),freq=n/total) 
# 
# ggplot(plot_df)+
#   geom_col(aes(x=patient_id,y=freq,fill=patient_id))

################################################################################
# subset 2,3,6
################################################################################

sclc_markers <- c("ASCL1","NEUROD1","POU2F3","SSTR2","MUC1","DLL3","PYAP1","PDL1")
temp <- sce[,colData(sce)$cluster1 %in% c(2,3,6)]

y <- assay(temp, "exprs")

df <- data.frame(t(y), colData(temp), check.names = FALSE)

value <- ifelse("exprs" == "exprs", "expression", "exprs")

gg_df <- melt(df, value.name = "expression", variable.name = "antigen", 
              id.vars = names(colData(temp)))


gg_df %>%
  filter(antigen %in% sclc_markers) %>% 
  mutate(expression=log2(expression)) %>% 
  ggviolin(.,x="cd16_pos",y="expression",fill="cd16_pos",draw_quantiles = 0.5)+
  facet_wrap(~cluster1,scales="free")+
  stat_compare_means()

gg_df %>%
  filter(antigen %in% sclc_markers) %>% 
  group_by(collection_id,cd16_pos,antigen) %>% 
  mutate(mean_expr = mean(expression)) %>% 
  select(collection_id,cd16_pos,antigen,mean_expr) %>% 
  distinct() %>% 
  ggboxplot(.,x="cd16_pos",y="mean_expr",fill="cd16_pos",draw_quantiles = 0.5)+
  facet_wrap(~antigen,scales="free")+
  stat_compare_means()
################################################################################
# subset 4 and 5
################################################################################
temp <- sce[,colData(sce)$cluster1 %in% c(4,5)]

colData(temp)$group <- ifelse(colData(temp)$cluster1==4,colData(temp)$cd16_pos,colData(temp)$cluster1)

y <- assay(temp, "exprs")

df <- data.frame(t(y), colData(temp), check.names = FALSE)

value <- ifelse("exprs" == "exprs", "expression", "exprs")

gg_df <- melt(df, value.name = "expression", variable.name = "antigen", 
              id.vars = names(colData(temp)))





gg_df %>%
  filter(antigen %in% sclc_markers) %>% 
  mutate(expression=log10(expression)) %>%
  ggboxplot(.,x="group",y="expression",fill="group",draw_quantiles = 0.5)+
  facet_wrap(~antigen,scales="free")+
  labs(y="log10(expression)")+
  stat_compare_means(comparisons = list(c("cd16_pos","cd16_neg"),c("cd16_pos","5"),c("cd16_neg","5")))


gg_df %>%
  filter(antigen %in% sclc_markers) %>% 
  group_by(collection_id,group,antigen) %>% 
  mutate(mean_expr = mean(expression)) %>% 
  select(collection_id,group,antigen,mean_expr) %>% 
  distinct() %>% 
  ggboxplot(.,x="group",y="mean_expr",fill="group",draw_quantiles = 0.5)+
  facet_wrap(~antigen,scales="free")+
  stat_compare_means(comparisons = list(c("cd16_pos","cd16_neg"),c("cd16_pos","5"),c("cd16_neg","5")))



gg_df %>%
  filter(antigen %in% c("IR191","IR193")) %>%
  group_by(collection_id,group,antigen) %>% 
  mutate(mean_expr = mean(expression)) %>% 
  select(collection_id,antigen,mean_expr) %>% 
  distinct() %>% 
  ggboxplot(.,x="group",y="mean_expr",fill="group",draw_quantiles = 0.5)+
  facet_wrap(~antigen,scales="free")+
  stat_compare_means(comparisons = list(c("cd16_pos","cd16_neg"),c("cd16_pos","5"),c("cd16_neg","5")))

gg_df %>%
  # filter(antigen %in% signif_comp) %>% 
  group_by(collection_id,cluster1,antigen) %>% 
  mutate(mean_expr = mean(expression)) %>% 
  select(collection_id,antigen,mean_expr) %>% 
  distinct() %>% 
  ggboxplot(.,x="cluster1",y="mean_expr",fill="cluster1",draw_quantiles = 0.5)+
  facet_wrap(~antigen,scales="free")+
  stat_compare_means()





signif_comp <- gg_df %>%
  group_by(collection_id,cluster1,antigen) %>% 
  mutate(mean_expr = mean(expression)) %>% 
  select(collection_id,antigen,mean_expr) %>% 
  distinct() %>% 
  group_by(antigen) %>% 
  wilcox_test(mean_expr~cluster1) %>% 
  adjust_pvalue(method="BH") %>% 
  filter(p.adj<.1) %>% 
  pull(antigen)




markers_to_use

rownames(sce)

















# colData(sce)$cd16_pos <- cd16_pos_df$cd16_pos


CATALYST::plotDR(sce, color_by = "cd16_pos")



temp <- runDR(temp, "UMAP", cells = 5e3, features = markers_to_use)

CATALYST::plotDR(temp, color_by = "cd16_pos")

  




y <- assay(temp, "exprs")

df <- data.frame(t(y), colData(temp), check.names = FALSE)

value <- ifelse("exprs" == "exprs", "expression", "exprs")

gg_df <- melt(df, value.name = "expression", variable.name = "antigen", 
              id.vars = names(colData(temp)))


markers_to_use

rownames(sce)
sclc_markers <- c("ASCL1","NEUROD1","POU2F3","SSTR2","MUC1","DLL3","PYAP1","PDL1")
gg_df %>%
  filter(antigen %in% sclc_markers) %>% 
  group_by(collection_id,cd16_pos,antigen) %>% 
  mutate(mean_expr = mean(expression)) %>% 
  select(collection_id,cd16_pos,antigen,mean_expr) %>% 
  distinct() %>% 
  ggviolin(.,x="cd16_pos",y="mean_expr",fill="cd16_pos",draw_quantiles = 0.5)+
  facet_wrap(~antigen,scales="free")+
  stat_compare_means()
    

gg_df %>%
  filter(antigen %in% sclc_markers) %>% 
  ggviolin(.,x="cd16_pos",y="expression",fill="cd16_pos",draw_quantiles = 0.5)+
  facet_wrap(~antigen,scales="free")+
  stat_compare_means()

    
gg_df$group 
gg_df %>%
  filter(antigen %in% sclc_markers) %>% 
  ggboxplot(.,x="group",y="expression",fill="group",draw_quantiles = 0.5)+
  facet_wrap(~antigen,scales="free")+
  stat_compare_means(comparisons = list(c("cd16_pos","cd16_neg"),c("cd16_pos","5"),c("cd16_neg","5")))
    
    

