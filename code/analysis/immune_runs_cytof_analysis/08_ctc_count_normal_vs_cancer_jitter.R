library(ggbeeswarm)
source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/immune_runs_all_samples"
plotDirectory <- "figures/analysis_figures/immune_runs_all_samples"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)

################################################################################
# Read in CyTOF data with cluster assignments
################################################################################
sce <- readRDS(glue("{dataDirectory}/cytof_objects/immune_all_samples_with_clusters.rds"))

ctcs <- sce[,colData(sce)$cluster1 %in% c(2,3,6,7)]
# ctcs <- sce[,colData(sce)$cluster1 %in% c(9)]

plot_data <- colData(ctcs) %>% 
  as.data.frame() %>% 
  dplyr::count(collection_id,condition)

stat.test <- plot_data %>% 
  wilcox_test(n~condition) %>% 
  add_significance() %>% 
  add_xy_position()



p1 <- ggplot(plot_data,aes(x=condition,y=n))+
  geom_quasirandom(size=.1)+
  stat_boxplot(geom = "errorbar",width = 0.3,color="dodgerblue4",linewidth=.2) +
  
  stat_summary(
    fun = median, 
    geom = "crossbar", 
    width = 0.3,
    linewidth=.2,
    color = "firebrick2"
  )+
  
  stat_summary(
    fun = mean, 
    geom = "crossbar", 
    width = 0.3,
    linewidth=.2,
    color = "dodgerblue"
  )+
  
  stat_pvalue_manual(stat.test,tip.length = 0,y.position = 300)+
  labs(y="CTC Count",
       x="")+
  scale_x_discrete(labels = c("normal" = "Healthy Donors", 
                              "cancer" = "SCLC Patients"))+
  theme_classic()+
  theme(axis.title = element_text(size=8),
        axis.text = element_text(size=6))

p1

pdf_mm(glue("{plotDirectory}/ctc_condition_jitter_plot.pdf"),height=50,width=50)
print(p1)
dev.off()

tiff(glue("{plotDirectory}/ctc_condition_jitter_plot.tiff"),height=50,width=50,units = "mm",res = 600)
print(p1)
dev.off()

png(glue("{plotDirectory}/ctc_condition_jitter_plot.png"),height=50,width=50,units = "mm",res = 600)
print(p1)
dev.off()



plot_data %>% 
  dplyr::count(condition,n) %>% 
  ggplot()+
  geom_col(aes(x=n,y=nn))
