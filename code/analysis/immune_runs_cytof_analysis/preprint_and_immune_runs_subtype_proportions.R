################################################################################
# This script plots barplots displaying the proportion of cell of each subtype
# in each sample from longitudinal patients
################################################################################
source("source/sclc_cytof_functions.R")

set.seed(42)
################################################################################
# Read in data
################################################################################
ctcs <- readRDS("data/cytof_objects/ctcs_with_subtype.rds")

immune_ctcs <- readRDS(glue("data/cytof_objects/immune_runs/immune_runs_ctcs_with_subtype.rds"))

colData(immune_ctcs) %>% 
  as.data.frame() %>% 
  filter(patient_id=="SC500") %>% 
  count(experiment_id)

cluster_colors <- c("#dd4b33", "#F1FAEE", "#A8DADC", "#457B9D")

################################################################################
# Plot subtype proportions for each patient across all samples
################################################################################

samples_to_compare <- c("MDA-SC442-3", "MDA-SC435-1", "MDA-SC501-4", "MDA-SC582-1", "MDA-SC591-1")

preprint_md <- as.data.frame(ctcs@colData) %>% 
  mutate(runs = "preprint")

immune_md <- as.data.frame(immune_ctcs@colData) %>% 
  mutate(runs = "immune")

immune_md$patient_id <- paste0("MDA-",immune_md$patient_id)
immune_md$collection_id <- paste0("MDA-",immune_md$collection_id)

common_cols <- intersect(colnames(preprint_md),colnames(immune_md))

all_md <- rbind(preprint_md[,common_cols],immune_md[,common_cols])

# 
# long_patients <- all_md %>%
#   select(patient_id,sample_num) %>%
#   distinct() %>%
#   dplyr::count(patient_id) %>%
#   dplyr::filter(n > 1) %>%
#   pull(patient_id) %>%
#   as.character()
# 
# samples_to_remove <- all_md %>%
#   count(patient_id,sample_num) %>%
#   filter(n < 10) %>%
#   mutate(collection_id = paste0(patient_id,"-",sample_num)) %>%
#   pull(collection_id) %>%
#   unique() %>%
#   as.character()
# 
# long_data <- ctcs[,ctcs$patient_id %in% long_patients & !ctcs$collection_id %in% samples_to_remove]
# 
# long_data <- all_md %>%
#   filter(patient_id %in% long_patients & !(collection_id %in% samples_to_remove))
# 
# long_patients <- all_md %>%
#   count(patient_id,sample_num) %>%
#   count(patient_id) %>%
#   filter(n > 1) %>%
#   pull(patient_id)
# 
# samples_to_compare <- long_patients

#Calculate proportions of each subtype for each sample
plot_df <- all_md %>% 
  filter(collection_id %in% samples_to_compare) %>% 
  select(collection_id,sample_num,subtype,runs) %>% 
  dplyr::count(collection_id,sample_num,subtype,runs) %>% 
  group_by(collection_id,sample_num,runs) %>% 
  mutate(total = sum(n)) %>% 
  mutate(freq = (n/total)*100) 
  # mutate(sample_id = paste0(patient_id,"-",sample_num)) %>% 
  # as.data.frame() %>%
  # tidyr::complete(runs,subtype,fill=list(n=0)) 
  # group_by(sample_id) %>% 
  # mutate(count = max(total[which(!is.na(total))])) %>% 
  # dplyr::filter(!is.na(patient_id))

#Rearrange subtypes
plot_df$subtype <- factor(plot_df$subtype, levels=c("A","N","P","Mes"))

#Change sample number to sample order
# df_renumbered <- plot_df %>%
#   select(patient_id,sample_num) %>% 
#   distinct() %>% 
#   group_by(patient_id) %>%
#   arrange(sample_num, .by_group = TRUE) %>%
#   mutate(new_sample_id = row_number()) %>%
#   ungroup() %>% 
#   select(sample_id,new_sample_id)


# plot_df <- merge(plot_df,df_renumbered,by="sample_id")

# plot_df$new_sample_id <- factor(plot_df$new_sample_id)

# plot_df <- plot_df %>% 
#   filter(plot_df$patient_id %in% long_patients)

# plot_df$patient_id <- factor(plot_df$patient_id, 
#                              levels=c("MDA-SC392","MDA-SC430","MDA-SC293","MDA-SC338","MDA-SC500","MDA-SC454","MDA-SC501","MDA-SC547","MDA-SC254"))


# plot_df <- plot_df %>% 
#   filter(patient_id != "MDA-SC399")

unique(plot_df$patient_id)


plot_df$runs <- factor(plot_df$runs , levels = c("preprint","immune"))

p <- ggplot(plot_df)+
  geom_col(aes(x=runs,y=freq,fill=subtype))+
  facet_wrap(~collection_id)+
  geom_text(aes(label=total,x=runs), y=102,size = 3)+
  ylim(0,105)+
  scale_fill_manual(name = "Subtype",values=cluster_colors)+
  labs(x="Sample Number",
       y="Percentage",
       fill="Subtype")+
  theme_classic()+
  theme(axis.title = element_text(size=20),
        axis.text = element_text(size=12, color="black"),
        strip.text = element_text(face = "bold", size=12), 
        strip.background = element_blank(),
        legend.title = element_text(size=20),
        legend.text = element_text(size=18))


p

ggsave(p)


plot_df

ggpaired(plot_df, x="runs",y="freq",id="collection_id",fill=
           "subtype")+
  facet_wrap(~subtype)+
  scale_fill_manual(name = "Subtype",values=cluster_colors)+
  stat_compare_means()+
  ylim(0,100)
