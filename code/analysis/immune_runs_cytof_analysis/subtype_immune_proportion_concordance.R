source("source/sclc_cytof_functions.R")

set.seed(42)

################################################################################
# Get subtype proportions
################################################################################

################################################################################
# Read in data
################################################################################
ctcs <- readRDS("data/cytof_objects/ctcs_with_subtype.rds")

cluster_colors <- c("#dd4b33", "#F1FAEE", "#A8DADC", "#457B9D")

################################################################################
# Plot subtype proportions for each patient across all samples
################################################################################

long_patients <- as.data.frame(ctcs@colData) %>% 
  select(patient_id,sample_num) %>% 
  distinct() %>% 
  dplyr::count(patient_id) %>% 
  dplyr::filter(n > 1) %>%
  pull(patient_id) %>% 
  as.character()

samples_to_remove <- c()
# ctcs %>% 
#   colData() %>% 
#   as.data.frame() %>% 
#   count(patient_id,sample_num) %>% 
#   filter(n < 10) %>% 
#   mutate(collection_id = paste0(patient_id,"-",sample_num)) %>% 
#   pull(collection_id) %>% 
#   unique() %>% 
#   as.character()

long_data <- ctcs[,ctcs$patient_id %in% long_patients & !ctcs$collection_id %in% samples_to_remove]

# long_patients <- long_data@colData %>% 
#   as.data.frame() %>% 
#   count(patient_id,sample_num) %>% 
#   count(patient_id) %>% 
#   filter(n > 1) %>%
#   pull(patient_id)


# Calculate proportions of each subtype for each sample
subtype_proportion_df <- as.data.frame(long_data@colData) %>% 
  select(patient_id,sample_num,subtype) %>% 
  dplyr::count(patient_id,sample_num,subtype) %>% 
  group_by(patient_id,sample_num) %>% 
  mutate(total = sum(n)) %>% 
  mutate(freq = (n/total)*100) %>% 
  mutate(sample_id = paste0(patient_id,"-",sample_num)) %>% 
  as.data.frame() %>% 
  tidyr::complete(sample_id,subtype,fill=list(n=0)) %>% 
  group_by(sample_id) %>% 
  mutate(count = max(total[which(!is.na(total))])) %>% 
  dplyr::filter(!is.na(patient_id))

#Rearrange subtypes
# plot_df$subtype <- factor(plot_df$subtype, levels=c("A","N","P","Mes"))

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
# 
# 
# 
# plot_df <- plot_df %>% 
#   filter(patient_id != "MDA-SC399")
# 
# 
# subtype_proportion_df <- plot_df

subtype_proportion_df$sample_id <- sapply(subtype_proportion_df$sample_id, function(x) gsub("MDA-","",x))
subtype_proportion_df$patient_id <- sapply(subtype_proportion_df$patient_id, function(x) gsub("MDA-","",x))

subtype_proportion_df <- subtype_proportion_df %>% 
  select(-count) %>% 
  rename("label"="subtype",
         "count"="n") %>% 
  mutate("class"="subtype") %>% 
  select(patient_id,sample_id,sample_num,class,label,count,freq)

################################################################################
# Get immune cell type proportions
################################################################################


immune_proportions_df <- read.csv("data/immune_cell_type_proportions/proportions_combined_long.csv")

immune_proportions_df <- immune_proportions_df %>% 
  filter(source=="atlas",) %>% 
  rename("patient_id"="patient",
         "sample_id"="sample",
         "label"="cell_type",
         "freq"="pct_of_parent",
         "class"="parent") %>% 
  select(patient_id,sample_id,class,label,count,freq) %>% 
  filter(class != "Total immune cells")

immune_proportions_df$sample_num <- sapply(immune_proportions_df$sample_id, function(x) strsplit(x,"-")[[1]][2])

immune_proportions_df <- immune_proportions_df %>% 
  select(patient_id,sample_id,sample_num,class,label,count,freq)

# remove normals
immune_proportions_df <- immune_proportions_df[!grepl("NORMAL",immune_proportions_df$patient_id),]


# immune_proportions_df %>% 
#   group_by(sample_id,class) %>% 
#   mutate(total = sum(freq)) %>% 
#   pull(total) %>% 
#   unique()

# ################################################################################
# # Subset to common samples
# ################################################################################
# 
# common_samples <- intersect(immune_proportions_df$sample_id,subtype_proportion_df$sample_id)
# 
# subtype_proportion_df <- subtype_proportion_df %>% 
#   filter(sample_id %in% common_samples) 
# 
# immune_proportions_df <- immune_proportions_df %>% 
#   filter(sample_id %in% common_samples)

################################################################################
# Subset to common patients
################################################################################

common_patients <- intersect(immune_proportions_df$patient_id,subtype_proportion_df$patient_id)

subtype_proportion_df <- subtype_proportion_df %>% 
  filter(patient_id %in% common_patients) 

immune_proportions_df <- immune_proportions_df %>% 
  filter(patient_id %in% common_patients)


################################################################################

################################################################################
prop_df <- rbind(subtype_proportion_df,immune_proportions_df)

# get samples with >= 10 cells in all classes
samples_to_keep <- prop_df %>% 
  group_by(class,sample_id) %>% 
  mutate(class_total=sum(count)) %>% 
  filter(class_total>=10) %>% 
  select(sample_id,class) %>% 
  ungroup() %>% 
  distinct() %>% 
  count(sample_id) %>% 
  filter(n>4) %>% 
  pull(sample_id) %>% 
  unique()
  
# Get samples with >= 2 samples in each class
longitudinal_patients <- prop_df %>% 
  filter(sample_id %in% samples_to_keep) %>% 
  ungroup() %>% 
  count(patient_id,sample_num,class) %>% 
  count(patient_id) %>% 
  filter(n>=10) %>% 
  pull(patient_id)


prop_df <- prop_df %>% 
  filter(patient_id %in% longitudinal_patients & sample_id %in% samples_to_keep) %>% 
  ungroup() %>% 
  group_by(class,sample_id) %>% 
  mutate(class_total=sum(count))

my_colors <- c(
  "A" = "#dd4b33",
  "N" = "#F1FAEE",
  "P" = "#A8DADC",
  "Mes" = "#457B9D",
  "Activated" = "#e6a025",
  "Resting" = "#86cdab",
  "TIGIT+" = "#0073b3",
  "Activated+checkpoint" = "#cd3627",
  "IDO-1-" = "#9dcae3",
  "IDO-1+" = "#9a1b1f"
)



prop_df$label <- factor(prop_df$label, levels = c("Resting","Activated","TIGIT+",
                                                  "Activated+checkpoint","IDO-1+","IDO-1-",
                                                  "A","N","P","Mes"))



prop_df$sample_num <- factor(prop_df$sample_num, levels = as.character(c(1:20)))

p <- ggplot(prop_df)+
  geom_col(aes(x=sample_num,y = freq,fill=label))+
  facet_grid(class~patient_id,scales="free")+
  scale_fill_manual(values=my_colors)+
  theme_classic()+
  geom_text(aes(x=sample_num,label=class_total,y = 105)) 

p

prop_df$label %>% unique()


pdf("figures/test.pdf", width=10,height=10)
print(p)
dev.off()



df <- prop_df %>%
  group_by(patient_id) %>%
  mutate(sample_point = as.character(dense_rank(sample_num))) %>%
  ungroup()



p <- ggplot(df)+
  geom_col(aes(x=(sample_point),y = freq,fill=label))+
  facet_grid(class~patient_id,scales="free")+
  scale_fill_manual(values=my_colors)+
  theme_classic()+
  geom_text(aes(x=sample_point,label=class_total,y = 105)) 

p
colnames(df)


temp <- df %>% 
  select(patient_id,sample_point,class,class,label,freq) %>% 
  mutate(label = paste0(class,"_",label)) %>% 
  pivot_wider(id_cols = c("patient_id","class","label"),names_from = sample_point,values_from = freq) 


temp[is.na(temp)] <- 0

temp <- temp %>% 
  mutate(delta=`2`-`1`) %>% 
  filter(!is.na(delta)) %>% 
  # mutate(label = paste0(class,"_",label)) %>% 
  select(patient_id,label,delta) %>%
  distinct() %>% 
  pivot_wider(id_cols = patient_id, names_from = label,values_from = delta) %>% 
  column_to_rownames("patient_id")


Heatmap((temp), name = "Percent Difference",cluster_rows = F,cluster_columns = F)





Heatmap(cor(temp),column_km = 4,row_km=4)



ht1 <- Heatmap(cor(temp, method = "spearman"),name = "Spearman\nCorrelation",
        rect_gp = gpar(
          col = "black",   # border color
          lwd = 0.5         # border width
        ))

ht2 <- Heatmap(cor(temp, method = "pearson"),name = "Pearson\nCorrelation",
        rect_gp = gpar(
          col = "black",   # border color
          lwd = 0.5         # border width
        ))

ht1+ht2
# Quick visual comparison
pdf("pearson_vs_spearman_comparison.pdf", width = 16, height = 8)
par(mfrow = c(1, 2))
ht1
ht2
dev.off()

