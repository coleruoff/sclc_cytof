library(patchwork)
library(cowplot)

sce <- readRDS("data/processed_data/immune_analysis/cytof_objects/immune_sclc_samples_with_clusters.rds")

cd16_cutoff <- 3.488845

sce$group <- ifelse(assay(sce, "exprs")["CD16", ] > cd16_cutoff, "cd16_pos", "cd16_neg")


plot_df <- colData(sce) %>% 
  as.data.frame() %>% 
  filter(cluster1 %in% c(4)) %>% 
  count(patient_id,group) %>% 
  # group_by(patient_id) %>% 
  mutate(total = sum(n),
         freq=n/total)


patient_order <- plot_df$patient_id %>% unique() %>% as.character()

plot_df$patient_id <- factor(plot_df$patient_id,levels=patient_order)

plot_df$group <- glue("cluster4 ({plot_df$group})")

p1 <- ggplot(plot_df)+
  geom_col(aes(x=patient_id,y=freq,fill=patient_id))+
  facet_wrap(~group,nrow=2)

p1
#################

plot_df <- colData(sce) %>% 
  as.data.frame() %>% 
  filter(cluster1 %in% c(5)) %>% 
  count(patient_id,group) %>% 
  # group_by(patient_id) %>% 
  mutate(total = sum(n),
         freq=n/total)


patient_order <- plot_df$patient_id %>% unique() %>% as.character()

plot_df$patient_id <- factor(plot_df$patient_id,levels=patient_order)

plot_df$group <- "cluster5"

p2 <- ggplot(plot_df)+
  geom_col(aes(x=patient_id,y=freq,fill=patient_id))+
  facet_wrap(~group,nrow=2)

p2


source("source/sclc_cytof_functions.R")

set.seed(42)
################################################################################

files_to_read <- list.files("data/run_stats/")

all_data <- list()

for(i in 1:length(files_to_read)){
  data <- read.csv(glue("data/run_stats/{files_to_read[i]}"))
  
  data <- data[,c(which(grepl("FCS",colnames(data))),which(grepl("pop",colnames(data))),which(grepl("experiment_id",colnames(data))))]
  colnames(data) <- c("filename","event_count","experiment_id")
  
  all_data <- append(all_data,list(data))
  
}

all_data <- do.call(rbind,all_data)

# Remove cell lines
all_data <- all_data[!(grepl("NJH",all_data$filename)|
                         grepl("H1105",all_data$filename)|
                         grepl("H526",all_data$filename)|
                         grepl("MRC5",all_data$filename)|
                         grepl("H196",all_data$filename)|
                         grepl("Unassign",all_data$filename)|
                         grepl("PE",all_data$filename)),]

# Subset to only cancer samples
all_data <- all_data[grepl("SC",all_data$filename),]

all_data$filename <- sapply(all_data$filename, FUN = function(x) strsplit(x, "_")[[1]][1])

all_data$filename[which(all_data$filename == "SC293")] <- "SC293-4"

all_data <- all_data %>% 
  mutate(sample_id = paste0(filename,"_",experiment_id))

# Read in ctc data
ctcs <- readRDS("data/cytof_objects/ctcs_with_subtype.rds")

levels(ctcs$patient_id)

ctcs_count <- ctcs %>% 
  colData() %>% 
  as.data.frame() %>% 
  dplyr::count(sample_id)

all_data <- merge(all_data,ctcs_count,by="sample_id")


all_data$patient_id <- sapply(all_data$sample_id, function(x) strsplit(x, "-")[[1]][1])


temp_ctc_table <- all_data %>% 
  select(patient_id,n,event_count) %>% 
  group_by(patient_id) %>% 
  mutate(total_n = sum(n),
         total_count = sum(event_count)) %>% 
  select(patient_id,total_n,total_count) %>% 
  mutate(percent_ctc = sprintf("%.3f",(total_n/total_count)*100)) %>% 
  filter(patient_id %in% plot_df$patient_id) %>% 
  distinct()

View(temp_ctc_table)

temp_ctc_table$patient_id <- factor(temp_ctc_table$patient_id,levels=patient_order)

p3 <- ggplot(temp_ctc_table)+
  geom_col(aes(x=patient_id,y=percent_ctc,fill=patient_id))
  




# Force a 1-column vertical stack with perfectly aligned axes
plot_grid(plotlist=list(p1, p2, p3), ncol = 1, align = "v",rel_heights = c(.5,.25,.25))
