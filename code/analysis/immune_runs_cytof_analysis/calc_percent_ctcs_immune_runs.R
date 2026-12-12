source("source/sclc_cytof_functions.R")

set.seed(42)
################################################################################

files_to_read <- list.files("data/immune_runs_stats/")

all_data <- list()

i <- 1
for(i in 1:length(files_to_read)){
  data <- read.csv(glue("data/immune_runs_stats/{files_to_read[i]}"))
  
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


# Remove sample with spiked cells
all_data <- all_data[!grepl("CTCS",all_data$filename),]

# Remove sample with spiked cells
all_data <- all_data[!grepl("CTCS",all_data$filename),]

all_data$filename <- sapply(all_data$filename, FUN = function(x) strsplit(x, "_")[[1]][1])

all_data$filename[which(all_data$filename == "SC293")] <- "SC293-4"

all_data <- all_data %>% 
  mutate(sample_id = paste0(filename,"_",experiment_id))

# Remove sample wwith CD56+ in name
all_data <- all_data[!grepl("CD56",all_data$filename),]

# Read in ctc data
ctcs <- readRDS("data/cytof_objects/immune_runs/immune_runs_ctcs_with_subtype.rds")


levels(ctcs$patient_id)

ctcs_count <- ctcs %>% 
  colData() %>% 
  as.data.frame() %>% 
  count(sample_id)

all_data <- merge(all_data,ctcs_count,by="sample_id")



all_data <- all_data %>% 
  mutate(percent_ctc = sprintf("%.3f",(n/event_count)*100))

all_data <- merge(all_data,as.data.frame(colData(ctcs)),by="sample_id")

ctc_table <- all_data %>% 
  select(sample_id,percent_ctc) %>% 
  distinct() 

ctc_table$percent_ctc <- as.numeric(ctc_table$percent_ctc)

summary(ctc_table$percent_ctc)

ctc_table$sample_id <- sapply(ctc_table$sample_id, function(x) strsplit(x, "_")[[1]][1]) 
ctc_table$sample_id <- paste0("MDA-",ctc_table$sample_id)

write.csv(ctc_table,file = "data/immune_runs_ctc_percent_table.csv",row.names = F)

################################################################################
# Compare preprint and immune runs percentages
################################################################################

preprint_percent <- read.csv(file = "data/ctc_percent_table.csv")
immune_percent <- read.csv(file = "data/immune_runs_ctc_percent_table.csv")

joint_ctc_table <- inner_join(preprint_percent,immune_percent,by = "sample_id")

plot((joint_ctc_table[,2]),(joint_ctc_table[,3]))
abline(0, 1, col="red")

cor(joint_ctc_table[,2],joint_ctc_table[,3])

cor(log(joint_ctc_table[,2]),log(joint_ctc_table[,3]))

plot(abs(joint_ctc_table[,2]-joint_ctc_table[,3]))
abline(h=0, col="gray90")

plot(density(abs(joint_ctc_table[,2]-joint_ctc_table[,3])))

abline(v=0, col="red")
