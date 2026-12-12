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

write.csv(ctc_table,file = "data/ctc_percent_table.csv",row.names = F)
mean(ctc_table$percent_ctc)

n_cols <- 4  # Number of column pairs

df <- ctc_table
n_cols <- 4  # Number of pairs of columns across

n <- nrow(df)
rows_per_col <- ceiling(n / n_cols)

df_wide <- do.call(cbind, lapply(seq_len(n_cols), function(i) {
  start <- (i - 1) * rows_per_col + 1
  end <- min(i * rows_per_col, n)
  
  if (start > n) {
    out <- as.data.frame(
      matrix(NA, nrow = rows_per_col, ncol = ncol(df))
    )
  } else {
    out <- df[start:end, , drop = FALSE]
    if (nrow(out) < rows_per_col) {
      out[(nrow(out) + 1):rows_per_col, ] <- NA
    }
  }
  
  names(out) <- paste0(names(df), "_", i)
  out
}))




write.csv(df_wide,file = "data/ctc_percent_table_wide.csv",row.names = F)


