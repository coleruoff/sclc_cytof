cleanup_protein_name <- function(x){
  
  x <- toupper(x)
  
  x <- gsub("-","",x)
  
  if(x=="TMUC1"){
    x <- "MUC1"
  } else if(x=="PYAP1"){
    x <- "PYAP"
  } else if(x=="TWIST1"){
    x <- "TWIST"
  }
  
  return(x)
}

################################################################################
# This script reads in all CyTOF FCS files along with the metadata associated 
# with each experiment. Files are filtered based on the focus of the analysis 
# then saved as a SingleCellExperiment which is subjected to QC in the next step.
################################################################################
source("source/sclc_cytof_functions.R")

set.seed(42)
################################################################################
# This function creates metadata for each file that acts as linker to full 
# metadata csv
################################################################################
create_metadata <- function(files,experiment_id){
  
  filenames <- as.character(files)
  
  # sample information
  data_id <- gsub("_norm_CD45-CD56\\+", "", gsub("\\.fcs$", "", filenames))
  
  data_id <- sapply(data_id, FUN = function(x) strsplit(x,"/")[[1]][5])
  
  data_id <- sapply(data_id, FUN = function(x) strsplit(x,"_")[[1]][1])
  
  data_id <- paste0(data_id,"_",experiment_id)
  
  experiment_metadata <- data.frame(cbind(filenames,data_id))
  rownames(experiment_metadata) <- NULL
  
  return(experiment_metadata)
}

################################################################################
# Read in experiment IDs
################################################################################

all_experiments <- list.files("data/cytof_raw_data/preprint_runs/")
# all_experiments <- all_experiments[-which(all_experiments == "reference_files")]
# all_experiments <- all_experiments[!grepl("old",all_experiments)]


# all_experiments <- all_experiments[-length(all_experiments)]
################################################################################
# Meta-data: marker information
################################################################################

marker_info <- read.csv("data/cytof_panel_tables/sclc_primary_panel.csv")
marker_info <- data.frame(marker_info, stringsAsFactors = FALSE)

marker_info$antigen <- sapply(marker_info$antigen, function(x) cleanup_protein_name(x))

marker_info <- marker_info %>%
  filter(marker_class!="none") 
# markers_to_use <- marker_info$fcs_colname

markers_to_use <- marker_info %>% 
  filter(marker_class!="none") %>% 
  pull(antigen)

################################################################################
# Read in all CyTOF files
################################################################################

all_metadata <- list()
all_files <- c()
all_flowsets <- list()

curr_experiment <- all_experiments[1]

expr_markers <- list()
for(curr_experiment in all_experiments){
  curr_experiment_id <- strsplit(curr_experiment, "_")[[1]][2]
  
  # Get fcs file names of current experiment
  curr_files <- list.files(glue("data/cytof_raw_data/preprint_runs/{curr_experiment}"), pattern = "\\.fcs$", full.names = T)
  
  curr_flowSet <- read.flowSet(curr_files, transformation = FALSE, truncate_max_range = FALSE)
  
  # Subset flowSet to include only selected markers
  # Apply subsetting to each flowFrame, use same markers for each experiment
  curr_flowSet_subset <- fsApply(curr_flowSet, function(ff) {
    
    protein_names <- ff@parameters@data$desc[ff@parameters@data$name %in% colnames(ff)]
    
    for(i in 1:length(protein_names)){
      if(grepl("_",protein_names[i])){
        protein_names[i] <- strsplit(protein_names[i],"_")[[1]][2]
      }
    }
    
    protein_names <- unname(unlist(sapply(protein_names, function(x) cleanup_protein_name(x))))
    
    colnames(ff) <- protein_names
    
    
    ff[, colnames(ff) %in% markers_to_use]
  })
  
  expr_markers[[curr_experiment]] <- colnames(curr_flowSet_subset)
  
  # Append current flowset
  all_flowsets <- append(all_flowsets,curr_flowSet_subset)
  
  # Append current file names
  all_files <- append(all_files, curr_files)
  
  # Create and append current metadata
  all_metadata <- append(all_metadata, list(create_metadata(curr_files,curr_experiment_id)))
}


shared_markers <- Reduce(intersect,expr_markers)


all_flowsets <- lapply(all_flowsets, function(ff) {
  
  ff[, shared_markers]
})


# Merge all flowsets together
final_flowset <- Reduce(rbind2, all_flowsets)

# add clinical metadata
all_metadata <- do.call(rbind, all_metadata)
clinical_metadata <- read.csv("data/cytof_metadata.csv")

# Select the clinical metadata rows and cols you want to keep
clinical_metadata <- clinical_metadata[,1:13]

# Merge file info with metadata by data_id
all_metadata <- merge(clinical_metadata, all_metadata, by = "data_id")

# Trim filenames in metadata
all_metadata$filenames <- sapply(all_metadata$filenames, FUN = function(x) strsplit(x, "/")[[1]][[5]])

################################################################################
# Check for missing data
################################################################################

# Entries metadata CSV that don't have files
clinical_metadata$data_id[!clinical_metadata$data_id %in% all_metadata$data_id]

# Files that aren't in metadata csv
names(final_flowset@frames)[!names(final_flowset@frames) %in% all_metadata$filenames]

################################################################################
# Only retain files/samples that appear in both flowset and metadata
################################################################################
# pe_samples_to_keep <- c("SC443-1P")

# Filter out non-blood samples
# all_metadata <- all_metadata[all_metadata$sample_type == "blood" | all_metadata$collection_id %in% pe_samples_to_keep,]
all_metadata <- all_metadata[all_metadata$sample_type == "blood",]

files_to_keep <- intersect(all_metadata$filenames,names(final_flowset@frames))

final_flowset <- final_flowset[files_to_keep]

metadata_to_use <- all_metadata %>% 
  dplyr::filter(filenames %in% files_to_keep)

################################################################################
# Generate SingleCellExperiment object
################################################################################
#Get colnames for metadata factors
factor_colnames <- colnames(metadata_to_use)[-which(colnames(metadata_to_use) == "filenames")]
factor_colnames <- factor_colnames[-which(colnames(metadata_to_use) == "data_id")]

# construct SingleCellExperiment
# debugonce(prepData)

marker_info <- marker_info %>% 
  filter(antigen %in% shared_markers)


state_markers <- marker_info %>% 
  filter(marker_class=="state") %>% 
  pull(antigen)

saveRDS(state_markers, "data/state_markers.rds")

# debugonce(prepData)
sce <- prepData(final_flowset, panel = marker_info, md=metadata_to_use, features = marker_info$antigen,
                md_cols = list(file = "filenames", id = "data_id", factors = factor_colnames),
                transform = T,panel_cols = list(channel = "antigen", antigen = "antigen", class = "marker_class"),
                FACS = T)

dim(sce)
sce$tarla[which(sce$tarla == "NA ")] <- NA

dir.create("data/cytof_objects/")

saveRDS(sce, "data/cytof_objects/sclc_all_samples_object_no_qc.rds")


