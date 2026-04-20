cleanup_marker_names <- function(names){
  
  og_names <- names
  
  names <- unname(sapply(names, function(x) {
    ifelse(grepl("_",x),strsplit(x,"_")[[1]][2],x)
  }))
    
  names <- gsub("-","",names)
  
  names[is.na(names)] <- og_names[is.na(names)] 
  
  
  
  return(toupper(names))
}

create_metadata <- function(files,experiment_id){
  
  filenames <- as.character(files)
  
  # sample information
  data_id <- gsub("_norm_CD45-CD56\\+", "", gsub("\\.fcs$", "", filenames))
  
  data_id <- sapply(data_id, FUN = function(x) strsplit(x,"/")[[1]][length(strsplit(x,"/")[[1]])])
  
  data_id <- sapply(data_id, FUN = function(x) strsplit(x,"_")[[1]][1])
  
  data_id <- paste0(data_id,"_",experiment_id)
  
  experiment_metadata <- data.frame(cbind(filenames,data_id))
  rownames(experiment_metadata) <- NULL
  
  return(experiment_metadata)
}



create_cytof_sce_object <- function(experiment_name = NULL,
                                    fcs_data_path = NULL,
                                    cytof_panel_path = NULL,
                                    metadata_file = NULL,
                                    output_dir = NULL){
  
  #' Create a CyTOF SingleCellExperiment (SCE) object
  #'
  #' @param experiment_name 
  #' @param fcs_data_path 
  #' @param cytof_panel_path 
  #' @param metadata_file 
  #' @param output_dir 
  #'
  #' @return SCE object
  #' 
  #' @examples
  #' create_cytof_sce_object(experiment_name = "primary_sclc_runs",
  #' fcs_data_path = "data/cytof_raw_data/",
  #' cytof_panel_path = "data/cytof_panel_tables/sclc_primary_panel.csv",
  #' metadata_file = "data/cytof_metadata.csv",
  #' output_dir = "data/cytof_objects/")
  
  ################################################################################
  # Check for required function inputs
  ################################################################################
  
  if(is.null(fcs_data_path)){
    stop("Path to .fcs files required (fcs_data_path)")
  }
  
  if(is.null(cytof_panel_path)){
    stop("Path to cytof panel .csv file required (cytof_panel_path)")
  }
  
  if(is.null(metadata_file)){
    stop("Path to cytof metadata .csv file required (metadata_file)")
  }
  
  if(is.null(output_dir)){
    stop("Output directory required (output_dir)")
  }
  
  if(is.null(experiment_name)){
    stop("Experiment name required (experiment_name)")
  }
  
  ################################################################################
  # Read in experiment IDs
  ################################################################################
  
  all_experiments <- list.files(fcs_data_path)
  all_experiments <- all_experiments[grepl("experiment_",all_experiments)]
  
  ################################################################################
  # Meta-data: marker information
  ################################################################################
  
  marker_info <- read.csv(cytof_panel_path)
  marker_info <- data.frame(marker_info, stringsAsFactors = FALSE)
  
  marker_info$antigen <- cleanup_marker_names(marker_info$antigen)
  
  marker_info$fcs_colname <- marker_info$antigen
  
  # markers_to_use <- marker_info$antigen
  
  ################################################################################
  # Read in all CyTOF files
  ################################################################################
  
  all_metadata <- list()
  all_files <- c()
  all_flowsets <- list()
  
  all_markers_list <- list()
  for(curr_experiment in all_experiments){
    cat(curr_experiment,"\n")
    curr_experiment_id <- strsplit(curr_experiment, "_")[[1]][2]
    
    # Get fcs file names of current experiment
    curr_files <- list.files(glue("{fcs_data_path}/{curr_experiment}"), pattern = "\\.fcs$", full.names = T)
    
    curr_flowSet <- read.flowSet(curr_files, transformation = FALSE, truncate_max_range = FALSE)
    
    curr_flowSet <- fsApply(curr_flowSet, function(ff) {
      
      ff@parameters@data$desc <- cleanup_marker_names(ff@parameters@data$desc)
      colnames(ff) <- ff@parameters@data$desc
      
      return(ff)
    })
    
    
    protein_names <- unname(curr_flowSet@frames[[curr_flowSet@phenoData@data$name[1]]]@parameters@data$desc)
    
    if("ECAD" %in% protein_names & "TIGIT" %in% protein_names){
      cat(glue("{curr_experiment}, has ecad and tigit\n\n"))
    }
    
    
    # Save current markers
    # all_markers_list[[curr_experiment]] <- colnames(curr_flowSet)
    all_markers_list[[curr_experiment]] <- protein_names
    
    # cat(sort(protein_names),"\n")
    
    # Append current flowset
    all_flowsets <- append(all_flowsets,curr_flowSet)

    # Append current file names
    all_files <- append(all_files, curr_files)

    # Create and append current metadata
    all_metadata <- append(all_metadata, list(create_metadata(curr_files,curr_experiment_id)))
  }
  
  shared_markers <- Reduce(intersect, all_markers_list)
  
  marker_info <- marker_info %>% 
    filter(antigen %in% shared_markers)
  
  # Subset flowSet to include only selected markers
  # Apply subsetting to each flowFrame, use same markers for each experiment
  
  all_subset_flowsets <- lapply(all_flowsets, function(curr_flowSet){
    curr_flowSet_subset <- fsApply(curr_flowSet, function(ff) {
      ff[, shared_markers]
    })
    
    return(curr_flowSet_subset)
  })
  
  final_flowset <- Reduce(rbind2, all_subset_flowsets)
  
  # Merge all flowsets together
  # final_flowset <- Reduce(rbind2, all_flowsets)
  
  # add clinical metadata
  all_metadata <- do.call(rbind, all_metadata)
  clinical_metadata <- read.csv(metadata_file)
  
  
  # Select the clinical metadata rows and cols you want to keep
  # clinical_metadata <- clinical_metadata[,2:13]
  
  if(length(intersect(all_metadata$data_id, clinical_metadata$data_id))==0){
    stop("No overlap between .fcs files and metadata provided. Make sure all samples are in metadata.")
  }
  
  # Merge file info with metadata by data_id
  all_metadata <- merge(clinical_metadata, all_metadata, by = "data_id")
  
  # Trim filenames in metadata
  # all_metadata$filenames <- sapply(all_metadata$filenames, FUN = function(x) strsplit(x, "/")[[1]][[4]])
  
  all_metadata$filenames <- sapply(all_metadata$filenames, FUN = function(x) strsplit(x, "experiment_[0-9]+/")[[1]][[2]])
  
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
  sce <- prepData(final_flowset, panel = marker_info, md=metadata_to_use, features = marker_info$fcs_colname,
                  md_cols = list(file = "filenames", id = "data_id", factors = factor_colnames),
                  transform = T, FACS = T)
  
  if(length(which(sce$tarla == "NA ")) > 0){
    sce$tarla[which(sce$tarla == "NA ")] <- NA
  }
  
  dir.create(output_dir, showWarnings = F)
  
  saveRDS(sce, glue("{output_dir}/{experiment_name}_object_no_qc.rds"))
  
  message(glue("Object saved to: {output_dir}/{experiment_name}_object_no_qc.rds"))
}

