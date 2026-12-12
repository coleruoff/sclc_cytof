source("code/scripts/cytof_functions.R")

################################################################################

data <- read.csv("data/raw_data/imc_raw_data/imc_data_ASCL1.csv")

rownames(data) <- c("SCLC-A","cell1","cell2","cell3","cell4")

data <- data[,!colnames(data) %in% c("X195Pt")]


scaled_data <- t(scale(data))

Heatmap(scaled_data,cluster_columns = F)

################################################################################

data <- read.csv("data/raw_data/imc_raw_data/imc_data_POU2F3.csv")

rownames(data) <- c("SCLC-P",paste0("cell",1:(nrow(data)-1)))

data <- data[,!colnames(data) %in% c("X195Pt")]

scaled_data <- t(scale(data))

Heatmap(scaled_data,cluster_columns = F)


################################################################################
data <- read.csv("data/raw_data/imc_raw_data/imc_data_Mes_I.csv")

rownames(data) <- c("SCLC-Mes",paste0("cell",1:(nrow(data)-1)))

data <- data[,!colnames(data) %in% c("X195Pt","DLL3")]

scaled_data <- t(scale(data))

Heatmap(scaled_data,cluster_columns = F)


################################################################################




