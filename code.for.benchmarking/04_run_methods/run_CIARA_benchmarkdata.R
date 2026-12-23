setwd("/home/jinxiuyuan/Proj_scCellFishing/")

library(CIARA)
library(data.table)
library(Seurat)
library(dplyr)

args <- commandArgs(trailingOnly = TRUE)

SampleID  <- args[1]
Celltype  <- args[2]
PrecRare  <- args[3]
DatasetID <- args[4]

experimentID <- paste(Celltype, PrecRare, DatasetID, sep = ".")

input_file <- file.path("data", SampleID, paste0(experimentID, ".seurat.obj.RData"))
output_dir <- file.path("output", SampleID, "CIARA")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

load(input_file)
message("Running CIARA on ", paste(SampleID, experimentID, sep = " "))

read.counts <- as.matrix(GetAssayData(P1.seurat.obj, assay = "RNA", slot = "counts"))

start_time   <- Sys.time()
data_seurat  <- cluster_analysis_integrate_rare(read.counts, experimentID, 0.1, 5, 30)
cell_ids     <- colnames(data_seurat)
data_cluster <- as.character(data_seurat$seurat_clusters)

norm_matrix <- as.matrix(GetAssayData(data_seurat, slot = "data",assay="RNA"))
knn_matrix  <- as.matrix(data_seurat@graphs$RNA_nn)
background  <- get_background_full(norm_matrix, threshold = 1, n_cells_low = 3, n_cells_high = 20)
result      <- CIARA(norm_matrix, knn_matrix, background, cores_number = 1, p_value = 0.001, local_region = 1, approximation = FALSE)

ciara_genes <- row.names(result)[result[, 1] < 1]
data_ciara  <- cluster_analysis_integrate_rare(read.counts, experimentID, 0.01, 5, 30, feature_genes = ciara_genes)

merged <- merge_cluster(data_cluster, data_ciara$seurat_clusters, max_number = 20)
final_cluster <- data.frame(cluster = as.character(merged), row.names = cell_ids)

end_time      <- Sys.time()
comput_time   <- (as.numeric(difftime(end_time, start_time, units = "secs")))/60

rss_line <- grep("^VmHWM:", readLines("/proc/self/status"), value = TRUE)
rss_kib  <- as.numeric(sub("^VmHWM:[[:space:]]*([0-9]+).*", "\\1", rss_line))
memory   <- data.frame(MaxRSS_GiB = rss_kib / 1024^2)

write.csv(final_cluster, file.path(output_dir, paste0("finalcluster_", experimentID, ".csv")))
write.csv(comput_time, file.path(output_dir, paste0("runtime_", experimentID, ".csv")))
write.csv(memory, file.path(output_dir, paste0("memory_", experimentID, ".csv")), row.names = FALSE)
