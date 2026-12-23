setwd("/home/jinxiuyuan/Proj_scCellFishing/")

library(CellSIUS)
library(Seurat)
library(dplyr)
library(data.table)

args <- commandArgs(trailingOnly = TRUE)

SampleID  <- args[1]
Celltype  <- args[2]
PrecRare  <- args[3]
DatasetID <- args[4]

experimentID <- paste(Celltype, PrecRare, DatasetID, sep = ".")

input_file <- file.path("data", SampleID, paste0(experimentID, ".seurat.obj.RData"))
output_dir <- file.path("output", SampleID, "CellSIUS")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

load(input_file)
message("Running CellSIUS on ", paste(SampleID, experimentID, sep = " "))

P1.seurat.obj <- FindNeighbors(P1.seurat.obj)
P1.seurat.obj <- FindClusters(P1.seurat.obj)

norm.counts <- as.matrix(GetAssayData(P1.seurat.obj, assay = "RNA", slot = "data"))
cluster     <- as.character(P1.seurat.obj$seurat_clusters)
names(cluster) <- colnames(P1.seurat.obj)

start_time     <- Sys.time()
CellSIUS.out   <- CellSIUS(mat.norm = norm.counts, group_id = cluster, min_n_cells = 10, min_fc = 2,
                           corr_cutoff = NULL, iter = 0, max_perc_cells = 50,
                           fc_between_cutoff = 1, mcl_path = "/home/jinxiuyuan/mcl/local/bin/mcl")
final_cluster  <- CellSIUS_final_cluster_assignment(CellSIUS.out, group_id = cluster, min_n_genes = 3) %>% as.data.frame()
end_time       <- Sys.time()
comput_time    <- as.numeric(difftime(end_time, start_time, units = "secs")) / 60

colnames(final_cluster) <- "cluster"
rownames(final_cluster) <- colnames(P1.seurat.obj)

rss_line <- grep("^VmHWM:", readLines("/proc/self/status"), value = TRUE)
rss_kib  <- as.numeric(sub("^VmHWM:[[:space:]]*([0-9]+).*", "\\1", rss_line))
memory   <- data.frame(MaxRSS_GiB = rss_kib / 1024^2)

write.csv(final_cluster, file.path(output_dir, paste0("finalcluster_", experimentID, ".csv")))
write.csv(comput_time, file.path(output_dir, paste0("runtime_", experimentID, ".csv")))
write.csv(memory, file.path(output_dir, paste0("memory_", experimentID, ".csv")), row.names = FALSE)
