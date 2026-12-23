setwd("/home/jinxiuyuan/Proj_scCellFishing/")

library(RareQ)
library(Seurat)
library(dplyr)

args <- commandArgs(trailingOnly = TRUE)

SampleID  <- args[1]
Celltype  <- args[2]
PrecRare  <- args[3]
DatasetID <- args[4]

experimentID <- paste(Celltype, PrecRare, DatasetID, sep = ".")

input_file <- file.path("data", SampleID, paste0(experimentID, ".seurat.obj.RData"))
output_dir <- file.path("output", SampleID, "RareQ")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

load(input_file)
message("Running RareQ on ", paste(SampleID, experimentID, sep = " "))

P1.seurat.obj <- FindNeighbors(object = P1.seurat.obj, k.param = 20, compute.SNN = FALSE, prune.SNN = 0,
                               reduction = "pca", dims = 1:50, force.recalc = FALSE, return.neighbor = TRUE)
start_time    <- Sys.time()
final_cluster <- FindRare(P1.seurat.obj)
end_time      <- Sys.time()
comput_time   <- as.numeric(difftime(end_time, start_time, units = "secs")) / 60

final_cluster <- as.data.frame(final_cluster)
colnames(final_cluster) <- "cluster"
rownames(final_cluster) <- colnames(P1.seurat.obj)

rss_line <- grep("^VmHWM:", readLines("/proc/self/status"), value = TRUE)
rss_kib  <- as.numeric(sub("^VmHWM:[[:space:]]*([0-9]+).*", "\\1", rss_line))
memory   <- data.frame(MaxRSS_GiB = rss_kib / 1024^2)

write.csv(final_cluster, file.path(output_dir, paste0("finalcluster_", experimentID, ".csv")))
write.csv(comput_time, file.path(output_dir, paste0("runtime_", experimentID, ".csv")))
write.csv(memory, file.path(output_dir, paste0("memory_", experimentID, ".csv")), row.names = FALSE)
