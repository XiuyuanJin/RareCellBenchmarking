setwd("/home/jinxiuyuan/Proj_scCellFishing/")

library(Seurat)

args <- commandArgs(trailingOnly = TRUE)

SampleID  <- args[1]
Celltype  <- args[2]
PrecRare  <- args[3]
DatasetID <- args[4]

Method     <- match.arg(args[5], c("Louvain", "Leiden"))
resolution <- as.numeric(args[6])
algorithm  <- switch(Method, Louvain = 1L, Leiden = 4L)

experimentID <- paste(Celltype, PrecRare, DatasetID, sep = ".")

input_file <- file.path("data", SampleID, paste0(experimentID, ".seurat.obj.RData"))
output_dir <- file.path("output", SampleID, paste0("Seurat_", Method, "_res", resolution))
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

load(input_file)
message("Running Seurat ", Method, " on ", SampleID, " ", experimentID)

set.seed(1)
start_time    <- Sys.time()
P1.seurat.obj <- FindNeighbors(P1.seurat.obj)
P1.seurat.obj <- FindClusters(P1.seurat.obj,
                              algorithm = algorithm,
                              resolution = resolution,
                              method = "igraph")

end_time      <- Sys.time()
comput_time   <- as.numeric(difftime(end_time, start_time, units = "secs")) / 60

clusters <- Idents(P1.seurat.obj)
final_cluster <- data.frame(cluster = as.character(clusters), row.names = names(clusters))

rss_line <- grep("^VmHWM:", readLines("/proc/self/status"), value = TRUE)
rss_kib  <- as.numeric(sub("^VmHWM:[[:space:]]*([0-9]+).*", "\\1", rss_line))
memory   <- data.frame(MaxRSS_GiB = rss_kib / 1024^2)

write.csv(final_cluster, file.path(output_dir, paste0("finalcluster_", experimentID, ".csv")))
write.csv(comput_time, file.path(output_dir, paste0("runtime_", experimentID, ".csv")))
write.csv(memory, file.path(output_dir, paste0("memory_", experimentID, ".csv")), row.names = FALSE)

