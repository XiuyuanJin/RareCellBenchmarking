setwd("/home/jinxiuyuan/Proj_scCellFishing/")

library(Seurat)
library(RSpectra)
library(splatter)
library(EDGE)
library(umap)
library(Rtsne)
library(dplyr)
library(FNN)
library(igraph)

data(endr_defs) 
custom_defs <- endr_defs

args <- commandArgs(trailingOnly = TRUE)

SampleID  <- args[1]
Celltype  <- args[2]
PrecRare  <- args[3]
DatasetID <- args[4]

experimentID <- paste(Celltype, PrecRare, DatasetID, sep = ".")

input_file <- file.path("data", SampleID, paste0(experimentID, ".seurat.obj.RData"))
output_dir <- file.path("output", SampleID, "EDGE")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

load(input_file)
message("Running EDGE on ", paste(SampleID, experimentID, sep = " "))

dat_log <- t(as.matrix(GetAssayData(P1.seurat.obj, assay = "RNA", slot = "data")))

start_time <- Sys.time()
simu.endr  <- endr(dat_log, custom_defs)
knn_res    <- get.knn(simu.endr, k = 15)

edges <- cbind(rep(seq_len(nrow(simu.endr)), each = 15), as.vector(t(knn_res$nn.index)))
g     <- graph_from_edgelist(edges, directed = FALSE)

louvain_clusters <- cluster_louvain(g)
cluster_labels   <- membership(louvain_clusters)

end_time    <- Sys.time()
comput_time <- as.numeric(difftime(end_time, start_time, units = "secs")) / 60

final_cluster <- data.frame(cluster = as.numeric(cluster_labels),
                            row.names = colnames(P1.seurat.obj))

rss_line <- grep("^VmHWM:", readLines("/proc/self/status"), value = TRUE)
rss_kib  <- as.numeric(sub("^VmHWM:[[:space:]]*([0-9]+).*", "\\1", rss_line))
memory   <- data.frame(MaxRSS_GiB = rss_kib / 1024^2)

write.csv(final_cluster, file.path(output_dir, paste0("finalcluster_", experimentID, ".csv")))
write.csv(comput_time, file.path(output_dir, paste0("runtime_", experimentID, ".csv")))
write.csv(memory, file.path(output_dir, paste0("memory_", experimentID, ".csv")), row.names = FALSE)
