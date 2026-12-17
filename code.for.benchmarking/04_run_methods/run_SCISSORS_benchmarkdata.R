setwd("/home/jinxiuyuan/Proj_scCellFishing/")

library(dplyr)
library(Seurat)
library(SCISSORS)
library(future)
plan(sequential)

args <- commandArgs(trailingOnly = TRUE)

SampleID  <- args[1]
Celltype  <- args[2]
PrecRare  <- args[3]
DatasetID <- args[4]

experimentID <- paste(Celltype, PrecRare, DatasetID, sep = ".")

input_file <- file.path("data", SampleID, paste0(experimentID, ".seurat.obj.RData"))
output_dir <- file.path("output", SampleID, "SCISSORS")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

load(input_file)
message("Running SCISSORS on ", paste(SampleID, experimentID, sep = " "))

start_time    <- Sys.time()
P1.seurat.obj <- PrepareData(P1.seurat.obj, 
                             n.HVG = 4000, 
                             n.PC = 15, 
                             which.dim.reduc = "umap", 
                             random.seed = 629)
sil_score_df <- ComputeSilhouetteScores(P1.seurat.obj, avg = FALSE)

cluster_avg <- sil_score_df %>% group_by(Cluster) %>% summarise(AvgScore = mean(Score))
overall_avg <- mean(cluster_avg$AvgScore)
which.clust <- cluster_avg %>% filter(AvgScore < overall_avg) %>% pull(Cluster) %>% as.character() %>% as.numeric()         


t_reclust <- ReclusterCells(P1.seurat.obj, 
                            which.clust = which.clust, 
                            merge.clusters = TRUE, 
                            k.vals = c(30, 40, 50), 
                            resolution.vals = c(.2, .3, .4), 
                            n.HVG = 4000, 
                            n.PC = 15, 
                            redo.embedding = TRUE, 
                            use.parallel = FALSE,
                            random.seed = 312)

P1.seurat.obj <- IntegrateSubclusters(P1.seurat.obj, reclust.results = t_reclust)
end_time      <- Sys.time()
comput_time   <- as.numeric(difftime(end_time, start_time, units = "secs")) / 60

metadata <- P1.seurat.obj[[]]
final_cluster <- data.frame(cluster = metadata[["seurat_clusters"]],
                            row.names = rownames(metadata))

rss_line <- grep("^VmHWM:", readLines("/proc/self/status"), value = TRUE)
rss_kib  <- as.numeric(sub("^VmHWM:[[:space:]]*([0-9]+).*", "\\1", rss_line))
memory   <- data.frame(MaxRSS_GiB = rss_kib / 1024^2)

write.csv(final_cluster, file.path(output_dir, paste0("finalcluster_", experimentID, ".csv")))
write.csv(comput_time, file.path(output_dir, paste0("runtime_", experimentID, ".csv")))
write.csv(memory, file.path(output_dir, paste0("memory_", experimentID, ".csv")), row.names = FALSE)
