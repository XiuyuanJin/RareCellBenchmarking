setwd('/home/jinxiuyuan/Proj_scCellFishing/')

source("software/RaceID3_StemID2-master/RaceID3_StemID2_class.R")
library(dplyr)
library(data.table)
library(Seurat)

args <- commandArgs(trailingOnly = TRUE)

SampleID  <- args[1]
Celltype  <- args[2]
PrecRare  <- args[3]
DatasetID <- args[4]

experimentID <- paste(Celltype, PrecRare, DatasetID, sep = ".")

input_file <- file.path("data", SampleID, paste0(experimentID, ".seurat.obj.RData"))
output_dir <- file.path("output", SampleID, "RaceID3")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

load(input_file)
message("Running RaceID3 on ", paste(SampleID, experimentID, sep = " "))

read.counts <- as.data.frame(as.matrix(GetAssayData(P1.seurat.obj, assay = "RNA", slot = "counts")))

start_time  <- Sys.time()
sc          <- SCseq(read.counts)
sc          <- filterdata(sc)
sc          <- clustexp(sc)
sc          <- findoutliers(sc)
sc          <- rfcorrect(sc)
end_time    <- Sys.time()
comput_time <- as.numeric(difftime(end_time, start_time, units = "secs")) / 60

final_cluster <- data.frame(cluster = as.character(sc@cpart), row.names = names(sc@cpart))

rss_line <- grep("^VmHWM:", readLines("/proc/self/status"), value = TRUE)
rss_kib  <- as.numeric(sub("^VmHWM:[[:space:]]*([0-9]+).*", "\\1", rss_line))
memory   <- data.frame(MaxRSS_GiB = rss_kib / 1024^2)

write.csv(final_cluster, file.path(output_dir, paste0("finalcluster_", experimentID, ".csv")))
write.csv(comput_time, file.path(output_dir, paste0("runtime_", experimentID, ".csv")))
write.csv(memory, file.path(output_dir, paste0("memory_", experimentID, ".csv")), row.names = FALSE)

