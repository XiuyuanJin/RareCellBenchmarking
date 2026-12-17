library(Seurat)

setwd("/home/jinxiuyuan/Proj_scCellFishing/")

tasks <- read.table("code/BenchmarkingData/benchmarking/benchmark_tasks.txt", header = TRUE, stringsAsFactors = FALSE)

for (j in seq_len(nrow(tasks))) {
  
  SampleID  <- tasks$SampleID[j]
  Celltype  <- tasks$Celltype[j]
  PrecRare  <- tasks$PrecRare[j]
  DatasetID <- tasks$DatasetID[j]
  
  experimentID <- paste(Celltype, PrecRare, DatasetID, sep = ".")
  
  input_file <- file.path("data", SampleID, paste0(experimentID, ".seurat.obj.RData"))
  output_file <- file.path("data", SampleID, paste0(experimentID, ".seurat.obj.csv"))
  
  message("Exporting raw counts for ", SampleID, " ", experimentID)
  
  load(input_file)
  
  P1.counts <- as.matrix(GetAssayData(P1.seurat.obj, assay = "RNA", slot = "counts"))
  
  write.csv(P1.counts, file = output_file, row.names = TRUE)
  
  rm(P1.seurat.obj, P1.counts)
  gc()
}