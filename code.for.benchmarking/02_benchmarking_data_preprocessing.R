library(Seurat)
library(magrittr)

setwd("/home/jinxiuyuan/Proj_scCellFishing/")

tasks <- read.table("benchmark_tasks.txt", header = TRUE, stringsAsFactors = FALSE)

for (j in seq_len(nrow(tasks))) {
  
  SampleID  <- tasks$SampleID[j]
  Celltype  <- tasks$Celltype[j]
  PrecRare  <- tasks$PrecRare[j]
  DatasetID <- tasks$DatasetID[j]
  
  experimentID <- paste(Celltype, PrecRare, DatasetID, sep = ".")
  
  input_file <- file.path("data", SampleID, paste0(experimentID, ".seurat.obj.RData"))
  
  message("Preprocessing ", SampleID, " ", experimentID)
  
  load(input_file)
  
  DefaultAssay(P1.seurat.obj) <- "RNA"
  
  P1.seurat.obj <- NormalizeData(P1.seurat.obj) %>%
    FindVariableFeatures() %>%
    ScaleData() %>%
    RunPCA(npcs = 50)
  
  save(P1.seurat.obj, file = input_file)
  
  rm(P1.seurat.obj)
  gc()
}