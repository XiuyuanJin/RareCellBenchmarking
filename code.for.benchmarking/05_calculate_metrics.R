setwd("/home/jinxiuyuan/Proj_scCellFishing/")

library(dplyr)
library(Seurat)
library(data.table)
library(foreach)

PercRare <- c(0.05, 0.04, 0.03, 0.02, 0.01, 0.005, 0.0025, 0.00125)
Ndataset <- 1:10

# Methods <- c("aKNNO", "CellSIUS", "CIARA", "EDGE", "GiniClust3",
#              "RaceID2", "RaceID3", "RareQ", "SCA", "scCAD_0.01",
#              "SCISSORS", "Seurat_Louvain_res0.8", "Seurat_Leiden_res0.8")

Method <- "aKNNO" 
method_dir <- file.path("output", SampleID, Method)

run_analysis <- foreach(Celltype = Celltypes) %dopar% {
  
  output <- foreach(i = PercRare, .combine = "rbind") %do% {
    foreach(n = Ndataset, .combine = "rbind") %do% {
      
      experimentID <- paste(Celltype, i, n, sep = ".")
      load(file.path("data", SampleID, paste0(experimentID, ".seurat.obj.RData")))
      print(experimentID)
      
      if (grepl("scCAD", Method)) {
        dataName <- paste(Celltype, i, n, sep = "_")
        final_cluster <- read.table(file.path(method_dir, paste0(dataName, "_scCAD_comb_sub-clusters.txt")), header = FALSE, col.names = "cluster")
        rownames(final_cluster) <- colnames(P1.seurat.obj)
      } else {
        final_cluster <- read.csv(file.path(method_dir, paste0("finalcluster_", experimentID, ".csv")), row.names = 1, colClasses = "character")
      }
      
      runtime <- read.csv(file.path(method_dir, paste0("runtime_", experimentID, ".csv")))
      comput_time <- runtime[1, ncol(runtime)]
      
      rare.cell  <- colnames(subset(P1.seurat.obj, cell_type %in% clusters[[Celltype]]))
      major.cell <- setdiff(colnames(P1.seurat.obj), rare.cell)
      
      rare.table <- table(final_cluster[rownames(final_cluster) %in% rare.cell, ])
      rare.clst  <- names(rare.table)[which.max(rare.table)]
      
      predicted.rare  <- subset(final_cluster, cluster %in% rare.clst)
      predicted.major <- subset(final_cluster, cluster != rare.clst)
      
      TP <- length(intersect(rownames(predicted.rare), rare.cell))
      FP <- length(intersect(rownames(predicted.rare), major.cell))
      TN <- length(intersect(rownames(predicted.major), major.cell))
      FN <- length(intersect(rownames(predicted.major), rare.cell))
      
      precision <- TP/(TP+FP)
      recall    <- TP/(TP+FN)
      F1.score  <- (2*precision*recall)/(precision+recall)
      
      rm(P1.seurat.obj)
      gc()
      
      data.frame(NumRare = length(rare.cell), PrecRare = i,
                 Time = comput_time,
                 precision = precision, recall = recall, F1 = F1.score,
                 TP = TP, FP = FP, TN = TN, FN = FN, row.names = experimentID)
    }
  }
  
  output_dir <- file.path("output", SampleID, Celltype)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(output, file.path(output_dir, paste0(Method, "_", Celltype, ".csv")))
}