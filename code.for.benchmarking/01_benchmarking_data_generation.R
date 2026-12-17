library(Seurat)

generate_benchmarking_dataset <- function(SampleID, Celltype, PercRare, Ndataset) {
  
  load(paste("./data/",SampleID,"/",SampleID,".RData",sep = ""))
  load(paste("./data/",SampleID,"/",SampleID,"_",Celltype,".RData",sep = ""))
  
  for (i in PercRare) {
    for (n in Ndataset) {
      
      set.seed(n)
      RareCell  <- colnames(get(paste0(Celltype,".seurat.obj")))
      rmNumRare <- round((dim(seurat.obj)[2]*i-length(RareCell))/(i-1))
      rmRare    <- sample(RareCell,rmNumRare)
      
      P1.seurat.obj <- seurat.obj[,setdiff(colnames(seurat.obj),rmRare)]
      experimentID   <- paste(Celltype,".",i,".",n,sep="")
      print(experimentID)
      
      save(P1.seurat.obj, file=paste("data/",SampleID,"/",experimentID, ".seurat.obj.RData",sep=""))
      
      rm(P1.seurat.obj)
      gc()
    }
  }
}


## =========================
## Generate benchmarking datasets
## =========================
setwd("/home/jinxiuyuan/Proj_scCellFishing/")

PercRare <- c(0.05, 0.04, 0.03, 0.02, 0.01, 0.005, 0.0025, 0.00125)
Ndataset <- c(1:10)

tasks <- read.table("benchmark_tasks.txt",header = TRUE, stringsAsFactors = FALSE)
tasks <- unique(tasks[, c("SampleID", "Celltype")])

for (j in seq_len(nrow(tasks))) {
  generate_benchmarking_dataset(
    SampleID = tasks$SampleID[j],
    Celltype = tasks$Celltype[j],
    PercRare = PercRare,
    Ndataset = Ndataset
  )
}

