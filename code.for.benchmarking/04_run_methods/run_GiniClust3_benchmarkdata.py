#!/usr/bin/env python3

import os
import sys
import time

import anndata
import giniclust3 as gc
import numpy as np
import pandas as pd
import scanpy as sc

project = "/home/jinxiuyuan/Proj_scCellFishing"

SampleID, Celltype, PrecRare, DatasetID = sys.argv[1:]
experimentID = f"{Celltype}.{PrecRare}.{DatasetID}"

input_file = f"{project}/data/{SampleID}/{experimentID}.seurat.obj.csv"
output_dir = f"{project}/output/{SampleID}/GiniClust3"
os.makedirs(output_dir, exist_ok=True)

print(f"Running GiniClust3 on {SampleID} {experimentID}", flush=True)

adataRaw = sc.read_csv(input_file, first_column_names=True)

start_time = time.time()
sc.pp.filter_cells(adataRaw, min_genes=3)
sc.pp.filter_genes(adataRaw, min_cells=200)
adataSC = anndata.AnnData(X=adataRaw.X.T, obs=adataRaw.var, var=adataRaw.obs)
sc.pp.normalize_per_cell(adataSC, counts_per_cell_after=1e4)

gc.gini.calGini(adataSC)
adataGini = gc.gini.clusterGini(adataSC, neighbors=3)

gc.fano.calFano(adataSC)
adataFano = gc.fano.clusterFano(adataSC)

consensusCluster = {}
consensusCluster["giniCluster"] = np.array(adataSC.obs["rare"].values.tolist())
consensusCluster["fanoCluster"] = np.array(adataSC.obs["fano"].values.tolist())
gc.consensus.generateMtilde(consensusCluster)
gc.consensus.clusterMtilde(consensusCluster)

end_time = time.time()
comput_time = (end_time - start_time) / 60

final_cluster = pd.DataFrame({"cluster": np.asarray(consensusCluster["finalCluster"]).ravel()},index=adataSC.obs_names)

with open("/proc/self/status") as f:
    for line in f:
        if line.startswith("VmHWM:"):
            rss_kib = int(line.split()[1])
            break
    else:
        raise RuntimeError("VmHWM was not found in /proc/self/status")

memory = pd.DataFrame({"MaxRSS_GiB": [rss_kib / 1024**2]})
runtime = pd.DataFrame({"Runtime_min": [comput_time]})

final_cluster.to_csv(f"{output_dir}/finalcluster_{experimentID}.csv", index_label="CELLID")
runtime.to_csv(f"{output_dir}/runtime_{experimentID}.csv", index=False)
memory.to_csv(f"{output_dir}/memory_{experimentID}.csv", index=False)
