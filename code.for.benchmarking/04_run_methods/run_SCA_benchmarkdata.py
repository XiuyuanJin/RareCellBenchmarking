#!/usr/bin/env python3

import os
import sys
import time

import pandas as pd
from scipy import sparse
import scanpy as sc
import anndata as ad
from shannonca.dimred import reduce

project = "/home/jinxiuyuan/Proj_scCellFishing"

SampleID, Celltype, PrecRare, DatasetID = sys.argv[1:]
experimentID = f"{Celltype}.{PrecRare}.{DatasetID}"

input_file = f"{project}/data/{SampleID}/{experimentID}.seurat.obj.csv"
output_dir = f"{project}/output/{SampleID}/SCA"
os.makedirs(output_dir, exist_ok=True)

print(f"Running SCA on {SampleID} {experimentID}", flush=True)

df = pd.read_csv(input_file, index_col=0)
df = df.transpose()
df = df.apply(pd.to_numeric, errors="raise")
X = sparse.csr_matrix(df.values.astype(float))
cell_names = df.index.astype(str)

start_time = time.time()

res = reduce(
    X,
    n_comps=50,
    iters=1,
    nbhd_size=15,
    metric="euclidean",
    model="wilcoxon",
    chunk_size=1000,
    n_tests="auto",
    keep_scores=True,
    keep_loadings=True,
    keep_all_iters=False
)

X_sca = res["reduction"]
adata = ad.AnnData(X_sca)
adata.obs_names = cell_names

sc.pp.neighbors(adata, n_neighbors=15, use_rep="X", metric="euclidean")
sc.tl.leiden(adata, resolution=1.0, key_added="SCA_clusters")

end_time = time.time()
comput_time = (end_time - start_time) / 60

final_clusters = adata.obs["SCA_clusters"].rename("cluster")

with open("/proc/self/status") as f:
    for line in f:
        if line.startswith("VmHWM:"):
            rss_kib = int(line.split()[1])
            break
    else:
        raise RuntimeError("VmHWM was not found in /proc/self/status")

memory = pd.DataFrame({"MaxRSS_GiB": [rss_kib / 1024**2]})
runtime = pd.DataFrame({"Runtime_min": [comput_time]})

final_clusters.to_csv(f"{output_dir}/finalcluster_{experimentID}.csv", index_label="CELLID")
runtime.to_csv(f"{output_dir}/runtime_{experimentID}.csv", index=False)
memory.to_csv(f"{output_dir}/memory_{experimentID}.csv", index=False)