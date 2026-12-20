#!/usr/bin/env python3

import os
import sys
import time

import numpy as np
import pandas as pd

project = "/home/jinxiuyuan/Proj_scCellFishing"
sys.path.append(f"{project}/software/scCAD")
import scCAD

SampleID, Celltype, PrecRare, DatasetID = sys.argv[1:5]
h = float(sys.argv[5]) if len(sys.argv) > 5 else 0.01
experimentID = f"{Celltype}.{PrecRare}.{DatasetID}"

csv_file = f"{project}/data/{SampleID}/{experimentID}.seurat.obj.csv"
save_path = f"{project}/output/{SampleID}/scCAD_{h:.2f}/"
os.makedirs(save_path, exist_ok=True)

print(f"Running scCAD on {SampleID} {experimentID}, rare_h={h}", flush=True)

data_df = pd.read_csv(csv_file, index_col=0)
geneNames = data_df.index.to_numpy()
cellNames = data_df.columns.to_numpy()
data = np.array(data_df.T, dtype=float)
del data_df

start_time = time.time()
scCAD.scCAD(data=data, dataName=f"{Celltype}_{PrecRare}_{DatasetID}",
            cellNames=cellNames, geneNames=geneNames,
            rare_h=h, save_path=save_path)
end_time = time.time()
comput_time = (end_time - start_time) / 60

with open("/proc/self/status") as f:
    for line in f:
        if line.startswith("VmHWM:"):
            rss_kib = int(line.split()[1])
            break
    else:
        raise RuntimeError("VmHWM was not found in /proc/self/status")

runtime = pd.DataFrame({"Runtime_min": [comput_time]})
memory = pd.DataFrame({"MaxRSS_GiB": [rss_kib / 1024**2]})

runtime.to_csv(f"{save_path}runtime_{experimentID}.csv", index=False)
memory.to_csv(f"{save_path}memory_{experimentID}.csv", index=False)
