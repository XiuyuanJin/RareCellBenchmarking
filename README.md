# Benchmarking Rare Cell Detection Methods in scRNA-seq Data

Code for **“A systematic benchmark and practical guide for rare-cell detection in single-cell RNA-seq data.”**

This repository contains analysis scripts for benchmarking existing rare cell detection methods.

## Software requirements

The benchmarking analyses were performed using the following software versions.

- R version 4.2.3
- Python version 3.9

## Installation

Installation instructions and software dependencies for each method are provided below. For additional details, please refer to the original publications and accompanying software documentation.

### 1. aKNNO

- GitHub repository: https://github.com/liuqivandy/aKNNO
- Script: `code.for.benchmarking/04_run_methods/run_aKNNO_benchmarkdata.R`

#### Software dependencies

- R (>= 4.0)
- Seurat
- Matrix (>= 1.2)
- ggplot2
- dplyr
- tidyr
- RANN

#### Installation

Install the required R packages from CRAN.

```r
install.packages(c("Seurat", "Matrix", "ggplot2", "dplyr", "tidyr", "RANN", "devtools"))
```

Install aKNNO from its official GitHub repository.

```r
devtools::install_github("liuqivandy/aKNNO")
```

#### Reference

Li et al. (2024). aKNNO: single-cell and spatial transcriptomics clustering with an optimized adaptive k-nearest neighbor graph. *Genome Biology*.


### 2. CellSIUS

- GitHub repository: https://github.com/Novartis/CellSIUS
- Script: `code.for.benchmarking/04_run_methods/run_CellSIUS_benchmarkdata.R`

#### Software dependencies

- R (>= 3.4.2)
- Seurat
- Ckmeans.1d.dp
- data.table
- igraph
- ggplot2
- RColorBrewer
- Rcpp
- MCL (Markov Cluster Algorithm)

#### Installation

Install the required R packages from CRAN.

```r
install.packages(c("Seurat", "Ckmeans.1d.dp", "data.table", "igraph", "ggplot2", "RColorBrewer", "Rcpp", "devtools"))
```

Install CellSIUS from its official GitHub repository.

```r
devtools::install_github("Novartis/CellSIUS")
```

Install MCL using the following command.

```bash
sudo apt-get install mcl
```

#### Reference

Wegmann et al. (2019). CellSIUS provides sensitive and specific detection of rare cell populations from complex single-cell RNA-seq data. *Genome Biology*.

### 3. CIARA

- GitHub repository: https://github.com/ScialdoneLab/CIARA
- Script: `code.for.benchmarking/04_run_methods/run_CIARA_benchmarkdata.R`

#### Software dependencies

- R (>= 4.0)
- Seurat (>= 4.0)
- Biobase
- ggplot2
- ggraph
- magrittr

#### Installation

Install the required R packages from CRAN.

```r
install.packages(c("Seurat", "ggplot2", "ggraph", "magrittr", "BiocManager"))
```

Install CIARA from CRAN.

```r
install.packages("CIARA")
```

#### Reference

Lubatti et al. (2023). CIARA: a cluster-independent algorithm for identifying markers of rare cell types from single-cell sequencing data. *Development*.

### 4. EDGE

- GitHub repository: https://github.com/shawnstat/EDGE
- Script: `code.for.benchmarking/04_run_methods/run_EDGE_benchmarkdata.R`

#### Software dependencies

- R
- Seurat
- RSpectra
- splatter
- umap
- Rtsne
- dplyr
- FNN
- igraph
  
#### Installation

Install the required R packages from CRAN.

```r
install.packages(c("Seurat", "RSpectra", "umap", "Rtsne", "dplyr", "FNN", "igraph", "BiocManager", "devtools"))
```

Install EDGE from its official GitHub repository.

```r
devtools::install_github("shawnstat/EDGE")
```

#### Reference

Sun et al. (2020). Ensemble dimensionality reduction and feature gene extraction for single-cell RNA-seq data. *Nature Communications*.

### 5. GiniClust3

- GitHub repository: https://github.com/rdong08/GiniClust3
- Script: `code.for.benchmarking/04_run_methods/run_GiniClust3_benchmarkdata.py`

#### Software dependencies

- Python 3.9 (used in this benchmark)
- numpy
- pandas
- scipy
- scikit-learn
- statsmodels
- anndata
- scanpy
- igraph
- louvain
- leidenalg

#### Installation

Install the required Python packages using pip.

```bash
python -m pip install numpy pandas scipy scikit-learn statsmodels anndata scanpy igraph louvain leidenalg
```

Install GiniClust3 from PyPI.

```bash
python -m pip install giniclust3
```

#### Reference

Dong and Yuan (2020). GiniClust3: a fast and memory-efficient tool for rare cell type identification. *BMC Bioinformatics*.

### 6. RaceID2

- GitHub repository: https://github.com/dgrun/StemID
- Script: `code.for.benchmarking/04_run_methods/run_RaceID2_benchmarkdata.R`

#### Software dependencies

- R
- Seurat
- tsne
- pheatmap
- MASS
- cluster
- mclust
- flexmix
- lattice
- fpc
- amap
- RColorBrewer
- locfit
- vegan

#### Installation

Install the required R packages from CRAN.

```r
install.packages(c("Seurat", "tsne", "pheatmap", "MASS", "cluster", "mclust", "flexmix", "lattice", "fpc", "amap", "RColorBrewer", "locfit", "vegan"))
```

Download and extract the RaceID2 source code from its official GitHub repository.

```bash
wget https://github.com/dgrun/StemID/archive/refs/heads/master.zip -O StemID-master.zip
unzip StemID-master.zip
```

The benchmarking script loads the RaceID2 source code using the following command.

```r
source("StemID-master/RaceID2_StemID_class.R")
```

#### Reference

Grün et al. (2016). De Novo Prediction of Stem Cell Identity using Single-Cell Transcriptome Data. *Cell Stem Cell*.

### 7. RaceID3

- GitHub repository: https://github.com/dgrun/RaceID3_StemID2
- Script: `code.for.benchmarking/04_run_methods/run_RaceID3_benchmarkdata.R`

#### Software dependencies

- R
- Seurat
- tsne
- pheatmap
- MASS
- cluster
- mclust
- flexmix
- lattice
- fpc
- amap
- RColorBrewer
- locfit
- vegan
- Rtsne
- randomForest
- scran
- DESeq2

#### Installation

Install the required R packages from CRAN.

```r
install.packages(c("Seurat", "tsne", "pheatmap", "MASS", "cluster", "mclust", "flexmix", "lattice", "fpc", "amap", "RColorBrewer", "locfit", "vegan", "Rtsne", "randomForest", "BiocManager"))
```

Download and extract the RaceID3 source code from its official GitHub repository.

```bash
wget https://github.com/dgrun/RaceID3_StemID2/archive/refs/heads/master.zip -O RaceID3_StemID2-master.zip
unzip RaceID3_StemID2-master.zip
```

The benchmarking script loads the RaceID3 source code using the following command.

```r
source("RaceID3_StemID2-master/RaceID3_StemID2_class.R")
```

#### Reference

Herman et al. (2018). FateID infers cell fate bias in multipotent progenitors from single-cell RNA-seq data. *Nature Methods*.

### 8. RareQ

- GitHub repository: https://github.com/fabotao/RareQ
- Script: `code.for.benchmarking/04_run_methods/run_RareQ_benchmarkdata.R`

#### Software dependencies

- R (>= 4.0.0)
- Seurat (>= 4.0.2)
- SeuratObject
- Rcpp (>= 0.11.0)
- RcppArmadillo

#### Installation

Install the required R packages from CRAN.

```r
install.packages(c("Seurat", "SeuratObject", "Rcpp", "RcppArmadillo", "devtools"))
```

Install RareQ from its official GitHub repository.

```r
devtools::install_github("fabotao/RareQ")
```

#### Reference

Fa et al. (2026). Cell neighborhood topology directs rare cell population identification. *Nature Communications*.

### 9. SCA

- GitHub repository: https://github.com/bendemeo/shannonca
- Script: `code.for.benchmarking/04_run_methods/run_SCA_benchmarkdata.py`

#### Software dependencies

- Python 3.9 (used in this benchmark)
- numpy
- pandas
- scipy
- scikit-learn
- matplotlib
- seaborn
- anndata
- scanpy
- igraph
- leidenalg

#### Installation

Install the required Python packages using pip.

```bash
python -m pip install numpy pandas scipy scikit-learn matplotlib seaborn anndata scanpy igraph leidenalg
```

Install SCA from PyPI.

```bash
python -m pip install shannonca
```

#### Reference

DeMeo and Berger (2023). SCA: recovering single-cell heterogeneity through information-based dimensionality reduction. *Genome Biology*.

### 10. scCAD

- GitHub repository: https://github.com/xuyp-csu/scCAD
- Script: `code.for.benchmarking/04_run_methods/run_scCAD_benchmarkdata.py`

#### Software dependencies

- Python 3.9 (used in this benchmark)
- h5py
- networkx
- numpy
- pandas
- python-louvain
- scanpy
- scikit-learn
- scipy
- tqdm

#### Installation

Download the scCAD source code from its official GitHub repository.

```bash
git clone https://github.com/xuyp-csu/scCAD.git
```

Install the required Python packages using pip.

```bash
python -m pip install h5py networkx numpy pandas python-louvain scanpy scikit-learn scipy tqdm
```

#### Sensitivity analysis

```bash
for h in 0.01 0.02 0.03 0.04 0.05
do
    python code.for.benchmarking/04_run_methods/run_scCAD_benchmarkdata.py PBMC3k Naive 0.05 1 "$h"
done
```

#### Reference

Xu et al. (2024). scCAD: Cluster decomposition-based anomaly detection for rare cell identification in single-cell expression data. *Nature Communications*.

### 11. SCISSORS

- GitHub repository: https://github.com/jr-leary7/SCISSORS
- Script: `code.for.benchmarking/04_run_methods/run_SCISSORS_benchmarkdata.R`

#### Software dependencies

- R
- Seurat
- SeuratObject
- magrittr
- cluster
- SingleCellExperiment
- Matrix
- matrixStats
- dplyr
- ggplot2
- foreach
- doParallel
- future

#### Installation

Install the required R packages from CRAN.

```r
install.packages(c("Seurat", "SeuratObject", "magrittr", "cluster", "Matrix", "matrixStats", "dplyr", "ggplot2", "foreach", "doParallel", "future", "BiocManager", "remotes"))
```

Install SCISSORS from its official GitHub repository.

```r
remotes::install_github("jr-leary7/SCISSORS")
```

#### Reference

Leary et al. (2023). Sub-Cluster Identification through Semi-Supervised Optimization of Rare-Cell Silhouettes (SCISSORS) in single-cell RNA-sequencing. *Bioinformatics*.

## Execution

Before running the scripts, update any hard-coded working directory paths to match the project root directory on your local system.

Each method is executed using four positional arguments.

| Argument | Description | Example |
|----------|-------------|---------|
| SampleID | Original dataset identifier | PBMC3k |
| Celltype | Target cell population identifier | Naive |
| PrecRare | Target rare-cell proportion | 0.05 |
| DatasetID | Downsampling replicate identifier | 1 |

The experiment identifier is constructed as `{Celltype}.{PrecRare}.{DatasetID}`.

### Example

Run the following command from the project root directory to execute aKNNO.

```bash
Rscript code.for.benchmarking/04_run_methods/run_aKNNO_benchmarkdata.R PBMC3k Naive 0.05 1
```

This example corresponds to the first downsampling replicate of the PBMC3k dataset with naive CD4 T cells as the target population at a rare-cell proportion of 5%.

## Expected outputs

For each benchmarking dataset, the output files are saved in the following directory.

```text
output/{SampleID}/{Method}/
```

| Output file | Description |
|-------------|-------------|
| `finalcluster_{experimentID}.csv` | Cluster assignment for each cell |
| `runtime_{experimentID}.csv` | Runtime in minutes |
| `memory_{experimentID}.csv` | Peak resident memory usage in GiB |

For example, running aKNNO using the command above generates the following files.

```text
output/PBMC3k/aKNNO/
├── finalcluster_Naive.0.05.1.csv
├── runtime_Naive.0.05.1.csv
└── memory_Naive.0.05.1.csv
```

Peak resident memory usage is obtained from the `VmHWM` field of `/proc/self/status`.

