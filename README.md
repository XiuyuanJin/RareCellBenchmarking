# Benchmarking Rare Cell Detection Methods in scRNA-seq Data

Code for **“A systematic benchmark and practical guide for rare-cell detection in single-cell RNA-seq data.”**

This repository contains analysis scripts for benchmarking existing rare cell detection methods.

## Software requirements

The benchmarking analyses were performed using the following software versions.

- R version 4.2.3
- Python version 3.9

## Installation

Installation instructions and software dependencies for each method are provided below. For additional details, please refer to the original publications and accompanying software documentation.

### 1 aKNNO

- GitHub repository: https://github.com/liuqivandy/aKNNO
- Script: `code/03_run_methods/run_aKNNO_benchmarkdata.R`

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


### 2 CellSIUS

- GitHub repository: https://github.com/Novartis/CellSIUS
- Script: `code/03_run_methods/run_CellSIUS_benchmarkdata.R`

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

### 3 CIARA

- GitHub repository: https://github.com/ScialdoneLab/CIARA
- Script: `code/03_run_methods/run_CIARA_benchmarkdata.R`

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

### 4 EDGE

- GitHub repository: https://github.com/shawnstat/EDGE
- Script: `code/03_run_methods/run_EDGE_benchmarkdata.R`
- 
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

### 5 GiniClust3

- GitHub repository: https://github.com/rdong08/GiniClust3
- Script: `code/03_run_methods/run_GiniClust3_benchmarkdata.py`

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
python pip install numpy pandas scipy scikit-learn statsmodels anndata scanpy igraph louvain leidenalg
```

Install GiniClust3 from PyPI.

```bash
python pip install giniclust3
```

#### Reference

Dong and Yuan (2020). GiniClust3: a fast and memory-efficient tool for rare cell type identification. *BMC Bioinformatics*.

### 6 RaceID2

#### Software dependencies


#### Installation


#### Reference

### 7 RaceID3

#### Software dependencies


#### Installation


#### Reference

### 8 RareQ

#### Software dependencies


#### Installation


#### Reference


### 9 SCA

#### Software dependencies


#### Installation


#### Reference

### 10 scCAD

#### Software dependencies


#### Installation


#### Reference

### 11 SCISSORS

#### Software dependencies


#### Installation


#### Reference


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
Rscript code/run_methods/run_aKNNO.R PBMC3k Naive 0.05 1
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

