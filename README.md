# RareCellBenchmarking

Code for **“A systematic benchmark and practical guide for rare-cell detection in single-cell RNA-seq data.”**

This repository contains analysis scripts for benchmarking existing rare cell detection methods.

## Software requirements

- R version 4.2.3
- Python version 3.9

## Installation

For detailed installation instructions for each rare cell detection method, please refer to its original publication and accompanying software documentation.

### 4.1 aKNNO
- GitHub repository: https://github.com/liuqivandy/aKNNO
- Script: `code/run_methods/run_aKNNO.R`

#### Software dependencies
- R (>= 4.0)
- Seurat
- Matrix (>= 1.2)
- ggplot2
- dplyr
- tidyr
- RANN
- devtools (for installation)

#### Installation
Install the required R packages from CRAN.

```r
install.packages(c("Seurat", "Matrix", "ggplot2", "dplyr",
                   "tidyr", "RANN", "devtools"))
```

Install aKNNO from its official GitHub repository.

```r
devtools::install_github("liuqivandy/aKNNO")
```

Verify the installation.

```r
library(aKNNO)
library(Seurat)

packageVersion("aKNNO")
packageVersion("Seurat")
```

#### Reference

Li et al. (2024). aKNNO: single-cell and spatial transcriptomics
clustering with an optimized adaptive k-nearest neighbor graph.
Genome Biology.


## Execution

Run the following command from the project root directory.

```bash
Rscript code/run_methods/run_aKNNO.R PBMC3k Naive 0.05 1
```

The script accepts four positional arguments.

| Argument | Description | Example |
|----------|-------------|---------|
| SampleID | Original dataset identifier | PBMC3k |
| Celltype | Target cell population identifier | Naive |
| PrecRare | Target rare-cell proportion | 0.05 |
| DatasetID | Downsampling replicate identifier | 1 |

The example corresponds to the first downsampling replicate of the
PBMC3k dataset with a target rare-cell proportion of 5%.


## Expected outputs

Three CSV files are generated in `output/{SampleID}/aKNNO/`.

| Output file | Description |
|-------------|-------------|
| `finalcluster_{experimentID}.csv` | Cluster assignment for each cell |
| `runtime_{experimentID}.csv` | Runtime in minutes |
| `memory_{experimentID}.csv` | Peak resident memory usage in GiB |

Example output files:

```text
output/PBMC3k/aKNNO/
├── finalcluster_Naive.0.05.1.csv
├── runtime_Naive.0.05.1.csv
└── memory_Naive.0.05.1.csv
```

## Demo

To use your own data, adapt the example code and update the input and output paths accordingly.
