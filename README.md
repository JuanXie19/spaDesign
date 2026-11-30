# spaDesign: Simulation-based Experimental Design for Sequencing-based Spatial Transcriptomics Studies

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

## Overview

`spaDesign` is a statistical framework for optimizing sequencing-based spatial transcriptomics experiments.

It helps researchers answer the critical question: **"How much sequencing depth do I actually need?"** by quantifying how sequencing depth and signal strength (e.g., domain effect size) impact domain recovery performance (NMI/ARI). It provides tools to detect the **saturation depth**—the point where additional sequencing yields diminishing returns.

## Workflow
The framework follows these steps:
1. **feature selection:** Select domain-informative genes
2. **parameter estimation:** Learn spatial parameters from a pilot dataset.
3. **data simulation:** Generate new count matrices under varying sequencing depths and effect sizes/spatial disturbance.
4. **performance evaluation:** Applying clustering to simulated data and measure domain recovery using NMI.
5. **sequencing depth recommendation:** Fit smooth curve to model the relationship between NMI and sequencing depth, and identify the saturation point in the curve as recommended sequencing depth

---
The workflow is illustrated in the following figure:
![Workflow Diagram](man/figures/workflow.png)
## Installation

spaDesign requires R4.4 or later. On Windows, install the [Rtools version that matches your R version](https://cran.r-project.org/bin/windows/Rtools/).
You can install the development version of `spaDesign` from GitHub:

```r
if (!requireNamespace("devtools", quietly = TRUE))
    install.packages("devtools")

devtools::install_github("JuanXie19/spaDesign")
```

If the GitHub download fails, retry without GitHub credentials. The repository is public.

```r
if (!requireNamespace("remotes", quietly = TRUE)) {
    install.packages("remotes")
}

remotes::install_github(
    "JuanXie19/spaDesign",
    ref = "master",
    auth_token = NULL,
    upgrade = "never"
)
```

If the download still fails, use **Code → Download ZIP** on GitHub and select the downloaded source archive with `remotes::install_local(file.choose(), upgrade = "never")`.

## Tested environments
- **Windows (RStudio)** — R 4.4.3, Rtools44, spaDesign 0.0.0.9000 (commit `f608197`). GitHub source installation and package loading passed.
- **Ohio Supercomputer Center (OSC)** — Red Hat Enterprise Linux 9.6 (x86-64), R 4.4.0, spaDesign 0.0.0.9000. 
The OSC run used BRISC 1.0.6, Matrix 1.7-4, Seurat 5.4.0.9008, and SeuratObject 5.3.0.9002.

## Quick Start
```r
# load the package
library(spaDesign)
```
### 1. Create a `spaDesign` object
```r
DATA <- createDesignObject(count_matrix = count_matrix, loc = loc_file)
```

### 2. Select domain-informative features
```r
DATA <- featureSelection(object = DATA, logfc_cutoff = 0.7,
                              mean_in_cutoff = 1.8,
                              max_num_gene = 10,
                              n_cores = 4)
```
### 3. Parameter estimation
```r
# learning spatial distribution pattern 
DATA <- estimation_FGEM(DATA, iter_max = 1000,
                        M_candidates = 2:6,
                        tol = 0.1,
                        n_cores = 4, verbose = F)
# learning spatial expression pattern
DATA <- estimation_NNGP(DATA, n_neighbors = 10,
                        order = 'AMMD',
                        X = NULL, verbose = FALSE)
```
### 4. Simulate depth gradients and calculate performance
```r
# simulate across defined sequencing depth
res <- powerAnalysisEffectSize(
    DATA, es_range = 1,
    seq_depth_range = 1:5,
    n_rep = 3,
    n_cores = 4
)
```
### 5. Detect saturation and plot results
```r
saturation_point <- saturationDetection(res)
plotSaturation(saturation_point)
```
## Vignette

See the package vignette for a complete workflow, including the Shiny interface:

```r
vignette("spaDesign", package = "spaDesign")
```
[spaDesign vignette](https://htmlpreview.github.io/?https://github.com/JuanXie19/package-vignettes/blob/main/spaDesign.html)
