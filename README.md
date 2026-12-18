# CardioSNP2Enhancer

<!-- Badges -->
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Release](https://img.shields.io/github/v/release/rshikha95/CHDSNPExplorer?color=blue&label=Database%20Release)](https://github.com/rshikha95/CHDSNPExplorer/releases)
[![Shiny App](https://img.shields.io/badge/Web%20App-Live%20on%20shinyapps.io-success?logo=r)](https://sup7nv-shikha-vashisht.shinyapps.io/CardioSNP2Enhancer/)
[![R-CMD-check](https://img.shields.io/badge/R%20build-passing-brightgreen.svg)]()

> **A Dynamic Platform for the Functional Prioritization and *In Vivo* Validation of Non-Coding Variants in Congenital Heart Disease (CHD)**

---

## Interactive Web Application
Interrogate non-coding Congenital Heart Disease variants (SNPs) curated from the GWAS Catalog and ClinVar that map to candidate cardiac enhancers. Examine their impact on transcription factor binding motifs and assess sequence conservation across 100 vertebrate species through an intuitive, code-free interface:
**[Launch the CardioSNP2Enhancer Web App](https://sup7nv-shikha-vashisht.shinyapps.io/CardioSNP2Enhancer/)**

---

## Overview

Over 90% of genetic variants associated with **Congenital Heart Disease (CHD)** reside in non-coding regions, presenting a major bottleneck for identifying causal variants and molecular disease mechanisms.

**CardioSNP2Enhancer** is an open-source R package and automated analytical framework that systematically prioritizes functional non-coding variants within human cardiac enhancers. The platform moves beyond computational predictions: prioritized regulatory elements have been **experimentally validated *in vivo* in stable transgenic zebrafish lines**, demonstrating robust cardiac enhancer activity during development.

To ensure long-term sustainability, the platform features an automated pipeline that continuously intakes updated data from the **GWAS Catalog** and **ClinVar**, recalculates intersections with human fetal heart derived ChiP-Seq data and publish updated SQLite database releases every four months.

---

## Key Features

* **Multi-Layered Genomic Integration:** Integrates GWAS-catalog SNPs and ClinVar CHD-SNPs embedded within 150bp long genomic elements with human fetal heart ChIP-seq chromatin profiles across 9 Carnegie stages (CS13–CS23).
* **Comprehensive Functional Annotation:**
  * Identifies candidate human cardiac enhancers.
  * Annotates  significant transcription factor binding site (TFBS) motif (JASPAR 2022 CORE).
  * Calculates base-pair evolutionary conservation across 100 vertebrate genomes (phastCons scores).
  * Colocalizes variants with human cardiac eQTL targets across 4 cardiovascular tissues (GTEx v8).
* ***In Vivo* Biological Validation:** Candidate enhancers were cloned into dual-promoter reporter vectors (`e1b-Tol2-GFP` and `hsp70-mRFP`) and tested in zebrafish embryos, achieving *in vivo* enhancer regulatory activity** driving heart-specific expression.
* **Living Database:** Built on an indexed SQLite database automatically updated on a recurring schedule and published via GitHub Releases.

---

## Installation Guide


`CardioSNP2Enhancer` integrates packages from both **CRAN** and **Bioconductor**. Choose whichever installation method suits your current workflow:

---

### Method 1: Ultra-Fast Parallel Install via `pak` (Recommended)

[`pak`](https://pak.r-lib.org/) is the fastest and most reliable installer. It resolves GitHub, CRAN and Bioconductor dependencies in parallel using pre-compiled binaries, cutting installation time from 20 minutes down to ~2 minutes:

```r
# 1. Install pak if not already present
if (!requireNamespace("pak", quietly = TRUE)) {
  install.packages("pak")
}

# 2. Fast, parallel installation of package and all Bioconductor dependencies
pak::pkg_install("rshikha95/CHDSNPExplorer")

### Method 2: Standard Installation via `BiocManager`

# 1. Install BiocManager if needed

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# 2. Directly install from GitHub with Bioconductor dependency resolution
BiocManager::install("rshikha95/CHDSNPExplorer")


### Method 3: Classic Installation via `remotes`

# 1. Install required bootstrap managers

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")

# 2. Install from GitHub
remotes::install_github("rshikha95/CHDSNPExplorer")


You can install the development version of **CardioSNP2Enhancer** directly from GitHub:

```r
# Install remotes if not already installed
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}

# Install CardioSNP2Enhancer
remotes::install_github("rshikha95/CHDSNPExplorer")
