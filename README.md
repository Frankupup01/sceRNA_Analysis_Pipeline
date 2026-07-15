# sceRNA & seRNA Analysis Pipeline

[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Build Status](https://github.com/your-username/sceRNA_Analysis_Pipeline/actions/workflows/ci_pipeline.yml/badge.svg)](https://github.com/your-username/sceRNA_Analysis_Pipeline/actions)

## Overview
This repository contains the standardized upstream and downstream analysis pipeline for single-cell enhancer RNA (sceRNA) and super-enhancer RNA (seRNA) data. The pipeline is designed to process raw count matrices, perform quality control, normalize data to true TPM, and identify cluster-specific marker genes using both known cell type annotations and unsupervised Leiden clustering.

**Copyright & Attribution** This analytical pipeline was developed and is maintained by the bioinformatics research team at **Southwest Jiaotong University** (Yukun Li, Zhiyun Guo, and Facheng Chen). It serves as the core framework for the sceRNAdb platform. The source code is provided under the MIT License. We kindly request that researchers correctly cite our associated publications and database when utilizing this pipeline in their work.

## Repository Structure
```text
sceRNA_Analysis_Pipeline/
├── .github/workflows/       # GitHub Actions CI/CD configuration
├── data/                    # Directory for input data
│   ├── raw/                 # Raw feature length and deduplication matrices (e.g., GSE36552)
│   └── metadata/            # Metadata and Reference files
│       ├── OverallSample.csv                        # Cell type annotation files
│       ├── Human_sorted_pooled_gene_lnc_flank.bed   # Human reference BED for eRNA/seRNA filtering
│       └── Mouse_sorted_pooled_gene_lnc_flank.bed   # Mouse reference BED for eRNA/seRNA filtering
├── scripts/                 # Core Python and Shell scripts
│   ├── Step1A_KnownCellTypes.py     # Pipeline using known annotations
│   ├── Step1B_LeidenClustering.py   # Pipeline using Leiden clustering
│   ├── Step2_eRNA_Integration.py    # eRNA extraction and integration
│   ├── Step3_seRNA_Integration.py   # seRNA extraction and integration
│   ├── genome_filter.sh             # Genomic region filtering for eRNA
│   └── se_bed.sh                    # Genomic region filtering for seRNA
├── notebooks/               # Jupyter notebooks for interactive analysis
├── results/                 # Directory for output files
│   ├── DEG/                 # Differentially Expressed Genes (.tsv)
│   ├── figures/             # UMAPs and QC violin plots (.png)
│   └── h5ad/                # Processed AnnData objects (.h5ad)
├── .gitignore               # Git ignore configuration
├── LICENSE.txt              # MIT License
├── requirements.txt         # Python dependencies
└── README.md                # Repository instructions