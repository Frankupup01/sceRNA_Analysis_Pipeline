"""
Step1B_LeidenClustering.py
Description: Single-cell RNA-seq analysis pipeline branch B.
This script performs quality control, true TPM normalization, dimensionality reduction, 
unsupervised Leiden clustering, and Differential Expression Gene (DEG) analysis.
Usage Example: 
    python Step1B_LeidenClustering.py --project_id GSE107864-MCF7 --leiden_res 0.5
"""

import os
import argparse
import pandas as pd
import numpy as np
import scanpy as sc
import anndata as ad

def parse_args():
    """Parse command-line arguments for flexible pipeline execution."""
    parser = argparse.ArgumentParser(description="Unsupervised clustering pipeline for scRNA-seq.")
    
    # I/O Arguments
    parser.add_argument('--project_id', type=str, default='example_dataset', 
                        help='Prefix for input/output files (default: example_dataset)')
    
    # QC Filtering Arguments
    parser.add_argument('--min_genes', type=int, default=200, help='Minimum genes expressed per cell (default: 200)')
    parser.add_argument('--min_cells', type=int, default=3, help='Minimum cells expressing a gene (default: 3)')
    parser.add_argument('--max_genes', type=int, default=20000, help='Maximum genes per cell to filter doublets (default: 20000)')
    parser.add_argument('--max_mt_pct', type=float, default=40.0, help='Maximum mitochondrial percentage (default: 40.0)')
    
    # Clustering Arguments
    parser.add_argument('--leiden_res', type=float, default=0.5, help='Resolution for Leiden clustering (default: 0.5)')
    
    return parser.parse_args()

def main():
    args = parse_args()
    
    # ==========================================
    # 1. Global Settings & Path Configurations
    # ==========================================
    sc.settings.verbosity = 3
    sc.logging.print_header()
    sc.settings.set_figure_params(dpi=150, facecolor="white")

    # Define paths dynamically based on arguments
    data_file = f'data/raw/{args.project_id}_features_length.csv'

    os.makedirs('results/h5ad', exist_ok=True)
    os.makedirs('results/DEG', exist_ok=True)
    os.makedirs('results/figures', exist_ok=True)
    sc.settings.figdir = 'results/figures/'

    # ==========================================
    # 2. Data Loading & AnnData Initialization
    # ==========================================
    print(f"Step 1: Reading raw counts for project {args.project_id}...")
    df = pd.read_csv(data_file, sep='\t', index_col=0)

    length_series = df['Length']
    counts_df = df.drop(columns=['Length'])

    adata = sc.AnnData(X=counts_df.T)
    adata.var['Length'] = length_series
    adata.obs_names = adata.obs_names.str.replace("./bam/", "", regex=False)

    # ==========================================
    # 3. Quality Control (QC)
    # ==========================================
    print("Step 2: Calculating QC metrics...")
    adata.var["mt"] = adata.var_names.str.startswith("MT-")

    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True
    )

    sc.pl.violin(
        adata,
        ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
        jitter=0.4,
        multi_panel=True,
        save=f'_PreQC_{args.project_id}.png'
    )

    # ==========================================
    # 4. Filtering & True TPM Normalization
    # ==========================================
    print("Step 3: Filtering low-quality cells/genes and converting to TPM...")
    # Apply dynamically passed thresholds
    sc.pp.filter_cells(adata, min_genes=args.min_genes)
    sc.pp.filter_genes(adata, min_cells=args.min_cells)

    adata = adata[adata.obs.n_genes_by_counts < args.max_genes, :]
    adata = adata[adata.obs.pct_counts_mt < args.max_mt_pct, :].copy()

    def calculate_true_tpm(adata_obj):
        gene_lengths_kb = adata_obj.var['Length'].values / 1000.0
        rpk = adata_obj.X / gene_lengths_kb
        scaling_factors = rpk.sum(axis=1) / 1e6
        tpm = rpk / (scaling_factors[:, None] + 1e-9) 
        return tpm

    adata.raw = adata
    adata.X = calculate_true_tpm(adata)

    # ==========================================
    # 5. Dimensionality Reduction
    # ==========================================
    print("Step 4: Preprocessing and dimensionality reduction...")
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)
    adata = adata[:, adata.var.highly_variable].copy()

    sc.pp.regress_out(adata, ["total_counts", "pct_counts_mt"])
    sc.pp.scale(adata, max_value=10)

    sc.tl.pca(adata, svd_solver="arpack")
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=50)
    sc.tl.umap(adata)

    # ==========================================
    # 6. Unsupervised Clustering (Leiden)
    # ==========================================
    print(f"Step 5: Unsupervised Leiden clustering (Resolution: {args.leiden_res})...")
    # Apply dynamically passed clustering resolution
    sc.tl.leiden(adata, resolution=args.leiden_res, key_added='leiden_clusters')

    sc.pl.umap(adata, color=["leiden_clusters"], save=f'_leiden_clusters_{args.project_id}.png')

    # ==========================================
    # 7. Differential Expression Analysis (DEG)
    # ==========================================
    print("Step 6: Identifying cluster-specific marker genes and saving results...")
    sc.tl.rank_genes_groups(adata, "leiden_clusters", method="wilcoxon")

    result = adata.uns['rank_genes_groups']
    groups = result['names'].dtype.names

    marker_genes_list = []
    for group in groups:
        temp_df = sc.get.rank_genes_groups_df(adata, group=group).head(100)
        temp_df['leiden_cluster'] = group
        marker_genes_list.append(temp_df)

    marker_genes = pd.concat(marker_genes_list, ignore_index=True)
    marker_genes.to_csv(f'results/DEG/{args.project_id}_leiden_res_{args.leiden_res}_marker_genes.tsv', sep='\t', index=False)

    results_file = f"results/h5ad/{args.project_id}_leiden.h5ad"
    adata.write(results_file)

    print(f"Pipeline completed successfully. Results saved to {results_file}")

if __name__ == "__main__":
    main()