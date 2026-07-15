"""
Step1A_KnownCellTypes.py
Description: Single-cell RNA-seq analysis pipeline branch A.
This script performs quality control, true TPM normalization, dimensionality reduction, 
and Differential Expression Gene (DEG) analysis based on known cell type annotations.
Usage Example: 
    python scripts/Step1A_KnownCellTypes.py --project_id GSE71318 --metadata_file data/metadata/OverallSample.csv --max_mt_pct 60.0
"""

import os
import argparse
import pandas as pd
import numpy as np
import scanpy as sc
import anndata as ad

def parse_args():
    """Parse command-line arguments for flexible pipeline execution."""
    parser = argparse.ArgumentParser(description="Analysis pipeline based on known cell type annotations.")
    
    # I/O Arguments
    parser.add_argument('--project_id', type=str, default='example_dataset', 
                        help='Prefix for input/output files (default: example_dataset)')
    parser.add_argument('--metadata_file', type=str, default='data/metadata/OverallSample.csv', 
                        help='Path to the metadata CSV file containing cell type annotations')
    
    # QC Filtering Arguments
    parser.add_argument('--min_genes', type=int, default=200, help='Minimum genes expressed per cell (default: 200)')
    parser.add_argument('--min_cells', type=int, default=3, help='Minimum cells expressing a gene (default: 3)')
    parser.add_argument('--max_genes', type=int, default=16000, help='Maximum genes per cell to filter doublets (default: 16000)')
    parser.add_argument('--max_mt_pct', type=float, default=60.0, help='Maximum mitochondrial percentage (default: 60.0)')
    
    return parser.parse_args()

def main():
    args = parse_args()
    
    # ==========================================
    # 1. Global Settings & Path Configurations
    # ==========================================
    # Configure scanpy settings for reproducibility and publication-quality figures
    sc.settings.verbosity = 3
    sc.logging.print_header()
    sc.settings.set_figure_params(dpi=150, facecolor="white")

    # Define paths dynamically based on arguments
    data_file = f'data/raw/{args.project_id}_features_length.csv'
    metadata_file = args.metadata_file

    # Ensure output directories exist
    os.makedirs('results/h5ad', exist_ok=True)
    os.makedirs('results/DEG', exist_ok=True)
    os.makedirs('results/figures', exist_ok=True)
    sc.settings.figdir = 'results/figures/'

    # ==========================================
    # 2. Data Loading & AnnData Initialization
    # ==========================================
    print(f"Step 1: Reading raw counts for project {args.project_id}...")
    df = pd.read_csv(data_file, sep='\t', index_col=0)

    # Isolate the 'Length' column and extract the pure Raw Counts matrix
    length_series = df['Length']
    counts_df = df.drop(columns=['Length'])

    # Initialize AnnData with Raw Counts (Cells x Genes) and store lengths in .var
    adata = sc.AnnData(X=counts_df.T)
    adata.var['Length'] = length_series

    # Clean cell barcodes by removing technical prefixes (vectorized for efficiency)
    adata.obs_names = adata.obs_names.str.replace("./bam/", "", regex=False)

    # ==========================================
    # 3. Metadata Integration
    # ==========================================
    print("Step 2: Loading and integrating known cell type annotations...")
    cellType_df = pd.read_csv(metadata_file)

    # Filter metadata for the current dataset and extract required columns
    cellType_df = cellType_df[cellType_df['Dataset ID'] == args.project_id][['Sample ID', 'Cell type']]

    # Set 'Sample ID' as index to leverage Pandas' automatic index alignment
    cellType_df.set_index('Sample ID', inplace=True)
    adata.obs['cellType'] = cellType_df['Cell type']

    # ==========================================
    # 4. Quality Control (QC)
    # ==========================================
    print("Step 3: Calculating QC metrics...")
    # Identify mitochondrial genes
    adata.var["mt"] = adata.var_names.str.startswith("MT-")

    # Calculate QC metrics on raw counts
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True
    )

    # ==========================================
    # 5. Filtering & True TPM Normalization
    # ==========================================
    print("Step 4: Filtering low-quality cells/genes and converting to TPM...")
    # Apply dynamically passed thresholds
    sc.pp.filter_cells(adata, min_genes=args.min_genes)
    sc.pp.filter_genes(adata, min_cells=args.min_cells)

    adata = adata[adata.obs.n_genes_by_counts < args.max_genes, :]
    adata = adata[adata.obs.pct_counts_mt < args.max_mt_pct, :].copy()

    def calculate_true_tpm(adata_obj):
        """
        Vectorized calculation of RPK and TPM to optimize processing speed.
        Formula: TPM = (Counts / Length_kb) / sum(Counts / Length_kb) * 1e6
        """
        gene_lengths_kb = adata_obj.var['Length'].values / 1000.0
        rpk = adata_obj.X / gene_lengths_kb
        scaling_factors = rpk.sum(axis=1) / 1e6
        # Add a pseudo-count (1e-9) to prevent division by zero in empty cells
        tpm = rpk / (scaling_factors[:, None] + 1e-9) 
        return tpm

    # Backup high-quality Raw Counts to .raw
    adata.raw = adata
    # Replace .X with the true TPM matrix
    adata.X = calculate_true_tpm(adata)

    # ==========================================
    # 6. Dimensionality Reduction & Visualization
    # ==========================================
    print("Step 5: Preprocessing and dimensionality reduction...")
    # Log(TPM + 1) transformation for variance stabilization
    sc.pp.log1p(adata)

    # Identify Highly Variable Genes (HVGs)
    sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)
    adata = adata[:, adata.var.highly_variable].copy()

    # Regress out technical confounders (sequencing depth and mitochondrial fraction)
    sc.pp.regress_out(adata, ["total_counts", "pct_counts_mt"])
    sc.pp.scale(adata, max_value=10)

    # PCA and Graph-based neighborhood graph construction
    sc.tl.pca(adata, svd_solver="arpack")
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=50)

    # UMAP embedding and visualization
    sc.tl.umap(adata)
    sc.pl.umap(adata, color=["cellType"], save=f'_known_celltype_{args.project_id}.png')

    # ==========================================
    # 7. Differential Expression Analysis (DEG)
    # ==========================================
    print("Step 6: Identifying marker genes and saving results...")
    # Filter out cells with missing or invalid annotations before DEG analysis
    adata_for_deg = adata[~adata.obs['cellType'].isna()].copy()
    adata_for_deg = adata_for_deg[adata_for_deg.obs['cellType'] != '/'].copy()

    # Perform Wilcoxon rank-sum test if multiple cell types exist
    if len(adata_for_deg.obs['cellType'].unique()) > 1:
        sc.tl.rank_genes_groups(adata_for_deg, "cellType", method="wilcoxon")
        
        result = adata_for_deg.uns['rank_genes_groups']
        groups = result['names'].dtype.names

        marker_genes_list = []
        for group in groups:
            # Extract Top 100 marker genes per cell type
            temp_df = sc.get.rank_genes_groups_df(adata_for_deg, group=group).head(100)
            temp_df['cellType'] = group
            marker_genes_list.append(temp_df)

        # Save Marker Genes to TSV
        marker_genes = pd.concat(marker_genes_list, ignore_index=True)
        marker_genes.to_csv(f'results/DEG/{args.project_id}_known_marker_genes.tsv', sep='\t', index=False)
    else:
        print("Not enough annotated cell types for DEG analysis. Skipping rank_genes_groups.")

    # Save the final AnnData object containing all embeddings and metadata
    results_file = f"results/h5ad/{args.project_id}_known.h5ad"
    adata.write(results_file)

    print(f"Pipeline completed successfully. Results saved to {results_file}")

if __name__ == "__main__":
    main()