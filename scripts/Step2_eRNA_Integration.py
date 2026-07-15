"""
Step2_eRNA_Integration.py
Description: Single-cell eRNA analysis and integration pipeline.
This script extracts eRNA counts, filters genomic regions, normalizes the data,
and calculates cluster-specific eRNA expression and highly variable features.
Usage Example: 
    python scripts/Step2_eRNA_Integration.py --project_id GSE44618 --leiden_res 0.5
"""

import os
import csv
import argparse
import subprocess
import numpy as np
import pandas as pd
import scanpy as sc

def parse_args():
    """Parse command-line arguments for flexible pipeline execution."""
    parser = argparse.ArgumentParser(description="eRNA downstream integration and analysis pipeline.")
    
    # I/O Arguments
    parser.add_argument('--project_id', type=str, default='example_dataset', 
                        help='Prefix for input/output files (default: example_dataset)')
    parser.add_argument('--erna_dir', type=str, default='data/raw/te', 
                        help='Directory containing raw eRNA duplication CSVs')
    
    # Analysis Arguments
    parser.add_argument('--leiden_res', type=float, default=0.5, 
                        help='Resolution for Leiden clustering (default: 0.5)')
    parser.add_argument('--target_sum', type=float, default=1e4, 
                        help='Target sum for CPM normalization (default: 10000)')
    
    return parser.parse_args()

def main():
    args = parse_args()
    
    # ==========================================
    # 1. Global Settings & Path Configurations
    # ==========================================
    sc.settings.verbosity = 3
    sc.logging.print_header()
    sc.settings.set_figure_params(dpi=150, facecolor="white")

    # Ensure output directories exist in the standardized repository structure
    os.makedirs('results/erna_count', exist_ok=True)
    os.makedirs('results/cluster', exist_ok=True)
    os.makedirs('results/mean', exist_ok=True)
    os.makedirs('results/figures', exist_ok=True)
    sc.settings.figdir = 'results/figures/'

    # ==========================================
    # 2. Data Loading & Cell Filtering
    # ==========================================
    print(f"Step 1: Reading eRNA count matrix for {args.project_id}...")
    erna_file = f"{args.erna_dir}/{args.project_id}_eRNA_deduplication.csv"
    data = pd.read_csv(erna_file, sep='\t')

    # Set multi-index using the first 6 metadata columns
    data.set_index(list(data.columns[:6]), inplace=True)

    # Load high-quality cell observations filtered from Step 1
    obs_file = f"results/obs/{args.project_id}_obs.csv"
    filter_obs = pd.read_csv(obs_file, index_col=0)

    # Subset the eRNA matrix to keep only the filtered high-quality cells
    filter_eRNA = data.loc[:, filter_obs.index]

    # Remove rows (eRNA regions) where expression is zero across all remaining cells
    filter_eRNA = filter_eRNA.loc[~(filter_eRNA == 0).all(axis=1)]
    
    # Save the filtered eRNA count matrix
    filter_out_path = f"results/erna_count/{args.project_id}_eRNA_filter_count.tsv"
    filter_eRNA.to_csv(filter_out_path, sep='\t')

    # ==========================================
    # 3. Genomic Region Filtering (Shell Call)
    # ==========================================
    print("Step 2: Running genome_filter.sh to filter genomic regions...")
    # Using subprocess to execute the shell script cleanly within the Python environment
    subprocess.run(["bash", "scripts/genome_filter.sh", args.project_id], check=True)

    # ==========================================
    # 4. Format Output Matrices
    # ==========================================
    print("Step 3: Formatting annotated eRNA count matrices...")
    anno_out_path = f"results/erna_count/{args.project_id}_eRNA_Anno_count.tsv"
    
    # Extract the header (cell names) from the filtered matrix
    with open(filter_out_path, 'r') as file:
        csv_reader = csv.reader(file, delimiter='\t')
        first_line = next(csv_reader)
        first_line_str = '\t'.join(first_line) + '\n'
        
    # Prepend the extracted header to the newly generated annotation count matrix
    with open(anno_out_path, 'r') as file:
        content = file.read()
    with open(anno_out_path, 'w') as file:
        file.write(first_line_str + content) 

    # ==========================================
    # 5. AnnData Construction & Normalization
    # ==========================================
    print("Step 4: Constructing eRNA AnnData and performing normalization...")
    df = pd.read_csv(anno_out_path, sep='\t')
    df.set_index(list(df.columns[:6]), inplace=True)
    df = df.droplevel([1,2,3,4,5])  # Drop metadata levels for AnnData compatibility

    adata = sc.AnnData(X=df.T)
    # Normalize counts per cell to target_sum (CPM)
    sc.pp.normalize_total(adata, target_sum=args.target_sum)

    # Map cluster metadata (e.g., Leiden clusters) from Step 1
    adata.obs['leiden'] = filter_obs['leiden'].astype('category')
    
    # Import UMAP coordinates from the main gene AnnData object
    gene_adata = sc.read_h5ad(f"results/h5ad/{args.project_id}_leiden.h5ad")
    adata.obsm["X_umap"] = gene_adata.obsm["X_umap"]
    adata.raw = adata

    # ==========================================
    # 6. Cluster Expression Statistics
    # ==========================================
    print("Step 5: Calculating eRNA expression statistics per cluster...")
    clusters = adata.obs['leiden'].cat.categories
    eRNA_expression = (adata.X > 0).astype(int) 
    cluster_cells = {cluster: np.where(adata.obs['leiden'] == cluster)[0] for cluster in clusters}

    eRNA_cluster_expression = {}
    for eRNA_idx, eRNA in enumerate(adata.var_names):
        expression_per_cluster = [
            np.any(eRNA_expression[cluster_cells[cluster], eRNA_idx]) 
            for cluster in clusters
        ]
        eRNA_cluster_expression[eRNA] = [clusters[i] for i, exp in enumerate(expression_per_cluster) if exp]

    # Save eRNA detection counts per cluster
    eRNA_cluster_df = pd.DataFrame(eRNA_cluster_expression.items(), columns=['eRNA', 'Clusters'])
    eRNA_cluster_df_expanded = eRNA_cluster_df.explode('Clusters').reset_index(drop=True)
    cluster_counts = eRNA_cluster_df_expanded.groupby('Clusters')['eRNA'].count().reset_index(name='eRNA_count')
    cluster_counts.to_csv(f'results/cluster/{args.project_id}_cluster_erna_count.tsv', sep='\t')

    # Save total cell counts per cluster
    category_df = adata.obs['leiden'].value_counts().reset_index()
    category_df.columns = ['Clusters', 'Cell Count']
    category_df.to_csv(f'results/cluster/{args.project_id}_cluster_cell_count.tsv', sep='\t')

    # Calculate and save mean expression per subgroup
    mean_expression_df = pd.DataFrame(index=adata.var_names)
    for subgroup in clusters:
        subgroup_mask = adata.obs['leiden'] == subgroup
        subgroup_mean = adata.X[subgroup_mask, :].mean(axis=0)
        mean_expression_df[f'Leiden_{subgroup}_mean'] = subgroup_mean
    mean_expression_df.to_csv(f'results/mean/{args.project_id}_mean_exp.tsv', sep='\t')

    # ==========================================
    # 7. Dimensionality Reduction & DEG
    # ==========================================
    print(f"Step 6: Log transformation, HVG detection, and clustering (Resolution: {args.leiden_res})...")
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)
    
    # Filter to highly variable eRNAs for downstream clustering
    adata = adata[:, adata.var.highly_variable].copy()
    sc.pp.scale(adata, max_value=10)

    # Re-run PCA, Neighbors, and Leiden clustering explicitly for eRNA features
    sc.tl.pca(adata, n_comps=30)
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=30)
    sc.tl.leiden(adata, resolution=args.leiden_res)
    sc.tl.umap(adata)
    
    # Save UMAP plot
    sc.pl.umap(adata, color='leiden', save=f'_eRNA_clusters_{args.project_id}.png')

    # Re-map standard string labels for marker gene ranking
    adata.obs['leiden_str'] = adata.obs['leiden'].astype('str')
    sc.tl.rank_genes_groups(adata, "leiden_str", method="wilcoxon")

    # ==========================================
    # 8. Save Final Object
    # ==========================================
    results_file = f"results/h5ad/{args.project_id}_eRNA.h5ad"
    adata.write(results_file)
    print(f"eRNA Integration completed successfully! Results saved to {results_file}")

if __name__ == "__main__":
    main()