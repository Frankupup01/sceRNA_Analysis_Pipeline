"""
Step3_seRNA_Integration.py
Description: Single-cell seRNA analysis and integration pipeline.
This script extracts seRNA counts, filters genomic regions, normalizes the data,
and calculates cluster-specific seRNA expression and highly variable features.
Usage Example: 
    python scripts/Step3_seRNA_Integration.py --project_id GSE52529 --leiden_res 0.5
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
    parser = argparse.ArgumentParser(description="seRNA downstream integration and analysis pipeline.")
    
    # I/O Arguments
    parser.add_argument('--project_id', type=str, default='example_dataset', 
                        help='Prefix for input/output files (default: example_dataset)')
    parser.add_argument('--serna_dir', type=str, default='data/raw/se', 
                        help='Directory containing raw seRNA duplication CSVs')
    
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

    # Ensure output directories exist
    os.makedirs('results/Serna_count', exist_ok=True)
    os.makedirs('results/cluster', exist_ok=True)
    os.makedirs('results/mean', exist_ok=True)
    os.makedirs('results/figures', exist_ok=True)
    sc.settings.figdir = 'results/figures/'

    # ==========================================
    # 2. Data Loading & Cell Filtering
    # ==========================================
    print(f"Step 1: Reading seRNA count matrix for {args.project_id}...")
    serna_file = f"{args.serna_dir}/{args.project_id}_SeRNA_deduplication.csv"
    data = pd.read_csv(serna_file, sep='\t')

    data.set_index(list(data.columns[:6]), inplace=True)

    obs_file = f"results/obs/{args.project_id}_obs.csv"
    filter_obs = pd.read_csv(obs_file, index_col=0)

    filter_eRNA = data.loc[:, filter_obs.index]
    filter_eRNA = filter_eRNA.loc[~(filter_eRNA == 0).all(axis=1)]
    
    filter_out_path = f"results/Serna_count/{args.project_id}_SeRNA_filter_count.tsv"
    filter_eRNA.to_csv(filter_out_path, sep='\t')

    # ==========================================
    # 3. Genomic Region Filtering (Shell Call)
    # ==========================================
    print("Step 2: Running se_bed.sh to filter genomic regions...")
    # Executing the seRNA specific bash script
    subprocess.run(["bash", "scripts/se_bed.sh", args.project_id], check=True)

    # ==========================================
    # 4. Format Output Matrices
    # ==========================================
    print("Step 3: Formatting annotated seRNA count matrices...")
    anno_out_path = f"results/Serna_count/{args.project_id}_SeRNA_Anno_count.tsv"
    
    with open(filter_out_path, 'r') as file:
        csv_reader = csv.reader(file, delimiter='\t')
        first_line = next(csv_reader)
        first_line_str = '\t'.join(first_line) + '\n'
        
    with open(anno_out_path, 'r') as file:
        content = file.read()
    with open(anno_out_path, 'w') as file:
        file.write(first_line_str + content) 

    # ==========================================
    # 5. AnnData Construction & Normalization
    # ==========================================
    print("Step 4: Constructing seRNA AnnData and performing normalization...")
    df = pd.read_csv(anno_out_path, sep='\t')
    df.set_index(list(df.columns[:6]), inplace=True)
    df = df.droplevel([1,2,3,4,5]) 

    adata = sc.AnnData(X=df.T)
    sc.pp.normalize_total(adata, target_sum=args.target_sum)

    adata.obs['leiden'] = filter_obs['leiden'].astype('category')
    
    gene_adata = sc.read_h5ad(f"results/h5ad/{args.project_id}_leiden.h5ad")
    adata.obsm["X_umap"] = gene_adata.obsm["X_umap"]
    adata.raw = adata

    # ==========================================
    # 6. Cluster Expression Statistics
    # ==========================================
    print("Step 5: Calculating seRNA expression statistics per cluster...")
    clusters = adata.obs['leiden'].cat.categories
    eRNA_cluster_expression = {}
    
    # Loop over features and evaluate expression in each cluster
    for eRNA in adata.var_names:
        clusters_with_expression = []
        for cluster in clusters:
            if adata[adata.obs['leiden'] == cluster, eRNA].X.sum() > 0:
                clusters_with_expression.append(cluster)
        eRNA_cluster_expression[eRNA] = clusters_with_expression
        
    eRNA_cluster_df = pd.DataFrame(eRNA_cluster_expression.items(), columns=['eRNA', 'Clusters'])
    eRNA_cluster_df_expanded = eRNA_cluster_df.explode('Clusters').reset_index(drop=True)  
    cluster_counts = eRNA_cluster_df_expanded.groupby('Clusters')['eRNA'].count().reset_index(name='eRNA_count')  
    cluster_counts.to_csv(f'results/cluster/{args.project_id}_cluster_Serna_count.tsv', sep='\t')

    mean_expression_df = pd.DataFrame(index=adata.var_names)
    for subgroup in clusters:
        subgroup_mask = adata.obs['leiden'] == subgroup
        subgroup_mean = adata.X[subgroup_mask, :].mean(axis=0)
        mean_expression_df[f'Leiden_{subgroup}_mean'] = subgroup_mean
    mean_expression_df.to_csv(f'results/mean/{args.project_id}_mean_Sexp.tsv', sep='\t')

    # ==========================================
    # 7. Dimensionality Reduction & DEG
    # ==========================================
    print(f"Step 6: Log transformation, HVG detection, and clustering (Resolution: {args.leiden_res})...")
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)
    
    adata = adata[:, adata.var.highly_variable].copy()
    sc.pp.scale(adata, max_value=10)

    # Perform PCA, Neighbors, and UMAP for seRNA features
    sc.tl.pca(adata, n_comps=25)
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=25)
    sc.tl.leiden(adata, resolution=args.leiden_res)
    sc.tl.umap(adata)
    
    sc.pl.umap(adata, color='leiden', save=f'_SeRNA_clusters_{args.project_id}.png')

    adata.obs['leiden_str'] = adata.obs['leiden'].astype('str')
    sc.tl.rank_genes_groups(adata, "leiden_str", method="wilcoxon")

    # ==========================================
    # 8. Save Final Object
    # ==========================================
    results_file = f"results/h5ad/{args.project_id}_SeRNA.h5ad"
    adata.write(results_file)
    print(f"seRNA Integration completed successfully! Results saved to {results_file}")

if __name__ == "__main__":
    main()