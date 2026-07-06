import os
import numpy as np
import scirpy as ir
import pandas as pd
from cycler import cycler
from matplotlib import cm as mpl_cm
from matplotlib import pyplot as plt
from pathlib import Path
import seaborn as sns
import warnings

#annotate TCR clone-id
cd /home/TCR
[print(f) for f in os.listdir()]
sample_files = [os.path.abspath(f) for f in os.listdir() if f.endswith('.csv')]

dfs = []
for file_path in sample_files:
    sample_id = Path(file_path).stem.replace('_filtered_contig_annotations', '')
    df = pd.read_csv(file_path)
    df['sample'] = sample_id
    dfs.append(df)

merged_df = pd.concat(dfs, ignore_index=True)

merged_df['cell-id'] = merged_df['sample'] + '_' + merged_df['barcode']
columns = merged_df.columns.tolist()
columns.remove('cell-id')
columns.insert(0, 'cell-id')
merged_df = merged_df[columns]
merged_df = merged_df.drop('barcode', axis=1)

merged_df = merged_df.rename(columns={merged_df.columns[0]: 'barcode'})
merged_df = merged_df.set_index('barcode')
merged_df.to_csv("TCR_primary.csv", index=True)

adata_tcr = ir.io.read_10x_vdj('TCR_primary.csv')
ir.tl.chain_qc(adata_tcr)
adata_tcr_filtered = adata_tcr[~adata_tcr.obs["chain_pairing"].isin(["orphan VJ", "orphan VDJ"])].copy()
ir.pp.ir_dist(adata_tcr_filtered, sequence="aa")
ir.tl.define_clonotype_clusters(adata_tcr_filtered, sequence="aa", receptor_arms="all", dual_ir="primary_only")
adata_tcr_filtered.obs.to_csv("adata_tcr_annotated.csv")

#annotate BCR clone-id
cd /home//BCR
[print(f) for f in os.listdir()]
sample_files = [os.path.abspath(f) for f in os.listdir() if f.endswith('.csv')]

dfs = []
for file_path in sample_files:
    sample_id = Path(file_path).stem.replace('_filtered_contig_annotations', '')
    df = pd.read_csv(file_path)
    df['sample'] = sample_id
    dfs.append(df)
merged_df = pd.concat(dfs, ignore_index=True)

merged_df['cell-id'] = merged_df['sample'] + '_' + merged_df['barcode']
columns = merged_df.columns.tolist()
columns.remove('cell-id')
columns.insert(0, 'cell-id')
merged_df = merged_df[columns]
merged_df.drop('barcode', axis=1, inplace=True)
merged_df = merged_df.rename(columns={merged_df.columns[0]: 'barcode'})
merged_df = merged_df.set_index('barcode')
merged_df.to_csv("BCR_primary.csv", index=True)

adata_bcr = ir.io.read_10x_vdj('BCR_primary.csv')
ir.tl.chain_qc(adata_bcr)
adata_bcr_filtered = adata_bcr[adata_bcr.obs["chain_pairing"].isin(["single pair"])].copy()
ir.pp.ir_dist(adata_bcr_filtered, metric="normalized_hamming", cutoff=15, sequence="nt", histogram=True)
ir.tl.define_clonotype_clusters(
    adata_bcr_filtered,
    sequence="nt",
    metric="normalized_hamming",
    receptor_arms="all",
    dual_ir="any",
    same_v_gene=True,
    same_j_gene=True,
    partitions="fastgreedy",
    key_added="clone_id_85_similarity",
)
adata_bcr_filtered.obs.to_csv("adata_bcr_annotated.csv")


