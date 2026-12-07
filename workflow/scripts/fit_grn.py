"""Build the Oracle object and fit the stage-specific GRNs (the slow step, about 10 min).

Steps: raw counts -> Oracle -> PCA -> KNN imputation -> per-stage links (ridge) -> filter -> simulation model.
"""
import argparse
import time

import numpy as np
import pandas as pd
import scanpy as sc

import common  # noqa: F401  (sets PATH and the matplotlib backend)
import celloracle as co

ap = argparse.ArgumentParser()
ap.add_argument("--rna", required=True)
ap.add_argument("--base-grn", required=True)
ap.add_argument("--cluster-column", default="cell_type")
ap.add_argument("--embedding", default="X_umap")
ap.add_argument("--alpha", type=float, default=10)
ap.add_argument("--p", type=float, default=0.001)
ap.add_argument("--top-n", default="none", help="keep only the top-N links per stage by |coef|; 'none' = keep all links with p <= --p")
ap.add_argument("--k-fraction", type=float, default=0.025)
ap.add_argument("--n-jobs", type=int, default=4)
ap.add_argument("--seed", type=int, default=0, help="best-effort seed for numpy / random (CellOracle does not expose one for the bagging step)")
ap.add_argument("--out-oracle", required=True)
ap.add_argument("--out-links", required=True)
a = ap.parse_args()
import random
random.seed(a.seed); np.random.seed(a.seed)

T0 = time.time()
def stamp(msg):
    print(f"[{(time.time() - T0) / 60:6.1f} min] {msg}", flush=True)

adata = sc.read_h5ad(a.rna)
adata = adata[:, adata.var["keep_for_GRN"]].copy()
adata.X = adata.layers["raw_count"].copy()
for key in ("log1p", "hvg", "pca", "neighbors", "umap"):   # stale entries from the log-normalised object
    adata.uns.pop(key, None)
print(adata)

oracle = co.Oracle()
oracle.import_anndata_as_raw_count(adata=adata, cluster_column_name=a.cluster_column, embedding_name=a.embedding)
oracle.import_TF_data(TF_info_matrix=pd.read_parquet(a.base_grn))
oracle.perform_PCA()
n_comps = min(int(np.where(np.diff(np.diff(np.cumsum(oracle.pca.explained_variance_ratio_)) > 0.002))[0][0]), 50)
k = int(a.k_fraction * oracle.adata.shape[0])
print("PCs:", n_comps, "| k:", k)
stamp('PCA done; KNN imputation')
oracle.knn_imputation(n_pca_dims=n_comps, k=k, balanced=True, b_sight=k * 8, b_maxl=k * 4, n_jobs=a.n_jobs)

stamp('fitting links (slowest step)')
links = oracle.get_links(cluster_name_for_GRN_unit=a.cluster_column, alpha=a.alpha, verbose_level=0)
top_n = None if str(a.top_n).lower() == "none" else int(a.top_n)
links.filter_links(p=a.p, weight="coef_abs", threshold_number=top_n)
print("links kept per stage:", {c: len(v) for c, v in links.filtered_links.items()})
stamp('links done; building the simulation model')
oracle.get_cluster_specific_TFdict_from_Links(links_object=links)
oracle.fit_GRN_for_simulation(alpha=a.alpha, use_cluster_specific_TFdict=True)
stamp('simulation model fitted; saving')
oracle.to_hdf5(a.out_oracle)
links.to_hdf5(file_path=a.out_links)
stamp('done')
