"""Shared helpers for the CellOracle knock-out workflow (run with the `celloracle` env python)."""
import os
import sys
from pathlib import Path

# pybedtools (imported by celloracle) looks for bedtools at import time; it lives next to this python
os.environ["PATH"] = str(Path(sys.executable).parent) + os.pathsep + os.environ["PATH"]

import matplotlib
matplotlib.use("Agg")
import numpy as np
import pandas as pd


def load_oracle(path):
    import celloracle as co
    return co.load_hdf5(str(path))


def mean_delta_by_stage(oracle, stages):
    """Mean (simulated - imputed) expression per gene and stage, in ln(1 + count) units. Rows = genes, columns = stages."""
    sim = np.asarray(oracle.adata.layers["simulated_count"])
    imp = np.asarray(oracle.adata.layers["imputed_count"])
    delta = pd.DataFrame(sim - imp, columns=oracle.adata.var_names)
    stage = oracle.adata.obs[oracle.cluster_column_name].astype(str).values
    return delta.groupby(stage).mean().reindex(stages).T
