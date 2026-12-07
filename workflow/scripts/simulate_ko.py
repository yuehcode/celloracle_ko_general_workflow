"""Simulate one knock-out (one or several genes set to 0) and save the mean predicted change per gene and stage."""
import argparse

import common
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--oracle", required=True)
ap.add_argument("--genes", required=True, help="comma-separated gene(s) set to 0")
ap.add_argument("--stages", required=True, help="comma-separated stage names in plotting order")
ap.add_argument("--n-propagation", type=int, default=3)
ap.add_argument("--out", required=True)
a = ap.parse_args()

genes = [g for g in a.genes.split(",") if g]
oracle = common.load_oracle(a.oracle)
oracle.simulate_shift(perturb_condition={g: 0.0 for g in genes}, n_propagation=a.n_propagation)
out = common.mean_delta_by_stage(oracle, a.stages.split(","))
out.index.name = "gene"
out.to_csv(a.out)
print("KO", genes, "->", a.out, out.shape)
