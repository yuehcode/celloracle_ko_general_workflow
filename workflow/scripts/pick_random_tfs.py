"""Helper: draw a reproducible set of random TFs for the control, to paste into the config (`random_control: tfs:`).

Pool = TFs with outgoing links in the fitted GRN (any stage), minus the genes you exclude (knocked-out TFs and the read-out gene).
Usage (celloracle env):
    python pick_random_tfs.py --links results/.../links.hdf5 --exclude RUNX1 FLI1 ITGA2B --n 12 --seed 1
"""
import argparse

import common  # noqa: F401
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--links", required=True)
ap.add_argument("--exclude", nargs="*", default=[])
ap.add_argument("--n", type=int, default=12)
ap.add_argument("--seed", type=int, default=7)
a = ap.parse_args()

links = common.load_oracle(a.links)
pool = sorted(set().union(*[set(v.source) for v in links.filtered_links.values()]) - set(a.exclude))
picked = list(np.random.RandomState(a.seed).choice(pool, size=min(a.n, len(pool)), replace=False))
print(f"# {len(picked)} random TFs from a pool of {len(pool)} (seed {a.seed})")
print("tfs: [" + ", ".join(picked) + "]")
