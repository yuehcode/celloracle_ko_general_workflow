"""Draw the heatmaps and the random-TF bar charts from the per-knock-out and per-random-TF tables.

Heatmaps (config `heatmaps`): one figure per gene group, one panel per knock-out.
    scale: shared     -> one colour scale for all knock-outs (colours comparable across panels)
    scale: per_panel  -> each panel has its own scale (use for groups whose size differs a lot, e.g. globin positive controls)
Bar charts (config `readouts`): predicted change of a gene (or the mean of a gene list) per stage and knock-out, against the range of the random-TF knock-outs.
Tables: observed values, random-TF values, and a summary with the percentage of random TFs whose change is at least as large.
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml
from matplotlib.patches import Rectangle

ap = argparse.ArgumentParser()
ap.add_argument("--config", required=True)
ap.add_argument("--out-dir", required=True)
a = ap.parse_args()

cfg = yaml.safe_load(open(a.config))
out = Path(a.out_dir)
(fig_dir, tab_dir) = out / "figures", out / "tables"
fig_dir.mkdir(parents=True, exist_ok=True); tab_dir.mkdir(parents=True, exist_ok=True)

stages = cfg["inputs"]["stages"]
kos = list(cfg["knockouts"])
mean_delta = {ko: pd.read_csv(out / "ko" / f"{ko}.csv", index_col=0)[stages] for ko in kos}
rand_tfs = list(cfg["random_control"]["tfs"])
rand_delta = {tf: pd.read_csv(out / "random" / f"{tf}.csv", index_col=0)[stages] for tf in rand_tfs}
modelled = set(mean_delta[kos[0]].index)


def savefig(name, **kw):
    plt.savefig(fig_dir / f"{name}.png", dpi=300, **kw); plt.savefig(fig_dir / f"{name}.pdf", **kw); plt.close()


def heat(ax, m, vmax, title, annotate):
    im = ax.imshow(m.values, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
    ax.set_xticks(range(len(stages))); ax.set_xticklabels(stages, rotation=45, ha="right")
    ax.set_yticks(range(len(m))); ax.set_yticklabels(m.index); ax.set_title(title)
    if annotate:
        for r in range(m.shape[0]):
            for c in range(m.shape[1]):
                v = m.values[r, c]
                if abs(v) >= 0.005:
                    ax.text(c, r, f"{v:.2f}", ha="center", va="center", fontsize=6, color="black")
    return im


# ---------------- heatmaps ----------------
for h in cfg["heatmaps"]:
    genes = [g for g in h["genes"] if g in modelled]
    missing = [g for g in h["genes"] if g not in modelled]
    if missing:
        print(f"[{h['name']}] not in the modelled gene set, skipped: {missing}")
    shared = h.get("scale", "shared") == "shared"
    vmax_all = max(np.nanmax(np.abs(mean_delta[k].loc[genes].values)) for k in kos) or 1e-3
    fig, ax = plt.subplots(1, len(kos), figsize=(4.6 * len(kos), 0.34 * len(genes) + 2.2), sharey=True, squeeze=False)
    for a_, ko in zip(ax[0], kos):
        m = mean_delta[ko].loc[genes]
        vmax = vmax_all if shared else (np.nanmax(np.abs(m.values)) or 1e-3)
        im = heat(a_, m, vmax, f"{ko} KO", h.get("annotate", shared))
        if not shared:
            plt.colorbar(im, ax=a_, fraction=0.04)
    if shared:
        fig.colorbar(im, ax=list(ax[0]), fraction=0.02, label="predicted change (ln[1 + count])")
    note = f"one shared colour scale (±{vmax_all:.2f}) across knock-outs" if shared else "colour scale differs per panel"
    fig.suptitle(f"{h.get('title', h['name'])}; {note}", fontsize=10)
    if shared:
        savefig(f"heatmap_{h['name']}", bbox_inches="tight")
    else:
        plt.tight_layout(); savefig(f"heatmap_{h['name']}")

# ---------------- random-TF bar charts ----------------
for name, gene_list in cfg["readouts"].items():
    genes = [g for g in gene_list if g in modelled]
    if not genes:
        print(f"[{name}] no gene of the read-out is modelled, skipped"); continue
    obs = pd.DataFrame({ko: mean_delta[ko].loc[genes].mean(axis=0) for ko in kos}).reindex(stages)
    null = pd.DataFrame({tf: rand_delta[tf].loc[genes].mean(axis=0) for tf in rand_tfs}).reindex(stages)
    summ = pd.DataFrame({"null_min": null.min(axis=1), "null_max": null.max(axis=1)})
    for ko in kos:
        summ[ko] = obs[ko]
        summ[f"{ko}_pct_null_as_large"] = (null.abs().ge(obs[ko].abs(), axis=0).mean(axis=1) * 100).round(0)
    obs.to_csv(tab_dir / f"observed_{name}.csv"); null.to_csv(tab_dir / f"null_{name}.csv"); summ.round(4).to_csv(tab_dir / f"summary_{name}.csv")

    fig, ax = plt.subplots(figsize=(8, 4.2)); w = 0.8 / len(kos); x = np.arange(len(stages)); rj = np.random.RandomState(0)
    for xi, stg in zip(x, stages):
        lo, hi = null.loc[stg].min(), null.loc[stg].max()
        ax.add_patch(Rectangle((xi - 0.42, lo), 0.84, max(hi - lo, 1e-4), facecolor="#dddddd", edgecolor="none", zorder=0))
        ax.scatter(xi + rj.uniform(-0.38, 0.38, null.shape[1]), null.loc[stg].values, s=14, color="#888888", zorder=1)
    for i, ko in enumerate(kos):
        ax.bar(x + (i - (len(kos) - 1) / 2) * w, obs[ko].values, width=w, label=f"{ko} KO", zorder=3)
    ax.scatter([], [], s=14, color="#888888", label=f"random TF KO (n={null.shape[1]}; grey box = range)")
    ax.axhline(0, c="k", lw=0.6); ax.set_xticks(x); ax.set_xticklabels(stages, rotation=30, ha="right")
    ylabel = genes[0] if len(genes) == 1 else f"{name} (mean of {len(genes)} genes)"
    ax.set_ylabel(f"predicted mean change in {ylabel} (ln[1 + count])"); ax.legend(frameon=False, fontsize=8, loc="best")
    plt.tight_layout(); savefig(f"bar_{name}")
    print(f"[{name}] genes used: {genes}")
print("figures:", fig_dir, "| tables:", tab_dir)
