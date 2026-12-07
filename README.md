# celloracle_ko_general_workflow: in silico knock-out, random-TF control and figures (Snakemake)

Takes a prepared RNA object and a base GRN, fits the stage-specific CellOracle GRNs (or reuses a saved Oracle), simulates knock-outs of any TFs,
runs a random-TF control, and draws the heatmaps and bar charts. Everything (data, TFs, gene groups, number of random TFs) is set in one YAML file.

Scope: **from the RNA object and base GRN onwards.**

## Inputs

| Input | What it must contain |
|---|---|
| RNA object (`.h5ad`) | raw counts in `layers['raw_count']`; a boolean `var['keep_for_GRN']` marking the genes to model (for example highly variable genes plus genes of interest); a cluster / stage column in `obs` (`cluster_column`); a 2-D embedding in `obsm` (`embedding`, e.g. `X_umap`) |
| Base GRN (`.parquet`) | CellOracle base GRN: one row per peak / gene, one column per TF (1 = motif present) |

Ways to get a base GRN:
- from your own scATAC-seq data: peak-to-gene links (e.g. Cicero co-accessibility) and a motif scan, as in the CellOracle tutorials;
- without ATAC data: a promoter base GRN shipped with CellOracle, e.g. `celloracle.data.load_human_promoter_base_GRN()` or `load_mouse_promoter_base_GRN()`.

Large inputs are not part of this repository; put them under `data/` in the project root (paths are set in the config).

## Environments

Two conda environments (exported on macOS, Apple silicon):

    conda env create -f celloracle_ko_general_workflow/envs/snakemake.yaml
    conda env create -f celloracle_ko_general_workflow/envs/celloracle.yaml

`snakemake` runs the workflow; `celloracle` runs the steps (its python is passed with `--config python=...`).
On other systems some pinned versions may not exist; loosen them if `conda env create` fails.

## Quick start

Run from the project root (the folder that contains this workflow folder and `data/`):

```bash
snakemake -s celloracle_ko_general_workflow/Snakefile --configfile celloracle_ko_general_workflow/config/config_example.yaml \
  --config python=/path/to/envs/celloracle/bin/python --cores 4 --resources mem_mb=12000
```

`snakemake` is installed in its own conda env; the steps themselves run with the python of the `celloracle` env. Its path differs between
computers, so it is not stored in the config: pass it with `--config python=...` (find it with `conda activate celloracle`, then `which python`).
Add `-n` for a dry run (shows what would be done).

Outputs go to `results/celloracle_ko/<run_name>/`:

| Path | Content |
|---|---|
| `ko/<KO>.csv` | mean predicted change (ln[1 + count]) for every modelled gene and stage, one file per knock-out |
| `random/<TF>.csv` | same for each random-TF knock-out |
| `figures/heatmap_<name>.png/.pdf` | one heatmap figure per gene group (one panel per knock-out) |
| `figures/bar_<name>.png/.pdf` | read-out per knock-out with the random-TF range (grey box = min to max, dots = each random TF) |
| `tables/summary_<name>.csv` | observed change, random min / max, and % of random TFs whose change is at least as large |
| `oracle.celloracle.oracle`, `links.celloracle.links` | fitted model (only when the GRN is fitted by the workflow) |
| `logs/` | one log per job |

## Steps (rules)

| Rule | What it does | Time (on a laptop) |
|---|---|---|
| `fit_grn` | raw counts -> Oracle -> PCA -> KNN imputation -> per-stage links (ridge) -> filter -> simulation model. Skipped if `reuse_oracle` is set | about 47 min for ~11,000 cells and ~3,000 genes (most of it fitting the links) |
| `simulate_ko` | one job per knock-out in `knockouts` (several genes = combined knock-out) | about 20 s each |
| `random_tf` | one job per TF in `random_control: tfs` | about 20 s each |
| `plot` | heatmaps, bar charts, tables | seconds |

Jobs run in parallel up to `--cores`; each simulation job needs about 4 GB of memory (set `--resources mem_mb=` to what your machine has).
A run with 3 knock-outs + 12 random TFs + plots, reusing a fitted Oracle, takes about 3 minutes.

## Config

`config/config_example.yaml` is a filled-in example (knock-outs of RUNX1, FLI1 and both together, read-out ITGA2B). The genes are only there
to show how the file is filled in.

| Key | Meaning |
|---|---|
| `run_name` | output folder name |
| `python` | python of the `celloracle` env; usually given on the command line (`--config python=...`) rather than in the file |
| `inputs` | RNA h5ad (needs `layers['raw_count']` and `var['keep_for_GRN']`), base GRN parquet, cluster column, embedding, stage order |
| `grn` | ridge `alpha`, link p-value, `top_n` (`none` = relaxed filter: all links with p <= `p`), KNN `k` fraction, `seed` |
| `reuse_oracle` | path of an already fitted, saved Oracle: skips `fit_grn`. Remove the line to fit from scratch |
| `simulation.n_propagation` | propagation steps of the simulation (3) |
| `knockouts` | `name: [genes set to 0]` |
| `random_control.tfs` | fixed list of random TFs (so every run uses the same ones); make one with `workflow/scripts/pick_random_tfs.py` |
| `readouts` | `name: [genes]`; one bar chart each, several genes are averaged |
| `heatmaps` | list of gene groups chosen before looking at the results; `scale: shared` (one colour scale for all knock-outs, values printed) or `per_panel` |

Genes that are not in the modelled gene set are skipped and listed in `logs/plot.log`.

To run another question, copy the config, change `run_name`, `knockouts`, `readouts` and `heatmaps`, and run the same command.
Random TFs: `python workflow/scripts/pick_random_tfs.py --links <links file> --exclude <KO TFs and read-out genes> --n 12 --seed 1`
(with the celloracle env python) prints a `tfs:` line to paste into the config.

## Reproducibility and caveats

- Simulations from a saved Oracle are deterministic: the same Oracle gives the same numbers.
- **The GRN fit is not fully reproducible**: CellOracle's bagging step has no seed argument (`seed` only sets numpy / random on a best-effort basis).
  Two fits of the same data give slightly different numbers (individual genes by up to a few hundredths).
  Fit once and **reuse that Oracle** (`reuse_oracle`), and keep the Oracle file with the results.
- Random-TF control: with 12 TFs the percentages have a resolution of 8%, and the range depends on which TFs are in the list; list the TFs used.
- mRNA-level simulation on a fitted network: predictions are hypotheses, not evidence of causal regulation.
- Snakemake writes its bookkeeping to `.snakemake/` in the project root (safe to delete).
- The slow part of `fit_grn` is `get_links`; a possible speed-up (not tested) is to limit BLAS threads per worker (for example `OMP_NUM_THREADS=1`).

## Layout

```
celloracle_ko_general_workflow/
  Snakefile
  LICENSE
  config/            config_example.yaml
  envs/              snakemake.yaml, celloracle.yaml
  workflow/scripts/  common.py, fit_grn.py, simulate_ko.py, plot_figures.py, pick_random_tfs.py
```
