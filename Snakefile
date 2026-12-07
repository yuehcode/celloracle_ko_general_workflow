"""CellOracle in silico knock-out workflow (KO simulation, random-TF control and figures).

Starts from an RNA object (h5ad) and a base GRN (parquet); see README.md. Run from the project root:

    snakemake -s celloracle_ko_general_workflow/Snakefile --configfile celloracle_ko_general_workflow/config/config_example.yaml --cores 4

Steps: fit_grn (slow, skipped when `reuse_oracle` is set) -> simulate_ko (one job per knock-out) -> random_tf (one job per random TF) -> plot.
"""
from pathlib import Path

PY = config.get("python", "python")                     # python of the `celloracle` env; set it with --config python=...
SCRIPTS = Path(workflow.basedir) / "workflow" / "scripts"
OUT = f"results/celloracle_ko/{config['run_name']}"
KOS = config["knockouts"]                               # name -> list of genes set to 0
RANDOM_TFS = config["random_control"]["tfs"]
REUSE = config.get("reuse_oracle")
ORACLE = REUSE if REUSE else f"{OUT}/oracle.celloracle.oracle"      # CellOracle requires these file endings
STAGES = ",".join(config["inputs"]["stages"])
NPROP = config.get("simulation", {}).get("n_propagation", 3)
FIGS = ([f"{OUT}/figures/heatmap_{h['name']}.{ext}" for h in config["heatmaps"] for ext in ("png", "pdf")] +
        [f"{OUT}/figures/bar_{n}.{ext}" for n in config["readouts"] for ext in ("png", "pdf")] +
        [f"{OUT}/tables/summary_{n}.csv" for n in config["readouts"]])


rule all:
    input: FIGS


if not REUSE:
    rule fit_grn:
        input:
            rna=config["inputs"]["rna"],
            grn=config["inputs"]["base_grn"],
        output:
            oracle=f"{OUT}/oracle.celloracle.oracle",
            links=f"{OUT}/links.celloracle.links",
        params:
            cluster=config["inputs"].get("cluster_column", "cell_type"),
            emb=config["inputs"].get("embedding", "X_umap"),
            alpha=config["grn"]["alpha"],
            p=config["grn"]["p"],
            top_n=config["grn"].get("top_n", "none") or "none",
            kfrac=config["grn"].get("knn_k_fraction", 0.025),
            seed=config["grn"].get("seed", 0),
        threads: 4
        resources: mem_mb=8000
        log: f"{OUT}/logs/fit_grn.log"
        shell:
            "{PY} {SCRIPTS}/fit_grn.py --rna {input.rna} --base-grn {input.grn} --cluster-column '{params.cluster}' "
            "--embedding {params.emb} --alpha {params.alpha} --p {params.p} --top-n {params.top_n} --k-fraction {params.kfrac} "
            "--n-jobs {threads} --seed {params.seed} --out-oracle {output.oracle} --out-links {output.links} > {log} 2>&1"


rule simulate_ko:
    input: ORACLE
    output: f"{OUT}/ko/{{ko}}.csv"
    params: genes=lambda wc: ",".join(KOS[wc.ko])
    resources: mem_mb=4000
    log: f"{OUT}/logs/ko_{{ko}}.log"
    shell:
        "{PY} {SCRIPTS}/simulate_ko.py --oracle {input} --genes '{params.genes}' --stages '{STAGES}' "
        "--n-propagation {NPROP} --out {output} > {log} 2>&1"


rule random_tf:
    input: ORACLE
    output: f"{OUT}/random/{{tf}}.csv"
    wildcard_constraints: tf="[^/]+"
    resources: mem_mb=4000
    log: f"{OUT}/logs/random_{{tf}}.log"
    shell:
        "{PY} {SCRIPTS}/simulate_ko.py --oracle {input} --genes '{wildcards.tf}' --stages '{STAGES}' "
        "--n-propagation {NPROP} --out {output} > {log} 2>&1"


rule plot:
    input:
        ko=expand(f"{OUT}/ko/{{ko}}.csv", ko=list(KOS)),
        rnd=expand(f"{OUT}/random/{{tf}}.csv", tf=RANDOM_TFS),
    output: FIGS
    params: cfg=workflow.configfiles[0]
    log: f"{OUT}/logs/plot.log"
    shell:
        "{PY} {SCRIPTS}/plot_figures.py --config {params.cfg} --out-dir {OUT} > {log} 2>&1"
