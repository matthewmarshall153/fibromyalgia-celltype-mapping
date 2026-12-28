"""One-figure summary of the robustness checks: which cell types stay significant under each.

Run from the repo root:  python scripts/13_figure_robustness.py
Reads  results/enrichment_results*.csv, results/donor_0.*/..., results/magma/enrich_sets_*_top{5,20}.gsa.out
Writes results/figures/robustness_heatmap.png   (no new analysis)
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def table(path, method):
    d = pd.read_csv(path)
    return d[d["method"] == method].set_index(["level", "variable"])


def fraction(tag):
    frames = []
    for level in ["supercluster", "cluster"]:
        d = pd.read_csv(f"results/magma/enrich_sets_{level}_{tag}.gsa.out", sep=r"\s+", comment="#")
        if "FULL_NAME" in d.columns:
            d["VARIABLE"] = d["FULL_NAME"]
        frames.append(pd.DataFrame({"level": level, "variable": d["VARIABLE"], "p": d["P"], "n_tests": len(d)}))
    return pd.concat(frames).set_index(["level", "variable"])


cond = pd.read_csv("results/enrichment_results_conditional.csv").set_index(["level", "variable"])
cond = cond.rename(columns={"p_conditional": "p"})
base = table("results/enrichment_results.csv", "covar")

continuous = {
    "Default": base,
    "chr3 locus\nremoved": table("results/enrichment_results_noChr3.csv", "covar"),
    "Donor\n\u2264 0.5": table("results/donor_0.5/enrichment_results_donor_balanced.csv", "covar"),
    "Donor\n\u2264 0.6": table("results/enrichment_results_donor_balanced.csv", "covar"),
    "Donor\n\u2264 0.8": table("results/donor_0.8/enrichment_results_donor_balanced.csv", "covar"),
    "Pan-neuronal\nconditioned": cond,
}
gene_set = {
    "Top 5%": fraction("top5"),
    "Top 10%\n(default)": table("results/enrichment_results.csv", "sets"),
    "Top 20%": fraction("top20"),
}

# rows: every cell type significant by default, plus two named in the text for comparison
sig = base[base["significant_bonferroni"]].sort_values("p")
rows = [k for k in sig.index if k[0] == "supercluster"]
rows += [k for k in base.loc["supercluster"].index.map(lambda v: ("supercluster", v))
         if k[1].startswith("Deep_layer_intratelencephalic") or k[1] == "Hippocampal_dentate_gyrus"]
rows += [k for k in sig.index if k[0] == "cluster"]


def label(key):
    r = base.loc[key]
    if key[0] == "supercluster":
        return r["name"]
    return f"{r['name']} ({r['supercluster_name']}, {int(r['n_cells']):,} cells)"


fig, axes = plt.subplots(1, 2, figsize=(12.5, 6), sharey=True, gridspec_kw={"width_ratios": [6, 3], "wspace": 0.04})
cmap = plt.get_cmap("Blues")
n_super = sum(k[0] == "supercluster" for k in rows)
for ax, checks, title in [(axes[0], continuous, "Continuous specificity"), (axes[1], gene_set, "Gene set: fraction of genes")]:
    for j, (name, t) in enumerate(checks.items()):
        for i, key in enumerate(rows):
            if key not in t.index:          # removed by the donor filter
                ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fc="#eeeeee", ec="white", lw=2))
                ax.text(j, i, "removed", ha="center", va="center", fontsize=7, color="#6b7280")
                continue
            r = t.loc[key]
            p, passed = r["p"], r["p"] < 0.05 / r["n_tests"]
            shade = min(-np.log10(p) / 6, 1)
            ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fc=cmap(shade * .9), ec="white", lw=2))
            ax.text(j, i, f"{p:.1g}" + (" *" if passed else ""), ha="center", va="center", fontsize=8,
                    fontweight="bold" if passed else "normal", color="white" if shade > .55 else "#1f2328")
    ax.set_xlim(-.5, len(checks) - .5)
    ax.set_xticks(range(len(checks)), list(checks), fontsize=8.5)
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    ax.set_title(title, fontsize=10, pad=8)
    ax.axhline(n_super - .5, color="#1f2328", lw=1)
    for s in ax.spines.values():
        s.set_visible(False)
axes[0].set_yticks(range(len(rows)), [label(k) for k in rows], fontsize=8.5)
axes[0].set_ylim(len(rows) - .5, -.5)
fig.suptitle("Which cell type results survive the robustness checks?", fontweight="bold", y=1.02)
fig.text(0.5, 0.04, "Cells show the MAGMA P value; * = passes Bonferroni within its level. Darker = smaller P. "
         "Superclusters above the line, clusters below.", ha="center", fontsize=8.5, color="#4b5563")
fig.savefig("results/figures/robustness_heatmap.png", dpi=200, bbox_inches="tight")
print("Wrote results/figures/robustness_heatmap.png")
