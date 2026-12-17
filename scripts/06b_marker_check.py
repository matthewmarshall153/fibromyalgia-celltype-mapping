"""Sanity check of the specificity matrix: where do well known marker genes rank, and how
many subclusters are too small to trust?

Run from the repo root:  python scripts/06b_marker_check.py
"""
import pandas as pd


# Marker genes and the supercluster each is expected to be most specific to
# Used only as a sanity check that the specificity scores behave sensibly, not a validation of the atlas
# Sources (cell type assignments are from mouse datasets, except the atlas taxonomy):
#   Astrocyte, oligodendrocyte: Zhang et al. 2014, J Neurosci 34(36):11929-11947
#   Medium spiny neuron:        Gokce et al. 2016, Cell Rep 16(4):1126-1137; Saunders et al. 2018, Cell 174(4):1015-1030
#   Dentate gyrus (PROX1):      Lavado & Oliver 2007, Dev Dyn 236(2):518-524
#   Microglia (CSF1R):          Hume et al. 2019, J Leukoc Biol (CSF1R deficiencies review)
#   Supercluster definitions:   Siletti et al. 2023, Science 382(6667):eadd7046
# Caveats: DRD2 marks indirect pathway MSNs only (PPP1R1B is the pan-MSN marker);
# PROX1 is also expressed outside the dentate gyrus.

MARKERS = {
    "PROX1": "Hippocampal dentate gyrus",
    "AQP4": "Astrocyte",
    "GFAP": "Astrocyte",
    "MOBP": "Oligodendrocyte",
    "MBP": "Oligodendrocyte",
    "PLP1": "Oligodendrocyte",
    "PPP1R1B": "Medium spiny neuron",
    "DRD2": "Medium spiny neuron",
    "CSF1R": "Microglia",
}

spec = pd.read_parquet("data/atlas/specificity_supercluster.parquet")
ct = pd.read_csv("data/atlas/celltypes_supercluster.csv").set_index("label")
spec.columns = ct.loc[spec.columns, "name"].to_numpy()
genes = pd.read_csv("data/atlas/metadata/gene.csv")
sym2id = genes.drop_duplicates("gene_symbol").set_index("gene_symbol")["gene_identifier"]

print(f"{'gene':9s} {'expected':27s} {'rank':>4s}  top 3 superclusters (specificity)")
for g, expected in MARKERS.items():
    gid = sym2id.get(g)
    if gid is None or gid not in spec.index:
        print(f"{g:9s} not in the protein-coding gene table")
        continue
    row = spec.loc[gid].sort_values(ascending=False)
    rank = list(row.index).index(expected) + 1 if expected in row.index else None
    top3 = ", ".join(f"{n} ({v:.2f})" for n, v in row.head(3).items())
    print(f"{g:9s} {expected:27s} {str(rank):>4s}  {top3}")

sub = pd.read_csv("data/atlas/celltypes_subcluster.csv")
print(f"\nSubclusters: {len(sub):,}")
for t in (20, 50, 100, 200, 500):
    print(f"  with fewer than {t:>3d} cells: {int((sub['n_cells'] < t).sum()):,}")