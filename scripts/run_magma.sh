#!/usr/bin/env bash
# Run the MAGMA steps of the analysis. Reconstructed from the shell history of the original run;
# the commands, options and file names are the ones that produced results/magma/*.
#
# MAGMA's license forbids redistributing its binary: download v1.10 from the MAGMA site and put it at tools/magma/magma.
#
# Run from anywhere:  bash scripts/run_magma.sh [step]
# Steps, in the order the analysis used them (default: all):
#   annotate   map SNPs to genes (35 kb upstream, 10 kb downstream)
#   gene       gene-level association, one chromosome at a time, then merge
#   rank       ranked gene table (used by the chr3 exclusion and for sanity checks)
#   enrich     cell type enrichment: top-10% gene sets and continuous specificity (gene property)
#   chr3       the same, excluding genes in the chr3:49-51 Mb locus  (tag _noChr3)
#   topfrac    gene sets built from the top 5% and top 20% (tags _top5, _top20)
#   cond       continuous specificity conditioned on pan-neuronal expression  (tag _cond)
#
# The Python scripts that create the inputs must have been run first:
#   05_prepare_magma_input.py  (GWAS files), 07_make_magma_celltype_inputs.py (cell type files),
#   11_add_pan_neuronal_covariate.py (for the cond step), and 07 with --top-frac 0.05/0.20 for the topfrac step.

set -euo pipefail
cd "$(dirname "$0")/.."

MAGMA=tools/magma/magma
REF=data/reference/magma/EUR/EUR
GENELOC_ALL=data/reference/magma/homo_sapiens_grch38_release_115.tsv
GENELOC=data/reference/magma/genes_grch38.tsv
SNPLOC=data/gwas/magma_input.snploc
PVAL=data/gwas/magma_input.pval
OUT=results/magma
mkdir -p "$OUT" logs

[ -x "$MAGMA" ] || { echo "MAGMA not found or not executable at $MAGMA" >&2; exit 1; }
STEP=${1:-all}
want() { [ "$STEP" = all ] || [ "$STEP" = "$1" ]; }

if want annotate; then
  # keep standard chromosomes only (the gene location file also lists scaffolds)
  awk -F'\t' '$2 ~ /^([1-9]|1[0-9]|2[0-2]|X)$/' "$GENELOC_ALL" > "$GENELOC"
  # MAGMA's SNP location file must have no header: 05 writes it that way, older runs wrote a header
  if ! head -1 "$SNPLOC" | awk -F'\t' '$2 ~ /^[0-9]+$/ {ok=1} END{exit !ok}'; then
    tail -n +2 "$SNPLOC" > "$SNPLOC.txt"; SNPLOC="$SNPLOC.txt"
  fi
  $MAGMA --annotate window=35,10 --snp-loc "$SNPLOC" --gene-loc "$GENELOC" --out "$OUT/fibro"
fi

if want gene; then
  for c in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X; do
    $MAGMA --bfile "$REF" --gene-annot "$OUT/fibro.genes.annot" --pval "$PVAL" ncol=N \
           --batch "$c" chr --out "$OUT/fibro_batch" > "logs/magma_chr$c.log" 2>&1 || echo "chr $c FAILED"
  done
  $MAGMA --merge "$OUT/fibro_batch" --out "$OUT/fibro" > logs/magma_merge.log 2>&1
fi

if want rank; then
  # columns: rank, P, gene, chr, start, n_snps, symbol
  awk 'NR==FNR{sym[$1]=$6; next} FNR>1{print $NF, $1, $2, $3, $5, sym[$1]}' "$GENELOC" "$OUT/fibro.genes.out" \
    | sort -g | awk '{print NR, $0}' > "$OUT/fibro_genes_ranked.txt"
fi

G="$OUT/fibro.genes.raw"
enrich_sets()  { $MAGMA --gene-results "$G" --set-annot "$1" "${@:3}" --out "$2" > "logs/$(basename "$2").log" 2>&1; }
enrich_covar() { $MAGMA --gene-results "$G" --gene-covar "$1" --model "${@:3}" --out "$2" > "logs/$(basename "$2").log" 2>&1; }

if want enrich; then
  for lvl in supercluster cluster; do
    enrich_sets  data/atlas/magma/sets_$lvl.txt  "$OUT/enrich_sets_$lvl"
    enrich_covar data/atlas/magma/covar_$lvl.txt "$OUT/enrich_covar_$lvl" direction-covar=pos
  done
fi

if want chr3; then
  # genes with chr 3 and start between 49 and 51 Mb (61 genes in the original run)
  awk '$4==3 && $5>=49000000 && $5<=51000000 {print $3}' "$OUT/fibro_genes_ranked.txt" > "$OUT/exclude_chr3_locus.txt"
  for lvl in supercluster cluster; do
    enrich_sets  data/atlas/magma/sets_$lvl.txt  "$OUT/enrich_sets_${lvl}_noChr3"  --settings gene-exclude="$OUT/exclude_chr3_locus.txt"
    enrich_covar data/atlas/magma/covar_$lvl.txt "$OUT/enrich_covar_${lvl}_noChr3" direction-covar=pos --settings gene-exclude="$OUT/exclude_chr3_locus.txt"
  done
fi

if want topfrac; then
  for f in top5 top20; do for lvl in supercluster cluster; do
    enrich_sets data/atlas/magma_$f/sets_$lvl.txt "$OUT/enrich_sets_${lvl}_$f"
  done; done
fi

if want cond; then
  for lvl in supercluster cluster; do
    enrich_covar data/atlas/magma/covar_${lvl}_cond.txt "$OUT/enrich_covar_${lvl}_cond" direction-covar=pos condition-hide=pan_neuronal
  done
fi

echo "done: $STEP"
