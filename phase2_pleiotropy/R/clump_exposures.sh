#!/bin/bash
# LD-clump the candidate SNPs of each exposure with PLINK (run in WSL).
# Usage: bash clump_exposures.sh /path/to/reference_prefix /path/to/phase2_pleiotropy/data/clump
#   reference_prefix: the PLINK fileset WITHOUT extension, e.g. ~/ref_eur/g1000_eur (needs .bed, .bim, .fam with rsIDs)
# Parameters follow the analysis plan: r2 < 0.001, 10,000 kb window, P < 5e-8.
set -euo pipefail
REF="$1"; DIR="$2"
for f in "$REF.bed" "$REF.bim" "$REF.fam"; do [ -f "$f" ] || { echo "Missing $f" >&2; exit 1; }; done
for code in MCP INS MDD; do
  inp="$DIR/${code}_for_clump.txt"
  [ -f "$inp" ] || { echo "Missing $inp (run 05_instruments_prepare.R first)" >&2; exit 1; }
  echo "== $code: $(($(wc -l < "$inp") - 1)) candidate SNPs"
  plink1.9 --bfile "$REF" --clump "$inp" --clump-p1 5e-8 --clump-p2 5e-8 --clump-r2 0.001 --clump-kb 10000 \
           --clump-snp-field SNP --clump-field P --memory 6000 --out "$DIR/$code" > "$DIR/${code}_plink.log" 2>&1 || {
    echo "PLINK failed for $code; see $DIR/${code}_plink.log" >&2; exit 1; }
  if [ -f "$DIR/$code.clumped" ]; then
    echo "   clumped loci: $(($(wc -l < "$DIR/$code.clumped") - 1 - $(grep -c '^$' "$DIR/$code.clumped" || true)))"
  else
    echo "   no clumped output (no candidate SNP found in the reference panel?)"; tail -3 "$DIR/${code}_plink.log"
  fi
done
