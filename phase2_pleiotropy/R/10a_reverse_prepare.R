# reverse MR (fibromyalgia -> each exposure), step 1 of 2.
# Instruments come from the fibromyalgia file that shares no participants with the exposure GWAS:
#   GCST90838615 (leave-UK-Biobank-out) for BMI, multisite chronic pain, insomnia
#   GCST90838609 (leave-FinnGen-out)    for FinnGen depression
# Same instrument rule as the forward analysis (P < 5e-8, F >= 10, LD clumping r2 < 0.001, 10,000 kb).
# Secondary analysis: reported with the number of instruments, no decision rule is applied (ANALYSIS_PLAN.md).

source("phase2_pleiotropy/R/helpers.R")
fibro_dir <- "phase2_pleiotropy/data/fibro"
clump_dir <- "phase2_pleiotropy/data/clump"
dir.create(clump_dir, recursive = TRUE, showWarnings = FALSE)

fm <- list(FMUKBO = "GCST90838615", FMFGO = "GCST90838609")
wsl <- function(p) { q <- gsub("\\\\", "/", normalizePath(p)); paste0("/mnt/", tolower(substr(q, 1, 1)), substring(q, 3)) }
cat_cmds <- character()
for (tag in names(fm)) {
  f <- file.path(fibro_dir, paste0(fm[[tag]], ".tsv"))
  if (!file.exists(f)) stop("Missing ", f)
  message("Reading ", fm[[tag]], " ...")
  cand <- read_candidates(f, cols = c(SNP = "rsid", A1 = "effect_allele", A2 = "other_allele", BETA = "beta",
                                      SE = "standard_error", P = "p_value", FRQ = "effect_allele_frequency", N = "n_eff"))
  fwrite(cand[, .(SNP, P)], file.path(clump_dir, paste0(tag, "_for_clump.txt")), sep = "\t")
  fwrite(cand, file.path(clump_dir, paste0(tag, "_candidates.csv")))
  message(sprintf("  %s: %s candidate SNPs (P < 5e-8, single-base)", tag, format(nrow(cand), big.mark = ",")))
  cat_cmds <- c(cat_cmds, sprintf(paste0("plink1.9 --bfile ~/ref_eur_rs/g1000_eur --clump %s_for_clump.txt --clump-p1 5e-8 ",
                "--clump-p2 5e-8 --clump-r2 0.001 --clump-kb 10000 --clump-snp-field SNP --clump-field P --memory 6000 --out %s"), tag, tag))
}
cat("\nNext, run these two lines in WSL, one after the other:\n\n")
cat(sprintf("cd %s\n", wsl(clump_dir)))
cat(paste0(cat_cmds, collapse = "\n"), "\n\n")
