# Phase 2, milestone 6c: evaluate FinnGen R13 depression (F5_DEPRESSIO) as an MR exposure under the SAME
# instrument rule as the other exposures (at least 10 independent genome-wide-significant instruments).
# Reason: the PGC depression source gave only 2 independent loci and failed the rule.
# Only exposure data are used here, never fibromyalgia results.
# Pairing if accepted: GCST90838609 (European, leave-FinnGen-out), which shares no participants with FinnGen.
#
# Two stages. Set STAGE before sourcing:
#   STAGE <- "prepare"; source("phase2_pleiotropy/R/06c_finngen_depression.R")   # lists candidates, prints the PLINK command
#   (run the printed PLINK command in WSL)
#   STAGE <- "collect"; source("phase2_pleiotropy/R/06c_finngen_depression.R")   # collects instruments, applies the rule

if (!exists("STAGE") || !STAGE %in% c("prepare", "collect")) stop('Set STAGE <- "prepare" or STAGE <- "collect" first.')
source("phase2_pleiotropy/R/helpers.R")

fg_file   <- "phase2_pleiotropy/data/finngen/finngen_R13_F5_DEPRESSIO.gz"
clump_dir <- "phase2_pleiotropy/data/clump"
res_dir   <- "phase2_pleiotropy/results"
dir.create(clump_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
cand_f <- file.path(clump_dir, "FGD_candidates.csv")

if (STAGE == "prepare") {
  if (!file.exists(fg_file)) stop("Missing ", fg_file)
  cand <- read_candidates(
    fg_file,
    cols = c(SNP = "rsids", A1 = "alt", A2 = "ref", BETA = "beta", SE = "sebeta", P = "pval", FRQ = "af_alt"),
    n_value = round(neff_cc(61203, 432672)), first_rsid = TRUE)
  fwrite(cand[, .(SNP, P)], file.path(clump_dir, "FGD_for_clump.txt"), sep = "\t")
  fwrite(cand, cand_f)
  message(sprintf("FinnGen depression: %s candidate SNPs (P < 5e-8, single-base)", format(nrow(cand), big.mark = ",")))
  wsl <- function(p) { q <- gsub("\\\\", "/", normalizePath(p)); paste0("/mnt/", tolower(substr(q, 1, 1)), substring(q, 3)) }
  cat("\nNext, run this in WSL (one line):\n\n")
  cat(sprintf(paste0("cd %s && plink1.9 --bfile ~/ref_eur_rs/g1000_eur --clump FGD_for_clump.txt --clump-p1 5e-8 ",
                     "--clump-p2 5e-8 --clump-r2 0.001 --clump-kb 10000 --clump-snp-field SNP --clump-field P ",
                     "--memory 6000 --out FGD\n\n"), wsl(clump_dir)))
}

if (STAGE == "collect") {
  clumped <- file.path(clump_dir, "FGD.clumped")
  if (!file.exists(clumped)) stop("Missing ", clumped, " (run the PLINK command from the prepare stage first)")
  out <- collect_instruments(clumped, fread(cand_f))
  fwrite(out$instruments, file.path(clump_dir, "instruments_FGD.csv"))
  tab <- data.frame(exposure = "FGD (FinnGen depression)", candidates = out$counts[["candidates"]],
                    clumped_loci = out$counts[["clumped_loci"]], strong_F = out$counts[["strong_F"]],
                    meets_min_10 = out$counts[["strong_F"]] >= 10)
  write.csv(tab, file.path(res_dir, "instrument_counts_finngen_depression.csv"), row.names = FALSE)
  print(tab)
  cat("\nAcceptance criterion (plan): at least 10 independent genome-wide-significant instruments with F >= 10.\n")
}
