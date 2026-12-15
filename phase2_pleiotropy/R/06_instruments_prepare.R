# Phase 2, milestone 6a: list the genome-wide-significant candidate SNPs of each LD-clumped exposure.
# Run from the project root. Writes, per exposure, a SNP/P file for PLINK and the full candidate table.
# Then run clump_exposures.sh in WSL (milestone 6b) and 06b_instruments_collect.R (milestone 6c).
#
# Exposures here are those whose instruments are chosen by LD clumping: multisite chronic pain, insomnia, depression.
# (BMI uses the published independent SNP list; see 04_mr_bmi.R.)
# Column mappings were read from each file's header / README; see 03 and 05 for the sources.

source("phase2_pleiotropy/R/helpers.R")

exp_dir   <- "phase2_pleiotropy/data/exposures"
clump_dir <- "phase2_pleiotropy/data/clump"
dir.create(clump_dir, recursive = TRUE, showWarnings = FALSE)

mdd_file <- list.files(exp_dir, pattern = "^daner_pgc_mdd_meta_w2_no23andMe_rmUKBB", full.names = TRUE)[1]
mdd_frq  <- grep("^FRQ_U_", names(fread(mdd_file, nrows = 0)), value = TRUE)[1]

exposures <- list(
  MCP = list(
    file = file.path(exp_dir, "chronic_pain-bgen.stats.gz"),
    cols = c(SNP = "SNP", A1 = "ALLELE1", A2 = "ALLELE0", BETA = "BETA", SE = "SE",
             P = "P_BOLT_LMM_INF", FRQ = "A1FREQ"),
    args = list(n_value = 387649)),
  INS = list(
    file = file.path(exp_dir, "insomnia_ukb2b_EUR_sumstats_20190311_with_chrX_mac_100.txt.gz"),
    # Only a minor allele frequency is given, so the effect-allele frequency is unknown and palindromic SNPs are dropped
    cols = c(SNP = "RSID_UKB", A1 = "A1", A2 = "A2", BETA = "OR", SE = "SE", P = "P", INFO = "INFO_UKB"),
    args = list(beta_transform = log, n_value = round(neff_cc(109548, 277440)), drop_palindromic = TRUE)),
  MDD = list(
    file = mdd_file,
    cols = c(SNP = "SNP", A1 = "A1", A2 = "A2", BETA = "OR", SE = "SE", P = "P", FRQ = mdd_frq,
             INFO = "INFO", N = "Neff_half"),
    args = list(beta_transform = log, n_scale = 2))
)

summary_rows <- list()
for (code in names(exposures)) {
  e <- exposures[[code]]
  if (is.na(e$file) || !file.exists(e$file)) stop("Missing file for ", code, ": ", e$file)
  message("Reading ", code, " ...")
  cand <- do.call(read_candidates, c(list(e$file, e$cols), e$args))
  fwrite(cand[, .(SNP, P)], file.path(clump_dir, paste0(code, "_for_clump.txt")), sep = "\t")
  fwrite(cand, file.path(clump_dir, paste0(code, "_candidates.csv")))
  summary_rows[[code]] <- data.frame(exposure = code, candidates = nrow(cand))
  message(sprintf("  %s: %s candidate SNPs (P < 5e-8, INFO >= 0.9, single-base%s)", code,
                  format(nrow(cand), big.mark = ","), if (code == "INS") ", palindromic dropped" else ""))
}
print(do.call(rbind, summary_rows))
