# Phase 2, milestone 4a: Mendelian randomization, BMI -> fibromyalgia.
# Run from the project root, after the BMI files have been downloaded (see 03_genetic_correlations_ukb.R).
#
# Exposure:  BMI, Yengo et al. 2018 (GIANT + UK Biobank). Instruments = the published list of
#            conditionally independent genome-wide-significant SNPs from the same study (COJO),
#            so no LD reference is needed. Their effect sizes are taken from the main summary statistics.
#            This replaces the clumping step in the plan for this exposure (to be logged as a deviation).
# Outcome:   fibromyalgia, European, leave-UK-Biobank-out (GCST90838615), which removes the UK Biobank
#            participants that are part of the BMI GWAS.
# Decision rule: fixed in ANALYSIS_PLAN.md and coded in mr_decision() in helpers.R.
#
# NOTE: the TwoSampleMR calls below have not been run by the author of this script; report any error text.

source("phase2_pleiotropy/R/helpers.R")
suppressPackageStartupMessages({library(TwoSampleMR); library(ggplot2)})
set.seed(2026)                        # the weighted-mode estimator uses bootstrapping

K_EXPOSURES <- 4                      # exposures in Part 2 (BMI, multisite pain, insomnia, FinnGen depression); fixed in ANALYSIS_PLAN.md v1.0
exp_dir  <- "phase2_pleiotropy/data/exposures"
main_f   <- file.path(exp_dir, "Meta-analysis_Locke_et_al+UKBiobank_2018_UPDATED.txt.gz")
cojo_f   <- list.files(exp_dir, pattern = "COJO.*\\.gz$", full.names = TRUE)[1]
out_f    <- "phase2_pleiotropy/data/fibro/GCST90838615.tsv"
res_dir  <- "phase2_pleiotropy/results"
for (f in c(main_f, cojo_f, out_f)) if (is.na(f) || !file.exists(f)) stop("Missing file: ", f)

# ---- 1. instruments ------------------------------------------------------------------------------------
inst <- select_instruments(
  main_f, cojo_f,
  cols = c(SNP = "SNP", A1 = "Tested_Allele", A2 = "Other_Allele", BETA = "BETA", SE = "SE",
           P = "P", FRQ = "Freq_Tested_Allele_in_HRS", N = "N"))
print(inst$counts)
ex <- inst$instruments

# ---- 2. outcome for those SNPs ----------------------------------------------------------------------
out <- extract_outcome(
  out_f, ex$SNP,
  cols = c(SNP = "rsid", A1 = "effect_allele", A2 = "other_allele", BETA = "beta", SE = "standard_error",
           P = "p_value", FRQ = "effect_allele_frequency"))
message(sprintf("Instruments present in the fibromyalgia file: %d of %d", nrow(out), nrow(ex)))

# ---- 3. TwoSampleMR ------------------------------------------------------------------------------------
exp_dat <- format_data(as.data.frame(ex), type = "exposure", snp_col = "SNP", beta_col = "BETA", se_col = "SE",
                       effect_allele_col = "A1", other_allele_col = "A2", eaf_col = "FRQ",
                       pval_col = "P", samplesize_col = "N")
exp_dat$exposure <- "Body mass index"; exp_dat$id.exposure <- "BMI"
out_dat <- format_data(as.data.frame(out), type = "outcome", snp_col = "SNP", beta_col = "BETA", se_col = "SE",
                       effect_allele_col = "A1", other_allele_col = "A2", eaf_col = "FRQ", pval_col = "P")
out_dat$outcome <- "Fibromyalgia (leave-UKB-out)"; out_dat$id.outcome <- "FM"

dat <- harmonise_data(exp_dat, out_dat, action = 2)   # action 2: infer strand for palindromes from frequencies
message(sprintf("After harmonisation: %d SNPs kept, %d dropped (palindromic with ambiguous frequency or allele mismatch)",
                sum(dat$mr_keep), sum(!dat$mr_keep)))

methods <- c("mr_ivw", "mr_egger_regression", "mr_weighted_median", "mr_weighted_mode")
res   <- mr(dat, method_list = methods)
res   <- generate_odds_ratios(res)
het   <- mr_heterogeneity(dat)
plei  <- mr_pleiotropy_test(dat)
loo   <- mr_leaveoneout(dat)

dec <- mr_decision(res, egger_intercept_p = plei$pval, k = K_EXPOSURES)

write.csv(res,  file.path(res_dir, "mr_bmi_estimates.csv"), row.names = FALSE)
write.csv(het,  file.path(res_dir, "mr_bmi_heterogeneity.csv"), row.names = FALSE)
write.csv(plei, file.path(res_dir, "mr_bmi_egger_intercept.csv"), row.names = FALSE)
write.csv(loo,  file.path(res_dir, "mr_bmi_leave_one_out.csv"), row.names = FALSE)
ggsave(file.path(res_dir, "mr_bmi_scatter.png"), mr_scatter_plot(res, dat)[[1]], width = 7, height = 6, dpi = 200)

cat("\n== BMI -> fibromyalgia (effects per unit of BMI as coded in the Yengo 2018 file; confirm units in its README) ==\n")
print(res[, c("method", "nsnp", "b", "se", "pval", "or", "or_lci95", "or_uci95")], digits = 3)
cat("\nCochran's Q heterogeneity:\n"); print(het[, c("method", "Q", "Q_df", "Q_pval")], digits = 3)
cat(sprintf("\nMR-Egger intercept: %.4f (P = %.3g)\n", plei$egger_intercept, plei$pval))
cat(sprintf("\nPRE-SPECIFIED DECISION (k = %d, IVW threshold P < %.3g): %s\n", K_EXPOSURES, 0.05 / K_EXPOSURES, dec$verdict))
print(dec$checks)
