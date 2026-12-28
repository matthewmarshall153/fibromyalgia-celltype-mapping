# Mendelian randomization for multisite chronic pain, insomnia and FinnGen depression -> fibromyalgia.
# Same pipeline, estimators and decision rule as 06_mr_bmi.R,(k = 4).
# Run from the project root, after 05b (MCP, INS) and 05c (FGD) have written their instrument files.
#
# Pairings (fibromyalgia file that shares no participants with the exposure GWAS):
#   MCP, INS -> GCST90838615 (European, leave-UK-Biobank-out)
#   FGD      -> GCST90838609 (European, leave-FinnGen-out)

source("phase2_pleiotropy/R/helpers.R")
suppressPackageStartupMessages({library(TwoSampleMR); library(ggplot2)})
set.seed(2026)

K_EXPOSURES <- 4
clump_dir <- "phase2_pleiotropy/data/clump"
fibro_dir <- "phase2_pleiotropy/data/fibro"
res_dir   <- "phase2_pleiotropy/results"
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

exposures <- list(
  MCP = list(label = "Multisite chronic pain", outcome = "GCST90838615", outcome_label = "Fibromyalgia (leave-UKB-out)"),
  INS = list(label = "Insomnia",               outcome = "GCST90838615", outcome_label = "Fibromyalgia (leave-UKB-out)"),
  FGD = list(label = "Depression (FinnGen)",   outcome = "GCST90838609", outcome_label = "Fibromyalgia (leave-FinnGen-out)")
)
methods <- c("mr_ivw", "mr_egger_regression", "mr_weighted_median", "mr_weighted_mode")
summary_rows <- list()

for (code in names(exposures)) {
  e <- exposures[[code]]
  inst_f <- file.path(clump_dir, paste0("instruments_", code, ".csv"))
  out_f  <- file.path(fibro_dir, paste0(e$outcome, ".tsv"))
  for (f in c(inst_f, out_f)) if (!file.exists(f)) stop("Missing file: ", f)
  cat(sprintf("\n================ %s -> fibromyalgia ================\n", e$label))

  ex <- fread(inst_f)
  out <- extract_outcome(
    out_f, ex$SNP,
    cols = c(SNP = "rsid", A1 = "effect_allele", A2 = "other_allele", BETA = "beta", SE = "standard_error",
             P = "p_value", FRQ = "effect_allele_frequency"))
  miss <- 1 - nrow(out) / nrow(ex)
  message(sprintf("Instruments present in the fibromyalgia file: %d of %d (%.1f%% missing; proxies only if > 15%%)",
                  nrow(out), nrow(ex), 100 * miss))

  has_eaf <- "FRQ" %in% names(ex)
  exp_dat <- format_data(as.data.frame(ex), type = "exposure", snp_col = "SNP", beta_col = "BETA", se_col = "SE",
                         effect_allele_col = "A1", other_allele_col = "A2",
                         eaf_col = if (has_eaf) "FRQ" else NULL, pval_col = "P", samplesize_col = "N")
  exp_dat$exposure <- e$label; exp_dat$id.exposure <- code
  out_dat <- format_data(as.data.frame(out), type = "outcome", snp_col = "SNP", beta_col = "BETA", se_col = "SE",
                         effect_allele_col = "A1", other_allele_col = "A2", eaf_col = "FRQ", pval_col = "P")
  out_dat$outcome <- e$outcome_label; out_dat$id.outcome <- "FM"

  dat <- harmonise_data(exp_dat, out_dat, action = 2)
  message(sprintf("After harmonisation: %d SNPs kept, %d dropped", sum(dat$mr_keep), sum(!dat$mr_keep)))

  res  <- generate_odds_ratios(mr(dat, method_list = methods))
  het  <- mr_heterogeneity(dat)
  plei <- mr_pleiotropy_test(dat)
  loo  <- mr_leaveoneout(dat)
  dec  <- mr_decision(res, egger_intercept_p = plei$pval, k = K_EXPOSURES)

  tag <- tolower(code)
  write.csv(res,  file.path(res_dir, paste0("mr_", tag, "_estimates.csv")), row.names = FALSE)
  write.csv(het,  file.path(res_dir, paste0("mr_", tag, "_heterogeneity.csv")), row.names = FALSE)
  write.csv(plei, file.path(res_dir, paste0("mr_", tag, "_egger_intercept.csv")), row.names = FALSE)
  write.csv(loo,  file.path(res_dir, paste0("mr_", tag, "_leave_one_out.csv")), row.names = FALSE)
  ggsave(file.path(res_dir, paste0("mr_", tag, "_scatter.png")), mr_scatter_plot(res, dat)[[1]], width = 7, height = 6, dpi = 200)

  print(res[, c("method", "nsnp", "b", "se", "pval", "or", "or_lci95", "or_uci95")], digits = 3)
  cat("\nCochran's Q heterogeneity:\n"); print(het[, c("method", "Q", "Q_df", "Q_pval")], digits = 3)
  cat(sprintf("\nMR-Egger intercept: %.4f (P = %.3g)\n", plei$egger_intercept, plei$pval))
  cat(sprintf("\nDECISION (k = %d, IVW threshold P < %.4g): %s\n", K_EXPOSURES, 0.05 / K_EXPOSURES, dec$verdict))
  print(dec$checks)

  summary_rows[[code]] <- data.frame(exposure = e$label, n_instruments = sum(dat$mr_keep),
                                     ivw_b = res$b[res$method == "Inverse variance weighted"],
                                     ivw_p = res$pval[res$method == "Inverse variance weighted"],
                                     egger_intercept_p = plei$pval, verdict = dec$verdict)
}
write.csv(do.call(rbind, summary_rows), file.path(res_dir, "mr_summary_exposures_2to4.csv"), row.names = FALSE)
cat("\nDone. Summary written to results/mr_summary_exposures_2to4.csv\n")
