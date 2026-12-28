# reverse MR (fibromyalgia -> exposure), step 2 of 2 (after the PLINK clumping from 10a).
# Same estimators as the forward analysis. Secondary: results are reported with the instrument counts, with no decision rule.
# NOTE: not run by its author (TwoSampleMR cannot be installed in the authoring sandbox); report any error text.

source("phase2_pleiotropy/R/helpers.R")
suppressPackageStartupMessages({library(TwoSampleMR); library(ggplot2)})
set.seed(2026)

exp_dir   <- "phase2_pleiotropy/data/exposures"
fin_dir   <- "phase2_pleiotropy/data/finngen"
clump_dir <- "phase2_pleiotropy/data/clump"
res_dir   <- "phase2_pleiotropy/results"
methods <- c("mr_ivw", "mr_egger_regression", "mr_weighted_median", "mr_weighted_mode")

# fibromyalgia instruments (clumped and F >= 10)
get_inst <- function(tag) {
  out <- collect_instruments(file.path(clump_dir, paste0(tag, ".clumped")), fread(file.path(clump_dir, paste0(tag, "_candidates.csv"))))
  message(sprintf("%s: %d candidates, %d clumped loci, %d with F >= 10", tag, out$counts[["candidates"]], out$counts[["clumped_loci"]], out$counts[["strong_F"]]))
  out$instruments
}
inst <- list(FMUKBO = get_inst("FMUKBO"), FMFGO = get_inst("FMFGO"))
# BMI: only 3 of 12 instruments are in the BMI file, so the plan's proxy rule applies (see 10c_reverse_bmi_proxies.R)
bmi_inst_f <- file.path(clump_dir, "instruments_FMBMI.csv")
if (file.exists(bmi_inst_f)) {
  inst$FMBMI <- fread(bmi_inst_f)
  message(sprintf("FMBMI: %d instruments incl. %d proxies", nrow(inst$FMBMI), sum(nzchar(inst$FMBMI$proxy_for) & !is.na(inst$FMBMI$proxy_for))))
} else {
  message("instruments_FMBMI.csv not found: BMI will use only the directly present instruments (run 10c first)")
}

# how to read each exposure GWAS as an outcome (columns renamed to SNP, A1, A2, BETA, SE, P, FRQ)
reader <- list(
  BMI = function(snps) extract_outcome(file.path(exp_dir, "Meta-analysis_Locke_et_al+UKBiobank_2018_UPDATED.txt.gz"), snps,
          c(SNP = "SNP", A1 = "Tested_Allele", A2 = "Other_Allele", BETA = "BETA", SE = "SE", P = "P", FRQ = "Freq_Tested_Allele_in_HRS")),
  MCP = function(snps) extract_outcome(file.path(exp_dir, "chronic_pain-bgen.stats.gz"), snps,
          c(SNP = "SNP", A1 = "ALLELE1", A2 = "ALLELE0", BETA = "BETA", SE = "SE", P = "P_BOLT_LMM_INF", FRQ = "A1FREQ")),
  INS = function(snps) { d <- extract_outcome(list.files(exp_dir, pattern = "^insomnia_ukb2b_EUR", full.names = TRUE)[1], snps,
          c(SNP = "RSID_UKB", A1 = "A1", A2 = "A2", BETA = "OR", SE = "SE", P = "P")); d[, BETA := log(as.numeric(BETA))]; d },
  FGD = function(snps) { d <- fread(file.path(fin_dir, "finngen_R13_F5_DEPRESSIO.gz"),
          select = c("rsids", "alt", "ref", "beta", "sebeta", "pval", "af_alt"))
          setnames(d, c("SNP", "A1", "A2", "BETA", "SE", "P", "FRQ")); d[, SNP := sub(",.*$", "", SNP)]
          d[SNP %in% snps & !duplicated(SNP)] })
pairs <- list(BMI = list(label = "Body mass index", fm = if (!is.null(inst$FMBMI)) "FMBMI" else "FMUKBO"), MCP = list(label = "Multisite chronic pain", fm = "FMUKBO"),
              INS = list(label = "Insomnia", fm = "FMUKBO"), FGD = list(label = "Depression (FinnGen)", fm = "FMFGO"))

summary_rows <- list()
for (code in names(pairs)) {
  p <- pairs[[code]]; ex <- inst[[p$fm]]
  cat(sprintf("\n================ Fibromyalgia -> %s ================\n", p$label))
  out <- reader[[code]](ex$SNP)
  message(sprintf("Fibromyalgia instruments present in the %s file: %d of %d", code, nrow(out), nrow(ex)))
  if (nrow(out) < 3) { message("Fewer than 3 instruments available: skipped"); next }
  exp_dat <- format_data(as.data.frame(ex), type = "exposure", snp_col = "SNP", beta_col = "BETA", se_col = "SE",
                         effect_allele_col = "A1", other_allele_col = "A2", eaf_col = "FRQ", pval_col = "P", samplesize_col = "N")
  exp_dat$exposure <- "Fibromyalgia"; exp_dat$id.exposure <- "FM"
  out_dat <- format_data(as.data.frame(out), type = "outcome", snp_col = "SNP", beta_col = "BETA", se_col = "SE",
                         effect_allele_col = "A1", other_allele_col = "A2", eaf_col = if ("FRQ" %in% names(out)) "FRQ" else NULL, pval_col = "P")
  out_dat$outcome <- p$label; out_dat$id.outcome <- code
  dat <- harmonise_data(exp_dat, out_dat, action = 2)
  message(sprintf("After harmonisation: %d SNPs kept, %d dropped", sum(dat$mr_keep), sum(!dat$mr_keep)))
  res  <- mr(dat, method_list = if (sum(dat$mr_keep) >= 3) methods else "mr_ivw")
  het  <- tryCatch(mr_heterogeneity(dat), error = function(e) NULL)
  plei <- tryCatch(mr_pleiotropy_test(dat), error = function(e) NULL)
  tag <- tolower(code)
  write.csv(res, file.path(res_dir, paste0("reverse_mr_", tag, "_estimates.csv")), row.names = FALSE)
  print(res[, c("method", "nsnp", "b", "se", "pval")], digits = 3)
  if (!is.null(het)) { cat("\nCochran's Q:\n"); print(het[, c("method", "Q", "Q_df", "Q_pval")], digits = 3) }
  if (!is.null(plei)) cat(sprintf("MR-Egger intercept: %.4f (P = %.3g)\n", plei$egger_intercept, plei$pval))
  ivw <- res[res$method == "Inverse variance weighted", ]
  summary_rows[[code]] <- data.frame(outcome = p$label, n_instruments = sum(dat$mr_keep), ivw_b = ivw$b, ivw_se = ivw$se, ivw_p = ivw$pval)
}
write.csv(do.call(rbind, summary_rows), file.path(res_dir, "reverse_mr_summary.csv"), row.names = FALSE)
cat("\nDone. Summary written to results/reverse_mr_summary.csv\n")
