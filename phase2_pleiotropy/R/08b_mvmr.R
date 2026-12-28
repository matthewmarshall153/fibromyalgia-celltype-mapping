# Multivariable MR, step 2 of 2 (run after the PLINK pruning printed by 08a).
# Exposures: BMI, multisite chronic pain, insomnia. Outcome: fibromyalgia GCST90838615 (leave-UK-Biobank-out).
# Method: inverse-variance weighted multivariable MR (TwoSampleMR::mv_multiple), instruments = pruned union.
# Interpretation is limited to which exposures keep an independent effect (ANALYSIS_PLAN.md), not effect magnitude.


source("phase2_pleiotropy/R/helpers.R")
suppressPackageStartupMessages(library(TwoSampleMR))

exp_dir   <- "phase2_pleiotropy/data/exposures"
clump_dir <- "phase2_pleiotropy/data/clump"
res_dir   <- "phase2_pleiotropy/results"
out_f     <- "phase2_pleiotropy/data/fibro/GCST90838615.tsv"
clumped_f <- file.path(clump_dir, "MVMR.clumped")
if (!file.exists(clumped_f)) stop("Missing ", clumped_f, " (run the PLINK command printed by 08a first)")
snps <- read.table(clumped_f, header = TRUE, stringsAsFactors = FALSE, fill = TRUE)$SNP
message(sprintf("Pruned union: %d independent SNPs", length(snps)))

# Effect of each SNP on each exposure and on the outcome, taken from the full summary statistics
mcp_f <- file.path(exp_dir, "chronic_pain-bgen.stats.gz")
ins_f <- list.files(exp_dir, pattern = "^insomnia_ukb2b_EUR", full.names = TRUE)[1]
bmi_f <- file.path(exp_dir, "Meta-analysis_Locke_et_al+UKBiobank_2018_UPDATED.txt.gz")
sets <- list(
  BMI = extract_outcome(bmi_f, snps, c(SNP = "SNP", A1 = "Tested_Allele", A2 = "Other_Allele", BETA = "BETA", SE = "SE", P = "P")),
  MCP = extract_outcome(mcp_f, snps, c(SNP = "SNP", A1 = "ALLELE1", A2 = "ALLELE0", BETA = "BETA", SE = "SE", P = "P_BOLT_LMM_INF")),
  INS = extract_outcome(ins_f, snps, c(SNP = "RSID_UKB", A1 = "A1", A2 = "A2", BETA = "OR", SE = "SE", P = "P")))
sets$INS[, BETA := log(as.numeric(BETA))]
out <- extract_outcome(out_f, snps, c(SNP = "rsid", A1 = "effect_allele", A2 = "other_allele", BETA = "beta",
                                      SE = "standard_error", P = "p_value"))

# Put every exposure on the outcome's effect allele, drop mismatches and all palindromic SNPs (no frequency based fix here)
pal <- function(a, b) paste0(a, b) %in% c("AT", "TA", "CG", "GC")
align <- function(x, ref) {
  m <- merge(x[, .(SNP, A1, A2, BETA, SE, P)], ref[, .(SNP, rA1 = A1, rA2 = A2)], by = "SNP")
  m[, `:=`(A1 = toupper(A1), A2 = toupper(A2), rA1 = toupper(rA1), rA2 = toupper(rA2))]
  m <- m[!pal(rA1, rA2)]
  m[A1 == rA2 & A2 == rA1, BETA := -BETA]
  m[(A1 == rA1 & A2 == rA2) | (A1 == rA2 & A2 == rA1), .(SNP, BETA, SE, P)]
}
al <- lapply(sets, align, ref = out)
keep <- Reduce(intersect, c(lapply(al, `[[`, "SNP"), list(out[!pal(toupper(A1), toupper(A2))]$SNP)))
message(sprintf("SNPs available in all three exposures and the outcome: %d of %d", length(keep), length(snps)))
ord <- function(d) d[match(keep, SNP)]
al  <- lapply(al, ord)
out <- ord(out)

# Drop SNPs with a non-finite or non-positive effect/SE in any exposure or the outcome, and report where they come from
bad <- data.frame(
  stringsAsFactors = FALSE,
  source = c(names(al), "outcome"),
  non_finite_beta = c(sapply(al, function(d) sum(!is.finite(d$BETA))), sum(!is.finite(out$BETA))),
  bad_se = c(sapply(al, function(d) sum(!is.finite(d$SE) | d$SE <= 0)), sum(!is.finite(out$SE) | out$SE <= 0)))
print(bad)
ok <- Reduce(`&`, c(lapply(al, function(d) is.finite(d$BETA) & is.finite(d$SE) & d$SE > 0),
                    list(is.finite(out$BETA) & is.finite(out$SE) & out$SE > 0)))
message(sprintf("Dropping %d SNPs with non-finite effects or standard errors; %d remain", sum(!ok), sum(ok)))
al   <- lapply(al, function(d) d[ok])
out  <- out[ok]
keep <- keep[ok]

mk <- function(f) { m <- sapply(al, f); rownames(m) <- keep; m }
mvdat <- list(
  exposure_beta = mk(function(d) d$BETA), exposure_se = mk(function(d) d$SE), exposure_pval = mk(function(d) d$P),
  outcome_beta = setNames(out$BETA, keep), outcome_se = setNames(out$SE, keep), outcome_pval = setNames(out$P, keep),
  expname = data.frame(id.exposure = names(al), exposure = c("Body mass index", "Multisite chronic pain", "Insomnia")),
  outname = data.frame(id.outcome = "FM", outcome = "Fibromyalgia (leave-UKB-out)"))
colnames(mvdat$exposure_beta) <- colnames(mvdat$exposure_se) <- colnames(mvdat$exposure_pval) <- names(al)

res <- mv_multiple(mvdat, intercept = FALSE, instrument_specific = FALSE, pval_threshold = 5e-8, plots = FALSE)$result
res$or <- exp(res$b); res$or_lci95 <- exp(res$b - 1.96 * res$se); res$or_uci95 <- exp(res$b + 1.96 * res$se)
write.csv(res, file.path(res_dir, "mvmr_bmi_mcp_ins.csv"), row.names = FALSE)
cat("\n== Multivariable MR on fibromyalgia (leave-UKB-out) ==\n")
print(res[, c("exposure", "nsnp", "b", "se", "pval", "or", "or_lci95", "or_uci95")], digits = 3)

# Conditional F-statistics (Sanderson et al.), via the MVMR package if installed; covariance between exposure
# estimates is set to 0, which is approximate because BMI and the pain GWAS share UK Biobank participants.
if (requireNamespace("MVMR", quietly = TRUE)) {
  fdat <- MVMR::format_mvmr(BXGs = mvdat$exposure_beta, BYG = mvdat$outcome_beta,
                            seBXGs = mvdat$exposure_se, seBYG = mvdat$outcome_se, RSID = keep)
  fs <- tryCatch(MVMR::strength_mvmr(fdat, gencov = 0), error = function(e) { message("strength_mvmr failed: ", conditionMessage(e)); NULL })
  if (!is.null(fs)) { cat("\nConditional F-statistics:\n"); print(fs); write.csv(fs, file.path(res_dir, "mvmr_conditional_F.csv"), row.names = FALSE) }
} else message("Package MVMR not installed: conditional F-statistics skipped (install with remotes::install_github('WSpiller/MVMR')).")
