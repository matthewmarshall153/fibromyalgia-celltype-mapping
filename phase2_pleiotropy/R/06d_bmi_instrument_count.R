# Phase 2, milestone 6d: count the BMI instruments against the plan's acceptance rule.
# Exposure data only; no fibromyalgia data and no MR. Run from the project root.
source("phase2_pleiotropy/R/helpers.R")

exp_dir <- "phase2_pleiotropy/data/exposures"
main_f  <- file.path(exp_dir, "Meta-analysis_Locke_et_al+UKBiobank_2018_UPDATED.txt.gz")
cojo_f  <- list.files(exp_dir, pattern = "COJO.*\\.gz$", full.names = TRUE)[1]
for (f in c(main_f, cojo_f)) if (is.na(f) || !file.exists(f)) stop("Missing file: ", f)

inst <- select_instruments(
  main_f, cojo_f,
  cols = c(SNP = "SNP", A1 = "Tested_Allele", A2 = "Other_Allele", BETA = "BETA", SE = "SE",
           P = "P", FRQ = "Freq_Tested_Allele_in_HRS", N = "N"))
print(inst$counts)
tab <- data.frame(exposure = "BMI (COJO list)", listed = inst$counts[["listed"]],
                  strong_F = inst$counts[["strong_F_ge_threshold"]],
                  meets_min_10 = inst$counts[["strong_F_ge_threshold"]] >= 10)
dir.create("phase2_pleiotropy/results", showWarnings = FALSE)
write.csv(tab, "phase2_pleiotropy/results/instrument_counts_bmi.csv", row.names = FALSE)
print(tab)
cat("\nAcceptance criterion (plan): at least 10 independent genome-wide-significant instruments with F >= 10.\n")
