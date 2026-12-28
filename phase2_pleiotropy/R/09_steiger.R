# Steiger directionality test for each exposure -> fibromyalgia (supportive only; see ANALYSIS_PLAN.md).
# Question: do the instruments explain more variance in the exposure than in fibromyalgia? If not, the assumed direction is doubtful.
# Approximations (stated in the plan): fibromyalgia case/control counts are derived from each outcome file's per-SNP
# `n` and `n_eff` columns (single-study formula n_eff = 4 n p (1 - p)); population prevalence is assumed to be PREV.
# Binary exposures (insomnia, FinnGen depression) enter with their effective sample size and are treated as continuous.


source("phase2_pleiotropy/R/helpers.R")
suppressPackageStartupMessages(library(TwoSampleMR))

PREV      <- 0.02
exp_dir   <- "phase2_pleiotropy/data/exposures"
clump_dir <- "phase2_pleiotropy/data/clump"
fibro_dir <- "phase2_pleiotropy/data/fibro"
res_dir   <- "phase2_pleiotropy/results"

bmi <- select_instruments(
  file.path(exp_dir, "Meta-analysis_Locke_et_al+UKBiobank_2018_UPDATED.txt.gz"),
  list.files(exp_dir, pattern = "COJO.*\\.gz$", full.names = TRUE)[1],
  cols = c(SNP = "SNP", A1 = "Tested_Allele", A2 = "Other_Allele", BETA = "BETA", SE = "SE",
           P = "P", FRQ = "Freq_Tested_Allele_in_HRS", N = "N"))$instruments

sets <- list(
  BMI = list(label = "Body mass index",         inst = bmi,                                           outcome = "GCST90838615"),
  MCP = list(label = "Multisite chronic pain",  inst = fread(file.path(clump_dir, "instruments_MCP.csv")), outcome = "GCST90838615"),
  INS = list(label = "Insomnia",                inst = fread(file.path(clump_dir, "instruments_INS.csv")), outcome = "GCST90838615"),
  FGD = list(label = "Depression (FinnGen)",    inst = fread(file.path(clump_dir, "instruments_FGD.csv")), outcome = "GCST90838609"))

# Approximate cases and controls for an outcome file from its n and n_eff columns
case_control <- function(path) {
  d <- fread(path, select = c("n", "n_eff"))
  n <- max(d$n, na.rm = TRUE); ne <- d$n_eff[which.max(d$n)]
  p <- (1 - sqrt(1 - ne / n)) / 2                      # solves ne = 4 n p (1 - p) for p <= 0.5
  c(n = n, n_eff = ne, cases = round(n * p), controls = round(n * (1 - p)))
}

rows <- list()
for (code in names(sets)) {
  s <- sets[[code]]
  out_f <- file.path(fibro_dir, paste0(s$outcome, ".tsv"))
  cc <- case_control(out_f)
  message(sprintf("%s: outcome %s approx. %s cases and %s controls", code, s$outcome,
                  format(cc[["cases"]], big.mark = ","), format(cc[["controls"]], big.mark = ",")))
  ex  <- as.data.frame(s$inst)
  out <- as.data.frame(extract_outcome(out_f, ex$SNP,
           cols = c(SNP = "rsid", A1 = "effect_allele", A2 = "other_allele", BETA = "beta", SE = "standard_error",
                    P = "p_value", FRQ = "effect_allele_frequency")))
  m <- merge(ex[, c("SNP", "P", "N")], out[, c("SNP", "BETA", "P", "FRQ")], by = "SNP", suffixes = c(".exp", ".out"))
  m <- m[is.finite(m$FRQ) & m$FRQ > 0 & m$FRQ < 1 & is.finite(m$BETA) & is.finite(m$P.out) & is.finite(m$P.exp), ]
  m$P.exp <- pmax(m$P.exp, 1e-300); m$P.out <- pmax(m$P.out, 1e-300)
  r_exp <- get_r_from_pn(m$P.exp, m$N)
  r_out <- get_r_from_lor(m$BETA, m$FRQ, cc[["cases"]], cc[["controls"]], PREV)
  st <- mr_steiger(p_exp = m$P.exp, p_out = m$P.out, n_exp = m$N, n_out = rep(cc[["n"]], nrow(m)),
                   r_exp = r_exp, r_out = r_out)
  rows[[code]] <- data.frame(exposure = s$label, nsnp = nrow(m),
                             r2_exposure = st$r2_exp, r2_outcome = st$r2_out,
                             correct_direction = st$correct_causal_direction, steiger_p = st$steiger_test,
                             snps_right_direction = sum(r_exp^2 > r_out^2, na.rm = TRUE))
}
tab <- do.call(rbind, rows)
write.csv(tab, file.path(res_dir, "steiger_directionality.csv"), row.names = FALSE)
cat("\n== Steiger directionality (supportive only; approximate case/control counts, prevalence assumed 2%) ==\n")
print(tab, digits = 3, row.names = FALSE)
