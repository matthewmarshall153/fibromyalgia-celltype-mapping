# Phase 2, milestone 3: genetic correlations between fibromyalgia and UK-Biobank-derived exposures.
# Run from the project root. Needs milestone 1 first (it downloads the LD scores).
#
# Fibromyalgia file: GCST90838615 (European, leave-UK-Biobank-out), so the fibromyalgia GWAS and the
# UK Biobank exposures share no participants. The LD score cross-trait intercept below is the
# empirical check of that.
#
# To add an exposure (e.g. BMI, insomnia) add one entry to `exposures`; nothing else needs changing.
# Only add an exposure after checking its source: file, column names, effect allele, sample size,
# and which cohorts it shares with the fibromyalgia GWAS.

source("phase2_pleiotropy/R/helpers.R")
suppressPackageStartupMessages(library(GenomicSEM))

fibro_in  <- "phase2_pleiotropy/data/fibro/GCST90838615.tsv"
ref_dir   <- "phase2_pleiotropy/data/ref"
munge_dir <- "phase2_pleiotropy/data/munged"
res_dir   <- "phase2_pleiotropy/results"
for (d in c(munge_dir, res_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# Multisite chronic pain (Johnston et al. 2019, PLoS Genetics): BOLT-LMM GWAS of the number of chronic
# pain sites (0-7) in 387,649 UK Biobank participants, modelled as a quantitative trait under an
# infinitesimal model, so the infinitesimal-model P value (P_BOLT_LMM_INF) is paired with BETA.
exposures <- list(
  MCP = list(
    label = "Multisite chronic pain",
    file  = "phase2_pleiotropy/data/exposures/chronic_pain-bgen.stats.gz",
    cols  = c(SNP = "SNP", A1 = "ALLELE1", A2 = "ALLELE0", BETA = "BETA",
              P = "P_BOLT_LMM_INF", FRQ = "A1FREQ"),
    n     = 387649),
  BMI = list(
    label = "Body mass index",
    file  = "phase2_pleiotropy/data/exposures/Meta-analysis_Locke_et_al+UKBiobank_2018_UPDATED.txt.gz",
    cols  = c(SNP = "SNP", A1 = "Tested_Allele", A2 = "Other_Allele", BETA = "BETA",
              P = "P", N = "N", FRQ = "Freq_Tested_Allele_in_HRS"),
    n     = NULL)
)

hm3_file <- list.files(ref_dir, pattern = "^w_hm3.*snplist$", recursive = TRUE, full.names = TRUE)[1]
if (is.na(hm3_file)) stop("Run 01_fibro_h2.R first (it downloads the LD scores and HapMap3 list).")
ld_dir   <- paste0(dirname(normalizePath(hm3_file)), "/")
hm3_snps <- fread(hm3_file)$SNP

# ---- 1. Prepare every file (HapMap3 SNPs only) ------------------------------------------------
if (!file.exists(fibro_in)) stop("Missing ", fibro_in, " (the leave-UK-Biobank-out file; download and check its md5 first).")
fm_prep <- file.path(munge_dir, "FM_LUKBO_prepared.txt")
if (!file.exists(fm_prep)) {
  prepare_sumstats(fibro_in, fm_prep,
    cols = c(SNP = "rsid", A1 = "effect_allele", A2 = "other_allele", BETA = "beta",
             P = "p_value", N = "n_eff", FRQ = "effect_allele_frequency"),
    hm3_snps = hm3_snps)
}
prepped <- c(FM_LUKBO = fm_prep)
for (code in names(exposures)) {
  e <- exposures[[code]]
  if (!file.exists(e$file)) stop("Missing ", e$file)
  dst <- file.path(munge_dir, sprintf("%s_prepared.txt", code))
  if (!file.exists(dst)) {
    message("Preparing ", code, " (N = ", format(e$n, big.mark = ","), ")")
    prepare_sumstats(e$file, dst, cols = e$cols, hm3_snps = hm3_snps, n_value = e$n)
  }
  prepped[code] <- dst
}

# ---- 2. munge ----------------------------------------------------------------------------------------
trait_names <- names(prepped)
old_wd <- setwd(munge_dir)
tryCatch(
  munge(files = normalizePath(file.path(old_wd, unname(prepped))),
        hm3 = normalizePath(file.path(old_wd, hm3_file)), trait.names = trait_names),
  finally = setwd(old_wd))
sumstats <- normalizePath(file.path(munge_dir, paste0(trait_names, ".sumstats.gz")))

# ---- 3. LD score regression -----------------------------------------------------------------------
k <- length(trait_names)
ld_out <- ldsc(traits = sumstats, sample.prev = rep(NA, k), population.prev = rep(NA, k),
               ld = ld_dir, wld = ld_dir, trait.names = trait_names, stand = TRUE)

res <- rg_table(ld_out, trait_names, ref = 1)
res$cross_trait_intercept <- cross_trait_intercepts(ld_out, ref = 1)
res$label <- vapply(res$trait, function(t) exposures[[t]]$label, character(1))
res$bonferroni_threshold <- 0.05 / nrow(res)
res$significant <- res$p < res$bonferroni_threshold
write.csv(res, file.path(res_dir, "genetic_correlations_ukb.csv"), row.names = FALSE)
print(res[, c("label", "rg", "se", "p", "cross_trait_intercept", "h2_trait")], digits = 3)

# ---- 4. built-in checks ---------------------------------------------------------------------------------
mcp <- res[res$trait == "MCP", ]
cat(sprintf(paste0("\nChecks against the published multisite chronic pain GWAS (Johnston et al. 2019):\n",
  "  SNP heritability: this run %.1f%%, paper 10.2%%\n",
  "Overlap check: cross-trait intercept fibromyalgia (leave-UKB-out) vs MCP = %.4f (standard error in the log above);\n",
  "  a value near 0 means no detectable sample overlap.\n"), 100 * mcp$h2_trait, mcp$cross_trait_intercept))
message("Wrote ", file.path(res_dir, "genetic_correlations_ukb.csv"))
