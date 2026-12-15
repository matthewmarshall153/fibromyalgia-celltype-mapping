# Phase 2, milestone 3b: SENSITIVITY check for the multisite chronic pain import.
# Run from the project root, after 03_genetic_correlations_ukb.R.
#
# Why: the pre-specified analysis uses BOLT-LMM's infinitesimal-model P value (P_BOLT_LMM_INF) with BETA.
# That run gave SNP heritability 7.4% against the paper's 10.2%. This script repeats the analysis with the
# non-infinitesimal P value (P_BOLT_LMM) to see whether the choice of statistic explains the gap and whether
# the fibromyalgia correlation changes. It is reported as a sensitivity analysis; the pre-specified
# infinitesimal-model result stays primary.

source("phase2_pleiotropy/R/helpers.R")
suppressPackageStartupMessages(library(GenomicSEM))

ref_dir   <- "phase2_pleiotropy/data/ref"
munge_dir <- "phase2_pleiotropy/data/munged"
res_dir   <- "phase2_pleiotropy/results"
mcp_file  <- "phase2_pleiotropy/data/exposures/chronic_pain-bgen.stats.gz"

hm3_file <- list.files(ref_dir, pattern = "^w_hm3.*snplist$", recursive = TRUE, full.names = TRUE)[1]
ld_dir   <- paste0(dirname(normalizePath(hm3_file)), "/")
hm3_snps <- fread(hm3_file)$SNP
for (f in c(file.path(munge_dir, c("FM_LUKBO.sumstats.gz", "MCP.sumstats.gz")), mcp_file))
  if (!file.exists(f)) stop("Missing ", f, " (run 03_genetic_correlations_ukb.R first)")

alt_prep <- file.path(munge_dir, "MCP_NONINF_prepared.txt")
if (!file.exists(alt_prep)) {
  prepare_sumstats(mcp_file, alt_prep,
    cols = c(SNP = "SNP", A1 = "ALLELE1", A2 = "ALLELE0", BETA = "BETA",
             P = "P_BOLT_LMM", FRQ = "A1FREQ"),
    hm3_snps = hm3_snps, n_value = 387649)
}
old_wd <- setwd(munge_dir)
tryCatch(
  munge(files = normalizePath(file.path(old_wd, alt_prep)),
        hm3 = normalizePath(file.path(old_wd, hm3_file)), trait.names = "MCP_NONINF"),
  finally = setwd(old_wd))

traits <- c("FM_LUKBO", "MCP", "MCP_NONINF")
sumstats <- normalizePath(file.path(munge_dir, paste0(traits, ".sumstats.gz")))
ld_out <- ldsc(traits = sumstats, sample.prev = rep(NA, 3), population.prev = rep(NA, 3),
               ld = ld_dir, wld = ld_dir, trait.names = traits, stand = TRUE)

tab <- rg_table(ld_out, traits, ref = 1)
tab$cross_trait_intercept <- cross_trait_intercepts(ld_out, ref = 1)
tab$statistic <- c("infinitesimal (pre-specified, primary)", "non-infinitesimal (sensitivity)")
write.csv(tab, file.path(res_dir, "mcp_sensitivity.csv"), row.names = FALSE)
print(tab[, c("statistic", "rg", "se", "cross_trait_intercept", "h2_trait")], digits = 3)
cat(sprintf("\nGenetic correlation between the two versions of the pain statistic: %.3f\n",
            ld_out$S_Stand[2, 3]))
cat("Paper's SNP heritability for multisite chronic pain: 10.2%\n")
