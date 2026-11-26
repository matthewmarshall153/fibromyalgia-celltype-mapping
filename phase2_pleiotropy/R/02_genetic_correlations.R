# Phase 2, milestone 2: genetic correlations between fibromyalgia and five FinnGen endpoints.
# Run from the project root. Needs milestone 1 to have been run (it downloads the LD scores).
#
# Fibromyalgia file: GCST90838609 (European, leave-FinnGen-out), so the fibromyalgia and FinnGen
# GWASs share no participants -- the same design the paper used for its correlations.

source("phase2_pleiotropy/R/helpers.R")
suppressPackageStartupMessages({library(GenomicSEM); library(ggplot2)})

fibro_in  <- "phase2_pleiotropy/data/fibro/GCST90838609.tsv"
finn_dir  <- "phase2_pleiotropy/data/finngen"
ref_dir   <- "phase2_pleiotropy/data/ref"
munge_dir <- "phase2_pleiotropy/data/munged"
res_dir   <- "phase2_pleiotropy/results"
for (d in c(munge_dir, res_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# Case/control counts are from finngen_R13_manifest.tsv. paper_rg is the value read off the paper's text.
endpoints <- data.frame(
  code     = c("M13_LOWBACKPAIN", "K11_IBS", "F5_DEPRESSIO", "F5_INSOMNIA", "F5_PTSD"),
  label    = c("Low back pain", "Irritable bowel syndrome", "Depression", "Insomnia", "PTSD"),
  cases    = c(45696, 13914, 61203, 51643, 3752),
  controls = c(347768, 386443, 432672, 446273, 441712),
  paper_rg = c(0.75, 0.70, 0.63, 0.47, 0.78),
  stringsAsFactors = FALSE)
endpoints$neff <- round(neff_cc(endpoints$cases, endpoints$controls))
print(endpoints[, c("code", "cases", "controls", "neff")])

hm3_file <- list.files(ref_dir, pattern = "^w_hm3.*snplist$", recursive = TRUE, full.names = TRUE)[1]
if (is.na(hm3_file)) stop("Run 01_fibro_h2.R first (it downloads the LD scores and HapMap3 list).")
ld_dir   <- paste0(dirname(normalizePath(hm3_file)), "/")
hm3_snps <- fread(hm3_file)$SNP

# ---- 1. Prepare every file (HapMap3 SNPs only) ------------------------------------------------
stopifnot(file.exists(fibro_in))
fm_prep <- file.path(munge_dir, "FM_LFO_prepared.txt")
if (!file.exists(fm_prep)) {
  prepare_sumstats(fibro_in, fm_prep,
    cols = c(SNP = "rsid", A1 = "effect_allele", A2 = "other_allele", BETA = "beta",
             P = "p_value", N = "n_eff", FRQ = "effect_allele_frequency"),
    hm3_snps = hm3_snps)
}
prepped <- c(FM_LFO = fm_prep)
for (i in seq_len(nrow(endpoints))) {
  e <- endpoints[i, ]
  src <- file.path(finn_dir, sprintf("finngen_R13_%s.gz", e$code))
  dst <- file.path(munge_dir, sprintf("%s_prepared.txt", e$code))
  if (!file.exists(src)) stop("Missing ", src)
  if (!file.exists(dst)) {
    message("Preparing ", e$code, " (effective N = ", format(e$neff, big.mark = ","), ")")
    # FinnGen reports effects for the alternate allele, so alt = effect allele
    prepare_sumstats(src, dst,
      cols = c(SNP = "rsids", A1 = "alt", A2 = "ref", BETA = "beta", P = "pval", FRQ = "af_alt"),
      hm3_snps = hm3_snps, n_value = e$neff, first_rsid = TRUE)
  }
  prepped[e$code] <- dst
}

# ---- 2. munge all traits ------------------------------------------------------------------------
trait_names <- names(prepped)
old_wd <- setwd(munge_dir)           # munge writes <trait>.sumstats.gz into the working directory
tryCatch(
  munge(files = normalizePath(file.path(old_wd, unname(prepped))),
        hm3 = normalizePath(file.path(old_wd, hm3_file)), trait.names = trait_names),
  finally = setwd(old_wd))
sumstats <- normalizePath(file.path(munge_dir, paste0(trait_names, ".sumstats.gz")))

# ---- 3. multivariate LD score regression ----------------------------------------------------------
# Observed-scale (no prevalence conversion): genetic correlations do not depend on that scale.
k <- length(trait_names)
ld_out <- ldsc(traits = sumstats, sample.prev = rep(NA, k), population.prev = rep(NA, k),
               ld = ld_dir, wld = ld_dir, trait.names = trait_names, stand = TRUE)

res <- rg_table(ld_out, trait_names, ref = 1)
res <- merge(res, endpoints[, c("code", "label", "cases", "controls", "paper_rg")],
             by.x = "trait", by.y = "code")
res$bonferroni_threshold <- 0.05 / nrow(res)
res$significant <- res$p < res$bonferroni_threshold
res <- res[order(-res$rg), ]
write.csv(res, file.path(res_dir, "genetic_correlations_finngen.csv"), row.names = FALSE)
print(res[, c("label", "rg", "se", "p", "paper_rg", "h2_trait", "significant")], digits = 3)

# ---- 4. forest plot ---------------------------------------------------------------------------------
plot_df <- res
plot_df$label <- factor(plot_df$label, levels = rev(plot_df$label))
p <- ggplot(plot_df, aes(y = label)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_linerange(aes(xmin = ci_low, xmax = ci_high), orientation = "y", linewidth = 0.8) +
  geom_point(aes(x = rg, shape = "This analysis"), size = 3.2) +
  geom_point(aes(x = paper_rg, shape = "Paper (published value)"), size = 3.2, colour = "firebrick") +
  scale_shape_manual(values = c("This analysis" = 16, "Paper (published value)" = 18), name = NULL) +
  labs(x = "Genetic correlation with fibromyalgia (95% CI)", y = NULL,
       title = "Fibromyalgia genetic correlations (LD score regression)",
       subtitle = "Fibromyalgia: leave-FinnGen-out European GWAS; traits: FinnGen R13 endpoints") +
  theme_minimal(base_size = 12) + theme(legend.position = "bottom")
ggsave(file.path(res_dir, "genetic_correlations_forest.png"), p, width = 8, height = 4.5, dpi = 200)
ggsave(file.path(res_dir, "genetic_correlations_forest.pdf"), p, width = 8, height = 4.5)
message("Wrote results to ", res_dir)
