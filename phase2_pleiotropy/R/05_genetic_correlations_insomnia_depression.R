# Phase 2, milestone 5: genetic correlations for insomnia (UK Biobank) and depression (PGC, no UKB/23andMe).
# Run from the project root, after scripts 01-03.
#
# Pairings (fibromyalgia file that shares no participants with the exposure GWAS):
#   insomnia   -> GCST90838615 (leave-UK-Biobank-out)
#   depression -> GCST90838610 (leave-deCODE-out; deCODE is the cohort the PGC MDD analysis and the
#                                fibromyalgia GWAS are expected to share -- the cross-trait intercept checks it)
#
# Each exposure is also correlated with the matching FinnGen endpoint from milestone 2. These two GWASs
# share no participants, so a strongly positive correlation confirms the effect allele was read correctly
# (a reversed allele would give a negative or near-zero correlation).

source("phase2_pleiotropy/R/helpers.R")
suppressPackageStartupMessages(library(GenomicSEM))

ref_dir   <- "phase2_pleiotropy/data/ref"
munge_dir <- "phase2_pleiotropy/data/munged"
exp_dir   <- "phase2_pleiotropy/data/exposures"
res_dir   <- "phase2_pleiotropy/results"
for (d in c(munge_dir, res_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

hm3_file <- list.files(ref_dir, pattern = "^w_hm3.*snplist$", recursive = TRUE, full.names = TRUE)[1]
if (is.na(hm3_file)) stop("Run 01_fibro_h2.R first.")
ld_dir   <- paste0(dirname(normalizePath(hm3_file)), "/")
hm3_snps <- fread(hm3_file)$SNP

ins_file <- file.path(exp_dir, "insomnia_ukb2b_EUR_sumstats_20190311_with_chrX_mac_100.txt.gz")
mdd_file <- list.files(exp_dir, pattern = "^daner_pgc_mdd_meta_w2_no23andMe_rmUKBB", full.names = TRUE)[1]
for (f in c(ins_file, mdd_file)) if (is.na(f) || !file.exists(f)) stop("Missing file: ", f)
mdd_frq <- grep("^FRQ_U_", names(fread(mdd_file, nrows = 0)), value = TRUE)[1]   # control-sample frequency of A1

fibro_cols <- c(SNP = "rsid", A1 = "effect_allele", A2 = "other_allele", BETA = "beta",
                P = "p_value", N = "n_eff", FRQ = "effect_allele_frequency")

groups <- list(
  INSOMNIA = list(
    fibro = list(name = "FM_LUKBO", file = "phase2_pleiotropy/data/fibro/GCST90838615.tsv"),
    exposure = list(
      name = "INS", label = "Insomnia (UK Biobank)", file = ins_file,
      # PLINK logistic output: A1 is the tested allele and OR is relative to A1; the file gives OR, so BETA = log(OR).
      # Effective N from the README: 109,548 cases and 277,440 controls.
      cols = c(SNP = "RSID_UKB", A1 = "A1", A2 = "A2", BETA = "OR", P = "P", FRQ = "MAF", INFO = "INFO_UKB"),
      args = list(beta_transform = log, n_value = round(neff_cc(109548, 277440)))),
    validation = c(F5_INSOMNIA = "FinnGen insomnia")),
  DEPRESSION = list(
    fibro = list(name = "FM_LDECODE", file = "phase2_pleiotropy/data/fibro/GCST90838610.tsv"),
    exposure = list(
      name = "MDD", label = "Depression (PGC, no UKB / 23andMe)", file = mdd_file,
      # PGC daner format: A1 is the effect allele, OR relative to A1; Neff_half is half the effective N, so N = 2 * Neff_half.
      cols = c(SNP = "SNP", A1 = "A1", A2 = "A2", BETA = "OR", P = "P", FRQ = mdd_frq, INFO = "INFO", N = "Neff_half"),
      args = list(beta_transform = log, n_scale = 2)),
    validation = c(F5_DEPRESSIO = "FinnGen depression"))
)

prepare_if_missing <- function(src, dst, cols, extra_args = list()) {
  if (!file.exists(dst)) do.call(prepare_sumstats, c(list(src, dst, cols = cols, hm3_snps = hm3_snps), extra_args))
  dst
}
munge_if_missing <- function(prepared) {      # prepared: named vector name -> prepared file
  todo <- names(prepared)[!file.exists(file.path(munge_dir, paste0(names(prepared), ".sumstats.gz")))]
  if (length(todo) == 0) return(invisible())
  old_wd <- setwd(munge_dir)
  tryCatch(
    munge(files = normalizePath(file.path(old_wd, unname(prepared[todo]))),
          hm3 = normalizePath(file.path(old_wd, hm3_file)), trait.names = todo),
    finally = setwd(old_wd))
}

all_res <- list()
for (g in names(groups)) {
  gr <- groups[[g]]
  if (!file.exists(gr$fibro$file)) stop("Missing ", gr$fibro$file, " (download it and check its md5 first)")
  fm_prep  <- prepare_if_missing(gr$fibro$file, file.path(munge_dir, paste0(gr$fibro$name, "_prepared.txt")), fibro_cols)
  exp_prep <- prepare_if_missing(gr$exposure$file, file.path(munge_dir, paste0(gr$exposure$name, "_prepared.txt")),
                                 gr$exposure$cols, gr$exposure$args)
  prepped <- setNames(c(fm_prep, exp_prep), c(gr$fibro$name, gr$exposure$name))
  munge_if_missing(prepped)

  val <- names(gr$validation)
  traits <- c(gr$fibro$name, gr$exposure$name, val)
  sumstats <- normalizePath(file.path(munge_dir, paste0(traits, ".sumstats.gz")))   # FinnGen files were munged in milestone 2
  k <- length(traits)
  ld_out <- ldsc(traits = sumstats, sample.prev = rep(NA, k), population.prev = rep(NA, k),
                 ld = ld_dir, wld = ld_dir, trait.names = traits, stand = TRUE)

  res <- rg_table(ld_out, traits, ref = 1)
  res$cross_trait_intercept <- cross_trait_intercepts(ld_out, ref = 1)
  res$group <- g
  res$role <- ifelse(res$trait == gr$exposure$name, "exposure", "validation trait (shares FinnGen participants with the fibromyalgia file)")
  all_res[[g]] <- res

  rg_val <- ld_out$S_Stand[2, 3:k]
  cat(sprintf("\n[%s] IMPORT CHECK: correlation of %s with %s = %.3f (should be strongly positive; a value near 0 or negative means the effect allele is reversed)\n",
              g, gr$exposure$name, paste(val, collapse = ", "), rg_val[1]))
}
out <- do.call(rbind, all_res)
write.csv(out, file.path(res_dir, "genetic_correlations_insomnia_depression.csv"), row.names = FALSE)
print(out[, c("group", "trait", "rg", "se", "p", "cross_trait_intercept", "h2_trait", "role")], digits = 3)
