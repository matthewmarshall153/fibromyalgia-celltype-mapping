# Shared helpers for Phase 2 (reused for every trait).
library(data.table)

# Read a GWAS file, rename columns to the names GenomicSEM::munge expects, keep only
# HapMap3 SNPs, and write a clean tab-delimited file.
#   cols: named character vector, our name = column name in the file, e.g.
#         c(SNP = "rsid", A1 = "effect_allele", A2 = "other_allele", BETA = "beta",
#           P = "p_value", N = "n_eff", FRQ = "effect_allele_frequency")
#   n_value:    optional single number used for N when the file has no per-variant N
#   first_rsid: some files (e.g. FinnGen) can list several rsIDs separated by commas; keep the first
#   beta_transform: function applied to the effect column, e.g. `log` when the file reports odds ratios
#   info_min:   if `cols` maps an INFO column, drop variants with imputation INFO below this value
#   n_scale:    multiplier applied to a per-variant N column (e.g. 2 for PGC files that report Neff/2)
prepare_sumstats <- function(path_in, path_out, cols, hm3_snps, n_value = NULL, first_rsid = FALSE,
                             beta_transform = NULL, info_min = 0.9, n_scale = 1) {
  need <- unname(cols)
  dt <- fread(path_in, select = need)
  setcolorder(dt, need)
  setnames(dt, need, names(cols))
  n_raw <- nrow(dt)

  if (first_rsid) dt[, SNP := sub(",.*$", "", SNP)]
  dt[, `:=`(BETA = as.numeric(BETA), P = as.numeric(P))]
  if (!is.null(beta_transform)) dt[, BETA := beta_transform(BETA)]
  if ("INFO" %in% names(dt)) {
    dt <- dt[!is.na(INFO) & as.numeric(INFO) >= info_min]
    dt[, INFO := NULL]
  }
  dt <- dt[!is.na(SNP) & grepl("^rs[0-9]+$", SNP)]
  dt <- dt[is.finite(BETA) & !is.na(P) & P > 0 & P <= 1]
  dt <- dt[SNP %in% hm3_snps]
  dt[, `:=`(A1 = toupper(A1), A2 = toupper(A2))]
  dt <- dt[nchar(A1) == 1 & nchar(A2) == 1]          # single-base alleles only

  if (!is.null(n_value)) dt[, N := n_value]
  if ("N" %in% names(dt)) dt[, N := as.numeric(N) * n_scale]
  if ("N" %in% names(dt)) setorder(dt, -N) else setorder(dt, P)
  dt <- dt[!duplicated(SNP)]                          # keep the best-powered row per rsID

  if ("FRQ" %in% names(dt)) {
    dt[, MAF := pmin(as.numeric(FRQ), 1 - as.numeric(FRQ))]
    dt[, FRQ := NULL]
  }
  fwrite(dt, path_out, sep = "\t")
  message(sprintf("prepare_sumstats: %s rows read -> %s kept (HapMap3, biallelic SNPs, deduplicated)",
                  format(n_raw, big.mark = ","), format(nrow(dt), big.mark = ",")))
  invisible(list(rows_in = n_raw, rows_out = nrow(dt), path = path_out))
}

# Effective sample size of a case-control study (the size of a balanced study with equal power)
neff_cc <- function(cases, controls) 4 / (1 / cases + 1 / controls)

# Genetic correlations of every trait with trait number `ref`, from a GenomicSEM ldsc() result
# that was run with stand = TRUE. Standard errors come from the diagonal of V_Stand, filled
# column-wise into the lower triangle (the order GenomicSEM uses for vech()).
rg_table <- function(ld_out, trait_names, ref = 1) {
  S <- ld_out$S_Stand
  k <- ncol(S)
  se <- matrix(0, k, k)
  se[lower.tri(se, diag = TRUE)] <- sqrt(diag(ld_out$V_Stand))
  se <- se + t(se) - diag(diag(se))
  idx <- setdiff(seq_len(k), ref)
  out <- data.frame(trait = trait_names[idx], rg = S[idx, ref], se = se[idx, ref],
                    stringsAsFactors = FALSE)
  out$z <- out$rg / out$se
  out$p <- 2 * pnorm(-abs(out$z))
  out$ci_low <- out$rg - 1.96 * out$se
  out$ci_high <- out$rg + 1.96 * out$se
  out$h2_trait <- diag(ld_out$S)[idx]
  rownames(out) <- NULL
  out
}

# Cross-trait LD score regression intercepts between trait `ref` and every other trait.
# An intercept near 0 means no detectable sample overlap; positive values indicate shared participants.
# (GenomicSEM stores them in the off-diagonal of ld_out$I; the standard errors appear in the console log.)
cross_trait_intercepts <- function(ld_out, ref = 1) {
  I <- ld_out$I
  k <- ncol(I)
  idx <- setdiff(seq_len(k), ref)
  as.numeric(I[idx, ref])
}

# ---- Mendelian randomization helpers -----------------------------------------------------------------

# Select instruments for an exposure: SNPs on a published independent-signal list that are genome-wide
# significant in the main file and strong (F >= f_min, with F = (BETA/SE)^2).
#   cols: named vector of the main file's column names for SNP, A1, A2, BETA, SE, P, FRQ and N.
select_instruments <- function(main_file, cojo_file, cols, p_threshold = 5e-8, f_min = 10) {
  ids <- unique(fread(cojo_file, select = cols[["SNP"]])[[1]])
  ex <- fread(main_file, select = unname(cols))
  setcolorder(ex, unname(cols))
  setnames(ex, unname(cols), names(cols))
  ex <- ex[SNP %in% ids]
  n_found <- nrow(ex)
  ex <- ex[is.finite(BETA) & is.finite(SE) & SE > 0 & !is.na(P) & P < p_threshold]
  n_sig <- nrow(ex)
  ex[, Fstat := (BETA / SE)^2]
  ex <- ex[Fstat >= f_min]
  ex <- ex[!duplicated(SNP)]
  list(instruments = ex,
       counts = c(listed = length(ids), found_in_main_file = n_found,
                  genome_wide_significant = n_sig, strong_F_ge_threshold = nrow(ex)))
}

# Pull the outcome rows for a set of SNPs out of a large GWAS file (columns renamed to SNP, A1, A2, BETA, SE, P, FRQ)
extract_outcome <- function(path, snps, cols) {
  dt <- fread(path, select = unname(cols))
  setcolorder(dt, unname(cols))
  setnames(dt, unname(cols), names(cols))
  dt[SNP %in% snps & !duplicated(SNP)]
}

# The decision rule fixed in ANALYSIS_PLAN.md. `res` is TwoSampleMR::mr() output (columns method, b, pval).
# Supportive evidence needs ALL of: (1) IVW P < 0.05 / k; (2) same sign as IVW in at least two of
# MR-Egger, weighted median, weighted mode; (3) MR-Egger intercept P >= 0.05 (and assessable).
mr_decision <- function(res, egger_intercept_p, k, alpha = 0.05) {
  ivw <- res[res$method == "Inverse variance weighted", ]
  if (nrow(ivw) != 1) return(list(verdict = "inconclusive", why = "IVW estimate unavailable"))
  sens <- res[res$method %in% c("MR Egger", "Weighted median", "Weighted mode"), ]
  same_sign <- sum(sign(sens$b) == sign(ivw$b), na.rm = TRUE)
  checks <- c(
    ivw_significant       = ivw$pval < alpha / k,
    same_sign_in_two_of_3 = same_sign >= 2,
    egger_intercept_ok    = !is.na(egger_intercept_p) && egger_intercept_p >= alpha)
  list(verdict = if (all(checks)) "supportive evidence" else "inconclusive",
       checks = checks, same_sign_count = same_sign)
}

# ---- Instrument candidates and clumping ------------------------------------------------------------

# Read the genome-wide-significant, well-imputed, single-base variants of an exposure GWAS (candidates for
# LD clumping). `cols` maps SNP, A1, A2, BETA, SE, P (and optionally FRQ, INFO, N) to the file's columns.
read_candidates <- function(path, cols, p_threshold = 5e-8, info_min = 0.9, beta_transform = NULL,
                            n_value = NULL, n_scale = 1, drop_palindromic = FALSE, first_rsid = FALSE) {
  need <- unname(cols)
  dt <- fread(path, select = need)
  setcolorder(dt, need)
  setnames(dt, need, names(cols))
  dt[, `:=`(BETA = as.numeric(BETA), SE = as.numeric(SE), P = as.numeric(P))]
  if (!is.null(beta_transform)) dt[, BETA := beta_transform(BETA)]
  if (first_rsid) dt[, SNP := sub(",.*$", "", SNP)]
  dt <- dt[!is.na(P) & P < p_threshold & is.finite(BETA) & is.finite(SE) & SE > 0]
  if ("INFO" %in% names(dt)) {
    dt <- dt[!is.na(INFO) & as.numeric(INFO) >= info_min]
    dt[, INFO := NULL]
  }
  dt <- dt[grepl("^rs[0-9]+$", SNP)]
  dt[, `:=`(A1 = toupper(A1), A2 = toupper(A2))]
  dt <- dt[nchar(A1) == 1 & nchar(A2) == 1]
  if (drop_palindromic)
    dt <- dt[!((A1 == "A" & A2 == "T") | (A1 == "T" & A2 == "A") | (A1 == "C" & A2 == "G") | (A1 == "G" & A2 == "C"))]
  if (!is.null(n_value)) dt[, N := n_value]
  if ("N" %in% names(dt)) dt[, N := as.numeric(N) * n_scale]
  setorder(dt, P)
  dt[!duplicated(SNP)]
}

# Combine a PLINK --clump result with the candidates: index SNPs that are strong (F >= f_min)
collect_instruments <- function(clumped_file, candidates, f_min = 10) {
  cl <- read.table(clumped_file, header = TRUE, stringsAsFactors = FALSE, fill = TRUE)
  inst <- candidates[SNP %in% cl$SNP]
  inst[, Fstat := (BETA / SE)^2]
  list(instruments = inst[Fstat >= f_min],
       counts = c(candidates = nrow(candidates), clumped_loci = nrow(cl), strong_F = sum(inst$Fstat >= f_min)))
}
