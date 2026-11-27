# Shared helpers for Phase 2 (reused for every trait).
library(data.table)

# Read a GWAS file, rename columns to the names GenomicSEM::munge expects, keep only
# HapMap3 SNPs, and write a clean tab-delimited file.
#   cols: named character vector, our name = column name in the file, e.g.
#         c(SNP = "rsid", A1 = "effect_allele", A2 = "other_allele", BETA = "beta",
#           P = "p_value", N = "n_eff", FRQ = "effect_allele_frequency")
#   n_value:    optional single number used for N when the file has no per-variant N
#   first_rsid: some files (e.g. FinnGen) can list several rsIDs separated by commas; keep the first
prepare_sumstats <- function(path_in, path_out, cols, hm3_snps, n_value = NULL, first_rsid = FALSE) {
  need <- unname(cols)
  dt <- fread(path_in, select = need)
  setcolorder(dt, need)
  setnames(dt, need, names(cols))
  n_raw <- nrow(dt)

  if (first_rsid) dt[, SNP := sub(",.*$", "", SNP)]
  dt[, `:=`(BETA = as.numeric(BETA), P = as.numeric(P))]
  dt <- dt[!is.na(SNP) & grepl("^rs[0-9]+$", SNP)]
  dt <- dt[is.finite(BETA) & !is.na(P) & P > 0 & P <= 1]
  dt <- dt[SNP %in% hm3_snps]
  dt[, `:=`(A1 = toupper(A1), A2 = toupper(A2))]
  dt <- dt[nchar(A1) == 1 & nchar(A2) == 1]          # single-base alleles only

  if (!is.null(n_value)) dt[, N := n_value]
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
