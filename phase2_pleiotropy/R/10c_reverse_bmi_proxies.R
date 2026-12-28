# Proxy instruments for reverse MR, fibromyalgia -> BMI.
# ANALYSIS_PLAN.md: "proxies are added only if more than 15% of instruments are absent from the outcome file."
# Only 3 of 12 fibromyalgia instruments are present in the BMI (Yengo 2018) file, so proxies are added for BMI only.
# Proxy rule: r2 >= 0.8 with the missing instrument in the 1000 Genomes EUR panel, within 500 kb, present in the BMI file,
# non-palindromic; the closest-to-1 r2 is chosen. The proxy takes the effect allele that is in phase with the instrument's
# effect allele, and keeps the instrument's effect size and standard error.
#
# Two stages. Set STAGE before sourcing, from the project root:
#   STAGE <- "prepare": lists the missing instruments and prints WSL commands (LD of each with neighbours)
#   STAGE <- "collect": picks proxies and writes data/clump/instruments_FMBMI.csv (used by 10b_reverse_mr.R)

if (!exists("STAGE") || !STAGE %in% c("prepare", "collect")) stop('Set STAGE <- "prepare" or STAGE <- "collect" first.')
source("phase2_pleiotropy/R/helpers.R")
exp_dir   <- "phase2_pleiotropy/data/exposures"
clump_dir <- "phase2_pleiotropy/data/clump"
bmi_f     <- file.path(exp_dir, "Meta-analysis_Locke_et_al+UKBiobank_2018_UPDATED.txt.gz")
R2_MIN    <- 0.8

# Core logic: for each missing instrument pick the best proxy and return instrument rows re-expressed on the proxy.
#   inst: instruments (SNP, A1 effect allele, A2, BETA, SE, P, FRQ, N); ld: PLINK --r output (SNP_A, SNP_B, R);
#   bim: reference alleles (SNP, A1, A2; PLINK's coding); avail: SNPs in the outcome file
find_proxies <- function(inst, ld, bim, avail, r2_min = R2_MIN) {
  pal <- function(a, b) paste0(a, b) %in% c("AT", "TA", "CG", "GC")
  out <- list()
  for (s in inst$SNP) {
    i <- inst[SNP == s]; bi <- bim[SNP == s]
    if (nrow(bi) != 1) next
    cand <- ld[SNP_A == s & SNP_B != s & SNP_B %in% avail & R^2 >= r2_min]
    cand <- merge(cand, bim[, .(SNP_B = SNP, bA1 = A1, bA2 = A2)], by = "SNP_B")
    cand <- cand[!pal(bA1, bA2)]
    if (nrow(cand) == 0) next
    cand <- cand[which.max(R^2)]
    s_i <- if (toupper(i$A1) == bi$A1) 1 else if (toupper(i$A1) == bi$A2) -1 else NA
    if (is.na(s_i)) next
    phased <- if (cand$R * s_i > 0) cand$bA1 else cand$bA2          # proxy allele in phase with the effect allele
    other  <- if (phased == cand$bA1) cand$bA2 else cand$bA1
    out[[s]] <- data.table(SNP = cand$SNP_B, A1 = phased, A2 = other, BETA = i$BETA, SE = i$SE, P = i$P,
                           FRQ = NA_real_, N = i$N, proxy_for = s, r2 = cand$R^2)
  }
  rbindlist(out)
}

if (STAGE == "prepare") {
  inst  <- fread(file.path(clump_dir, "FMUKBO_candidates.csv"))
  cl    <- read.table(file.path(clump_dir, "FMUKBO.clumped"), header = TRUE, fill = TRUE, stringsAsFactors = FALSE)
  inst  <- inst[SNP %in% cl$SNP & (BETA / SE)^2 >= 10]
  avail <- fread(bmi_f, select = "SNP")$SNP
  miss  <- inst[!SNP %in% avail]
  message(sprintf("%d of %d fibromyalgia instruments are absent from the BMI file (%.0f%%)", nrow(miss), nrow(inst), 100 * nrow(miss) / nrow(inst)))
  writeLines(miss$SNP, file.path(clump_dir, "BMI_missing.txt"))
  wsl <- function(p) { q <- gsub("\\\\", "/", normalizePath(p)); paste0("/mnt/", tolower(substr(q, 1, 1)), substring(q, 3)) }
  cat("\nNext, run these three lines in WSL, one after the other:\n\n")
  cat(sprintf("cd %s\n", wsl(clump_dir)))
  cat("plink1.9 --bfile ~/ref_eur_rs/g1000_eur --ld-snp-list BMI_missing.txt --r --ld-window-kb 500 --ld-window 99999 --ld-window-r2 0.8 --memory 6000 --out BMI_proxies\n")
  cat("awk 'NR>1{print $3\"\\n\"$6}' BMI_proxies.ld | sort -u > BMI_proxy_ids.txt && grep -wFf BMI_proxy_ids.txt ~/ref_eur_rs/g1000_eur.bim > BMI_proxy.bim\n\n")
}

if (STAGE == "collect") {
  inst <- fread(file.path(clump_dir, "FMUKBO_candidates.csv"))
  cl   <- read.table(file.path(clump_dir, "FMUKBO.clumped"), header = TRUE, fill = TRUE, stringsAsFactors = FALSE)
  inst <- inst[SNP %in% cl$SNP & (BETA / SE)^2 >= 10]
  bmi  <- fread(bmi_f, select = c("SNP", "Tested_Allele", "Other_Allele"))
  present <- inst[SNP %in% bmi$SNP]
  miss    <- inst[!SNP %in% bmi$SNP]
  ld  <- fread(file.path(clump_dir, "BMI_proxies.ld")); ld <- ld[, .(SNP_A, SNP_B, R)]
  bim <- fread(file.path(clump_dir, "BMI_proxy.bim"), header = FALSE, select = c(2, 5, 6), col.names = c("SNP", "A1", "A2"))
  prox <- find_proxies(miss, ld, bim, avail = bmi$SNP)
  prox <- prox[!SNP %in% present$SNP]
  final <- rbind(present[, .(SNP, A1, A2, BETA, SE, P, FRQ, N, proxy_for = NA_character_, r2 = NA_real_)], prox, fill = TRUE)
  fwrite(final, file.path(clump_dir, "instruments_FMBMI.csv"))
  message(sprintf("Instruments for fibromyalgia -> BMI: %d directly present + %d proxies = %d (of %d; %d have no proxy at r2 >= %.1f)",
                  nrow(present), nrow(prox), nrow(final), nrow(inst), nrow(inst) - nrow(final), R2_MIN))
  print(prox[, .(proxy = SNP, proxy_for, r2 = round(r2, 3))])
}
