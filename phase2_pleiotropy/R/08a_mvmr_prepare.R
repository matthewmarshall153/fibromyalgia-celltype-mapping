# Multivariable MR (MVMR) of BMI + multisite chronic pain + insomnia on fibromyalgia.
# Step 1 of 2: pool the three exposures' instruments and prepare LD pruning of the union
# (BMI and pain instruments can sit in the same LD block, so the union must be pruned before MVMR).
# Outcome for the whole model: GCST90838615 (European, leave-UK-Biobank-out), which shares no participants with
# any of the three exposure GWASs. Depression (FinnGen) cannot enter this model: no fibromyalgia file excludes
# both UK Biobank and FinnGen, so it stays a univariable result (see ANALYSIS_PLAN.md, clarifications).
# Run from the project root. Uses exposure data only.

source("phase2_pleiotropy/R/helpers.R")
exp_dir   <- "phase2_pleiotropy/data/exposures"
clump_dir <- "phase2_pleiotropy/data/clump"

bmi <- select_instruments(
  file.path(exp_dir, "Meta-analysis_Locke_et_al+UKBiobank_2018_UPDATED.txt.gz"),
  list.files(exp_dir, pattern = "COJO.*\\.gz$", full.names = TRUE)[1],
  cols = c(SNP = "SNP", A1 = "Tested_Allele", A2 = "Other_Allele", BETA = "BETA", SE = "SE",
           P = "P", FRQ = "Freq_Tested_Allele_in_HRS", N = "N"))$instruments
mcp <- fread(file.path(clump_dir, "instruments_MCP.csv"))
ins <- fread(file.path(clump_dir, "instruments_INS.csv"))

u <- rbind(bmi[, .(SNP, P, src = "BMI")], mcp[, .(SNP, P, src = "MCP")], ins[, .(SNP, P, src = "INS")])
u <- u[, .(P = min(P), sources = paste(sort(unique(src)), collapse = "+")), by = SNP]
setorder(u, P)
fwrite(u[, .(SNP, P)], file.path(clump_dir, "MVMR_for_clump.txt"), sep = "\t")
fwrite(u, file.path(clump_dir, "MVMR_union_snps.csv"))
message(sprintf("Union of instruments: %d SNPs (BMI %d, MCP %d, INS %d)", nrow(u), nrow(bmi), nrow(mcp), nrow(ins)))

wsl <- function(p) { q <- gsub("\\\\", "/", normalizePath(p)); paste0("/mnt/", tolower(substr(q, 1, 1)), substring(q, 3)) }
cat("\nNext, run this in WSL (one line):\n\n")
cat(sprintf(paste0("cd %s && plink1.9 --bfile ~/ref_eur_rs/g1000_eur --clump MVMR_for_clump.txt --clump-p1 5e-8 ",
                   "--clump-p2 1 --clump-r2 0.001 --clump-kb 10000 --clump-snp-field SNP --clump-field P ",
                   "--memory 6000 --out MVMR\n\n"), wsl(clump_dir)))
