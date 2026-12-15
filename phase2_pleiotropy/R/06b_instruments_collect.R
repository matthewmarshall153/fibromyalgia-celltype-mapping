# Phase 2, milestone 6c: collect the clumped instruments and apply the plan's source acceptance criterion
# (at least 10 independent genome-wide-significant instruments with F >= 10). Uses only exposure data.
# Run from the project root after clump_exposures.sh.

source("phase2_pleiotropy/R/helpers.R")
clump_dir <- "phase2_pleiotropy/data/clump"
res_dir   <- "phase2_pleiotropy/results"
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

rows <- list()
for (code in c("MCP", "INS", "MDD")) {
  cand_f <- file.path(clump_dir, paste0(code, "_candidates.csv"))
  clump_f <- file.path(clump_dir, paste0(code, ".clumped"))
  if (!file.exists(clump_f)) {
    rows[[code]] <- data.frame(exposure = code, candidates = NA, clumped_loci = 0, strong_F = 0, meets_min_10 = FALSE)
    next
  }
  out <- collect_instruments(clump_f, fread(cand_f))
  fwrite(out$instruments, file.path(clump_dir, paste0("instruments_", code, ".csv")))
  rows[[code]] <- data.frame(exposure = code, candidates = out$counts[["candidates"]],
                             clumped_loci = out$counts[["clumped_loci"]], strong_F = out$counts[["strong_F"]],
                             meets_min_10 = out$counts[["strong_F"]] >= 10)
}
tab <- do.call(rbind, rows)
write.csv(tab, file.path(res_dir, "instrument_counts.csv"), row.names = FALSE)
print(tab)
cat("\nAcceptance criterion (plan): at least 10 independent genome-wide-significant instruments with F >= 10.\n")
