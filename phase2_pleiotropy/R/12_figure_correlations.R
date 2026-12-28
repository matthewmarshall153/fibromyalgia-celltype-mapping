# Phase 2, milestone 12: one forest plot of every genetic correlation with fibromyalgia.
# Reads the CSV files written by 02, 03 and 04; run from the project root. No new analysis.

suppressPackageStartupMessages({library(ggplot2); library(data.table)})
res_dir <- "phase2_pleiotropy/results"
fig_dir <- "phase2_pleiotropy/figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

fg  <- fread(file.path(res_dir, "genetic_correlations_finngen.csv"))
ukb <- fread(file.path(res_dir, "genetic_correlations_ukb.csv"))
oth <- fread(file.path(res_dir, "genetic_correlations_insomnia_depression.csv"))[role == "exposure"]
oth[, label := c(INS = "Insomnia", MDD = "Depression")[trait]]
oth[, source := c(INS = "UK Biobank", MDD = "PGC")[trait]]
ukb[, source := c(MCP = "UK Biobank", BMI = "GIANT + UK Biobank")[trait]]
fg[, source := "FinnGen"]

keep <- c("label", "source", "rg", "ci_low", "ci_high", "paper_rg")
d <- rbindlist(list(fg, ukb, oth), fill = TRUE)[, ..keep]
d[, name := sprintf("%s (%s)", label, source)]
d[, name := factor(name, levels = name[order(rg)])]

ink <- "#1f2328"; muted <- "#6b7280"; grid <- "#e5e7eb"; accent <- "#2a5db0"
p <- ggplot(d, aes(y = name)) +
  geom_vline(xintercept = 0, colour = muted, linewidth = 0.4) +
  geom_linerange(aes(xmin = ci_low, xmax = ci_high), orientation = "y", colour = accent, linewidth = 0.7) +
  geom_point(aes(x = rg, shape = "This analysis", colour = "This analysis"), size = 2.8) +
  geom_point(data = d[!is.na(paper_rg)], aes(x = paper_rg, shape = "Source paper", colour = "Source paper"), size = 3) +
  scale_shape_manual(name = NULL, values = c("This analysis" = 16, "Source paper" = 5)) +
  scale_colour_manual(name = NULL, values = c("This analysis" = accent, "Source paper" = ink)) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(title = "Genetic correlation with fibromyalgia",
       subtitle = "LD score regression, 95% CI; fibromyalgia files exclude the matching cohort",
       x = "Genetic correlation (rg)", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = grid, linewidth = 0.3),
        axis.text = element_text(colour = ink), legend.position = "bottom",
        plot.title = element_text(face = "bold", colour = ink), plot.subtitle = element_text(colour = muted),
        plot.title.position = "plot", plot.background = element_rect(fill = "white", colour = NA))
ggsave(file.path(fig_dir, "fig0_genetic_correlations.png"), p, width = 8, height = 4.8, dpi = 200)
message("Figure written to ", fig_dir)
