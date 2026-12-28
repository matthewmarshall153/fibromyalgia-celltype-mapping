# forest plots of the MR results (static figures, PNG).
#   Figure 1: forward MR, exposure -> fibromyalgia (IVW primary, three sensitivity estimators)
#   Figure 2: reverse MR, fibromyalgia -> exposure (secondary)
#   Figure 3: multivariable MR against the univariable IVW estimates
# Reads the CSV files written by 06, 07, 08b, 10b and 08b; run from the project root.
# Scales differ between exposures (per extra pain site, per unit of BMI, per log-odds), so each panel has its own axis.

suppressPackageStartupMessages({library(ggplot2); library(data.table)})
res_dir <- "phase2_pleiotropy/results"
fig_dir <- "phase2_pleiotropy/figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# Design: estimator identity is carried by shape and label, not colour alone; the primary (IVW) estimate is the one coloured mark.
ink <- "#1f2328"; muted <- "#6b7280"; grid <- "#e5e7eb"; accent <- "#2a5db0"
method_levels <- c("Inverse variance weighted", "Weighted median", "Weighted mode", "MR Egger")
method_labels <- c("IVW (primary)", "Weighted median", "Weighted mode", "MR-Egger")
shapes <- c("IVW (primary)" = 16, "Weighted median" = 17, "Weighted mode" = 15, "MR-Egger" = 18)
theme_fp <- theme_minimal(base_size = 11) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = grid, linewidth = 0.3),
        strip.text = element_text(face = "bold", hjust = 0, colour = ink), axis.title.y = element_blank(),
        axis.text = element_text(colour = ink), legend.position = "none",
        plot.title = element_text(face = "bold", colour = ink), plot.subtitle = element_text(colour = muted),
        plot.title.position = "plot", plot.caption.position = "plot", plot.caption = element_text(colour = muted, hjust = 0),
        plot.background = element_rect(fill = "white", colour = NA))

read_set <- function(pattern_fun, codes, labels) {
  rbindlist(Map(function(code, lab) {
    d <- fread(pattern_fun(code)); d[, panel := lab]; d
  }, codes, labels), fill = TRUE)
}
prep <- function(d) {
  d <- d[method %in% method_levels]
  d[, `:=`(method = factor(method, method_levels, method_labels), lo = b - 1.96 * se, hi = b + 1.96 * se)]
  d[, y := factor(method, rev(method_labels))]
  d
}
forest <- function(d, title, subtitle, xlab, file, sig_note = NULL) {
  n_ivw <- d[method == "IVW (primary)", .(panel = as.character(panel), n_ivw = nsnp)]
  d <- merge(d[, panel := as.character(panel)], n_ivw, by = "panel")
  d[, plabel := sprintf("%s (IVW: %d SNPs)", panel, n_ivw)]
  d[, plabel := factor(plabel, unique(plabel[order(match(panel, labels))]))]
  p <- ggplot(d, aes(x = b, y = y)) +
    geom_vline(xintercept = 0, colour = muted, linewidth = 0.4) +
    geom_linerange(aes(xmin = lo, xmax = hi, colour = method == "IVW (primary)"), orientation = "y", linewidth = 0.7) +
    geom_point(aes(shape = method, colour = method == "IVW (primary)"), size = 2.6) +
    scale_colour_manual(values = c(`TRUE` = accent, `FALSE` = muted)) + scale_shape_manual(values = shapes) +
    facet_wrap(~ plabel, scales = "free_x", ncol = 2) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.05))) +
    labs(title = title, subtitle = subtitle, x = xlab, caption = sig_note) + theme_fp
  ggsave(file.path(fig_dir, file), p, width = 9, height = 6.2, dpi = 200)
  invisible(p)
}

codes  <- c("bmi", "mcp", "ins", "fgd")
labels <- c("Body mass index", "Multisite chronic pain", "Insomnia", "Depression (FinnGen)")

fwd <- prep(read_set(function(c) file.path(res_dir, sprintf("mr_%s_estimates.csv", c)), codes, labels))
fwd[, panel := factor(panel, labels)]
forest(fwd, "Exposure -> fibromyalgia (forward MR)", "Estimate with 95% CI; fibromyalgia files exclude the exposure GWAS cohorts",
       "Log odds of fibromyalgia per unit of exposure (units differ between panels)", "fig1_forward_mr.png",
       "Decision rule (frozen in plan-v1): IVW P < 0.0125, same sign in 2 of 3 sensitivity estimators, Egger intercept P >= 0.05.")

rev <- prep(read_set(function(c) file.path(res_dir, sprintf("reverse_mr_%s_estimates.csv", c)), codes, labels))
rev[, panel := factor(panel, labels)]
forest(rev, "Fibromyalgia -> exposure (reverse MR, secondary)", "Few instruments (BMI: 8 incl. 5 proxies; others 9-11); heterogeneity is large for BMI and pain",
       "Effect on the exposure per log-odds of fibromyalgia liability", "fig2_reverse_mr.png")

mv <- fread(file.path(res_dir, "mvmr_bmi_mcp_ins.csv"))
uv <- fwd[method == "IVW (primary)" & panel %in% c("Body mass index", "Multisite chronic pain", "Insomnia"),
          .(exposure = as.character(panel), b, se, model = "Univariable IVW")]
mvd <- mv[, .(exposure, b, se, model = "Multivariable IVW")]
both <- rbind(uv, mvd)
both[, `:=`(lo = b - 1.96 * se, hi = b + 1.96 * se, model = factor(model, c("Univariable IVW", "Multivariable IVW")))]
both[, ymodel := factor(model, rev(levels(model)))]
p3 <- ggplot(both, aes(x = b, y = ymodel)) +
  geom_vline(xintercept = 0, colour = muted, linewidth = 0.4) +
  geom_linerange(aes(xmin = lo, xmax = hi, colour = model), orientation = "y", linewidth = 0.7) +
  geom_point(aes(colour = model, shape = model), size = 2.8) +
  scale_colour_manual(values = c(`Univariable IVW` = muted, `Multivariable IVW` = accent)) +
  scale_shape_manual(values = c(`Univariable IVW` = 16, `Multivariable IVW` = 15)) +
  facet_wrap(~ exposure, scales = "free_x", ncol = 1) +
  labs(title = "Does the effect survive conditioning on the other exposures?",
       subtitle = "BMI, multisite pain and insomnia against fibromyalgia (leave-UK-Biobank-out)",
       x = "Log odds of fibromyalgia per unit of exposure",
       caption = "Conditional F: BMI 11.7, pain 3.1, insomnia 2.3. Weak for pain and insomnia: read as which exposures keep a signal, not as effect sizes.") + theme_fp
ggsave(file.path(fig_dir, "fig3_multivariable_mr.png"), p3, width = 8, height = 6.5, dpi = 200)
message("Figures written to ", fig_dir)
