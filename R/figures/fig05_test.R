## Figure 5 -- the test partition, scored once (r04), for the configurations
## fixed on validation. Every seed is shown; nothing is averaged away.
##
## (a) pooled R2 with the 95% pedon-bootstrap interval, per fitted seed.
## (b) paired differences, computed inside each bootstrap resample (the same
##     pedons for both models), so the interval is for the difference itself.
source("_design.R")
suppressPackageStartupMessages(library(patchwork))

C  <- readRDS("cache.rds")
t  <- C$test$table
bt <- C$test$boot_R2

cfg_of <- function(m) {
  m <- sub("_s20[0-9]{2}$", "", m)
  c("monotone_nophys_l4-1000_l5-1000_in"       = "monotone, no physics",
    "monotone_phys_l4-1000_l5-1000_in_g0.001"  = "monotone, γ = 0.001  (selected)",
    "monotone_phys_l4-1000_l5-1000_eq_g0.001"  = "monotone, γ = 0.001, S3 equality",
    "monotone_phys_l4-1000_l5-1000_in_g0.01"   = "monotone, γ = 0.01  (first reading)",
    "monotone_phys_l4-1000_l5-1000_eq_g0.01"   = "monotone, γ = 0.01, S3 equality",
    "monotone_phys_l4-1000_l5-1000_in"         = "monotone, published weights",
    "integral_nophys_l4-1000_l5-1000_in"       = "integral, no physics",
    "integral_phys_l4-1000_l5-1000_in_g0.001"  = "integral, γ = 0.001  (selected)",
    "integral_phys_l4-1000_l5-1000_in_g0.01"   = "integral, γ = 0.01  (first reading)",
    "integral_phys_l4-1000_l5-1000_in"         = "integral, published weights",
    "sigmoid_nophys_l4-1000_l5-1000_in"        = "sigmoid, no physics",
    "sigmoid_phys_l4-1000_l5-1000_in"          = "sigmoid, published weights",
    "Rosetta3_H3" = "Rosetta 3  (texture + bulk density)",
    "Rosetta3_H2" = "Rosetta 3  (texture only)",
    "Rosetta1_H3" = "Rosetta 1  (texture + bulk density)",
    "Rosetta1_H2" = "Rosetta 1  (texture only)")[m]
}
t$cfg <- cfg_of(t$model)
stopifnot(!anyNA(t$cfg))
ORDER <- c("Rosetta 1  (texture only)", "Rosetta 1  (texture + bulk density)",
           "Rosetta 3  (texture only)", "Rosetta 3  (texture + bulk density)",
           "integral, published weights", "monotone, published weights",
           "monotone, γ = 0.01, S3 equality",
           "integral, γ = 0.01  (first reading)", "monotone, γ = 0.01  (first reading)",
           "monotone, γ = 0.001, S3 equality",
           "integral, γ = 0.001  (selected)", "monotone, γ = 0.001  (selected)",
           "sigmoid, no physics", "integral, no physics", "monotone, no physics")
off <- t[t$cfg == "sigmoid, published weights", ]
t   <- t[t$cfg %in% ORDER, ]
t$cfg <- factor(t$cfg, levels = ORDER)
t$kind <- ifelse(grepl("^Rosetta", t$cfg), "ref",
          ifelse(grepl("published", t$cfg), "collapsed",
          ifelse(grepl("no physics", t$cfg), "none", "phys")))
KC <- c(ref = PAL[["ink3"]], collapsed = PAL[["flag"]], none = PAL[["ink"]], phys = PAL[["hard"]])
t$sd <- ave(seq_len(nrow(t)), t$cfg, FUN = seq_along)          # seed index per row
t$yy <- as.numeric(t$cfg) + (t$sd - 2) * 0.17 * (t$kind != "ref")
mn <- aggregate(R2_pooled ~ cfg + kind, t, mean); mn$y <- as.numeric(mn$cfg)
r3 <- t$R2_pooled[t$model == "Rosetta3_H3"]

pa <- ggplot(t) +
  geom_vline(xintercept = r3, colour = PAL[["ink3"]], linewidth = 0.35, linetype = "22") +
  geom_segment(aes(x = R2_lo, xend = R2_hi, y = yy, yend = yy, colour = kind),
               linewidth = 0.45, alpha = 0.7) +
  geom_point(aes(R2_pooled, yy, colour = kind), size = 1.5) +
  geom_text(data = mn, aes(x = 0.98, y = y, label = sprintf("%.3f", R2_pooled)),
            hjust = 1, size = 2.2, family = FONT_M, colour = PAL[["ink2"]]) +
  scale_colour_manual(values = KC) +
  scale_y_continuous(breaks = seq_along(ORDER), labels = ORDER, expand = expansion(add = 0.6)) +
  scale_x_continuous(limits = c(0.15, 0.98), breaks = seq(0.2, 0.9, 0.1)) +
  lab(0.98, length(ORDER) + 0.75, "mean", size = 2.1, colour = PAL[["ink3"]], hjust = 1) +
  labs(title = "a   Test accuracy, every seed",
       subtitle = sprintf("Pooled R² on %s test observations, 95%% pedon-bootstrap interval. Not shown: sigmoid with physics, R² %.1f.",
                          format(C$test$n_obs, big.mark = ","), off$R2_pooled),
       x = "pooled R²  (test)", y = NULL) +
  theme_fig() + theme(axis.text.y = element_text(colour = PAL[["ink"]], size = 7.2),
                      panel.grid.major.y = element_blank())

# --------------------------------------------------- (b) paired differences
pair <- function(a, b, lbl) do.call(rbind, lapply(2026:2028, function(s) {
  ia <- sprintf(a, s); ib <- if (grepl("%d", b)) sprintf(b, s) else b
  d  <- bt[ia, ] - bt[ib, ]
  data.frame(cmp = lbl, seed = s, est = t$R2_pooled[t$model == ia] - t$R2_pooled[t$model == ib],
             lo = quantile(d, 0.025), hi = quantile(d, 0.975))
}))
MN <- "monotone_nophys_l4-1000_l5-1000_in_s%d"
MG <- "monotone_phys_l4-1000_l5-1000_in_g0.001_s%d"
MG1 <- "monotone_phys_l4-1000_l5-1000_in_g0.01_s%d"
IN <- "integral_nophys_l4-1000_l5-1000_in_s%d"
IG <- "integral_phys_l4-1000_l5-1000_in_g0.001_s%d"
IG1 <- "integral_phys_l4-1000_l5-1000_in_g0.01_s%d"
P <- rbind(pair(MN, "Rosetta3_H3", "monotone, no physics − Rosetta 3"),
           pair(MG, "Rosetta3_H3", "monotone, γ = 0.001 − Rosetta 3"),
           pair(MG, MN,            "monotone: γ = 0.001 − no physics"),
           pair(IG, IN,            "integral: γ = 0.001 − no physics"),
           pair(MG1, MN,           "monotone: γ = 0.01 − no physics"),
           pair(IG1, IN,           "integral: γ = 0.01 − no physics"))
P$cmp <- factor(P$cmp, levels = rev(unique(P$cmp)))
P$yy  <- as.numeric(P$cmp) + (P$seed - 2027) * 0.2
P$sig <- P$lo > 0 | P$hi < 0

pb <- ggplot(P) +
  geom_vline(xintercept = 0, colour = PAL[["ink3"]], linewidth = 0.4) +
  geom_segment(aes(x = lo, xend = hi, y = yy, yend = yy), colour = PAL[["hard"]], linewidth = 0.45) +
  geom_point(aes(est, yy, shape = sig), colour = PAL[["hard"]], size = 1.6, fill = "white") +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21)) +
  scale_y_continuous(breaks = seq_along(levels(P$cmp)), labels = levels(P$cmp),
                     expand = expansion(add = 0.5)) +
  labs(title = "b   Differences, seed by seed",
       subtitle = "Same resampled pedons for both models. Filled: interval excludes zero.",
       x = "difference in pooled R²  (test)", y = NULL) +
  theme_fig() + theme(axis.text.y = element_text(colour = PAL[["ink"]], size = 7.2),
                      panel.grid.major.y = element_blank())

fig <- pa / pb + plot_layout(heights = c(1.75, 1)) +
  plot_annotation(caption = paste0(
    "Seeds 2026, 2027 and 2028 for each network configuration (one seed for the sigmoid head, as fixed in the protocol). Rosetta is deterministic.\n",
    "All models are scored on the same records: the test horizons for which every Rosetta variant returned parameters (477 of 479). γ = 0.01 was\n",
    "selected first and scored once; the grid was then extended to 0.001 (amendment 3), which moved the selection, and the new fits were scored after."),
    theme = theme_fig())
save_fig(fig, "fig05_test", 7.2, 6.6)
