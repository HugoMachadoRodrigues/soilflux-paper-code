## Figure 5 -- the test partition (r04), for the configurations fixed on
## validation. Every seed is shown; nothing is averaged away.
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
    "monotone_phys_l4-1000_l5-1000_in_g0.01"   = "monotone, γ = 0.01",
    "monotone_phys_l4-1000_l5-1000_eq_g0.01"   = "monotone, γ = 0.01, S3 equality",
    "monotone_phys_l4-1000_l5-1000_in"         = "monotone, published weights",
    "integral_nophys_l4-1000_l5-1000_in"       = "signed integral, no physics",
    "integral_phys_l4-1000_l5-1000_in_g0.001"  = "signed integral, γ = 0.001  (selected)",
    "integral_phys_l4-1000_l5-1000_in_g0.01"   = "signed integral, γ = 0.01",
    "integral_phys_l4-1000_l5-1000_in"         = "signed integral, published weights",
    "sigmoid_nophys_l4-1000_l5-1000_in"        = "sigmoid, no physics",
    "sigmoid_phys_l4-1000_l5-1000_in"          = "sigmoid, published weights",
    "Rosetta3_H3" = "Rosetta 3  (texture + bulk density)",
    "Rosetta3_H2" = "Rosetta 3  (texture only)",
    "Rosetta1_H3" = "Rosetta 1  (texture + bulk density)",
    "Rosetta1_H2" = "Rosetta 1  (texture only)")[m]
}
t$cfg <- cfg_of(t$model)
stopifnot(!anyNA(t$cfg))
## rows grouped by the strength of the physics, strongest at the bottom
GRP <- function(cfg) ifelse(grepl("^Rosetta", cfg), "reference",
                     ifelse(grepl("published", cfg), "published weights  (γ = 1)",
                     ifelse(grepl("γ = 0.01", cfg), "γ = 0.01",
                     ifelse(grepl("equality", cfg), "γ = 0.001, S3 as equality",
                     ifelse(grepl("γ = 0.001", cfg), "γ = 0.001  (selected)", "no physics  (γ = 0)")))))
GLV <- c("no physics  (γ = 0)", "γ = 0.001  (selected)", "γ = 0.001, S3 as equality",
         "γ = 0.01", "published weights  (γ = 1)", "reference")
GC  <- setNames(unname(GCOL[c("nophys", "g0001", "eq", "g001", "g1", "rosetta")]), GLV)
off <- t[t$cfg == "sigmoid, published weights", ]
t   <- t[t$cfg != "sigmoid, published weights" & !grepl("γ = 0.01, S3", t$cfg), ]
t$grp  <- factor(GRP(t$cfg), levels = GLV)
t$head <- sub(",.*", "", sub("  \\(.*", "", as.character(t$cfg)))
t$row  <- ifelse(t$grp == "reference", as.character(t$cfg), t$head)
t$row  <- factor(t$row, levels = rev(c("monotone", "signed integral", "sigmoid",
                                       "Rosetta 3  (texture + bulk density)", "Rosetta 3  (texture only)",
                                       "Rosetta 1  (texture + bulk density)", "Rosetta 1  (texture only)")))
t$sd <- ave(seq_len(nrow(t)), paste(t$grp, t$row), FUN = seq_along)
t$n  <- ave(seq_len(nrow(t)), paste(t$grp, t$row), FUN = length)
t$yy <- as.numeric(t$row) + (t$sd - (t$n + 1) / 2) * 0.22
mn <- aggregate(R2_pooled ~ grp + row, t, mean); mn$y <- as.numeric(mn$row)
r3 <- t$R2_pooled[t$model == "Rosetta3_H3"]
XL <- c(0.45, 0.93)

pa <- ggplot(t) +
  geom_vline(xintercept = r3, colour = GCOL[["rosetta"]], linewidth = 0.35, linetype = "22") +
  geom_segment(aes(x = pmax(R2_lo, XL[1]), xend = R2_hi, y = yy, yend = yy, colour = grp),
               linewidth = 0.5, alpha = 0.55) +
  geom_point(aes(R2_pooled, yy, colour = grp), size = 1.6) +
  geom_text(data = mn, aes(x = XL[2], y = y, label = sprintf("%.3f", R2_pooled), colour = grp),
            hjust = 1, size = 2.3, family = FONT_M) +
  scale_colour_manual(values = GC) +
  facet_grid(grp ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_y_continuous(breaks = function(l) seq(ceiling(l[1]), floor(l[2])),
                     labels = function(b) levels(t$row)[b], expand = expansion(add = 0.45)) +
  scale_x_continuous(limits = XL, breaks = seq(0.5, 0.9, 0.1)) +
  labs(title = "a   Published weights cost accuracy; γ = 0.001 did not",
       subtitle = sprintf("Pooled R² on %s test observations; one point per seed, with its 95%% pedon-bootstrap interval; right: mean.\nDashed: Rosetta 3. Not shown: sigmoid head with physics, R² %.1f.",
                          format(C$test$n_obs, big.mark = ","), off$R2_pooled),
       x = "pooled R²  (test)", y = NULL) +
  theme_fig() + theme(axis.text.y = element_text(colour = PAL[["ink"]], size = 7.2),
                      panel.grid.major.y = element_blank(),
                      strip.placement = "outside",
                      strip.text.y.left = element_text(angle = 0, hjust = 1, family = FONT_S,
                                                       size = 7.4, margin = margin(r = 6)),
                      panel.spacing.y = unit(5, "pt"))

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
           pair(IG, IN,            "signed integral: γ = 0.001 − no physics"),
           pair(MG1, MN,           "monotone: γ = 0.01 − no physics"),
           pair(IG1, IN,           "signed integral: γ = 0.01 − no physics"))
P$cmp <- factor(P$cmp, levels = rev(unique(P$cmp)))
P$yy  <- as.numeric(P$cmp) + (P$seed - 2027) * 0.2
P$sig <- P$lo > 0 | P$hi < 0

P$col <- ifelse(grepl("0.01", P$cmp), GCOL[["g001"]],
          ifelse(grepl("no physics −", P$cmp), GCOL[["nophys"]], GCOL[["g0001"]]))
pb <- ggplot(P) +
  geom_vline(xintercept = 0, colour = PAL[["ink3"]], linewidth = 0.4) +
  geom_segment(aes(x = lo, xend = hi, y = yy, yend = yy, colour = I(col)), linewidth = 0.45) +
  geom_point(aes(est, yy, shape = sig, colour = I(col)), size = 1.6, fill = "white") +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21)) +
  lab(0.003, length(levels(P$cmp)) + 0.62, "first model better →", size = 2.2,
      colour = PAL[["ink2"]], hjust = 0) +
  lab(-0.003, length(levels(P$cmp)) + 0.62, "← second model better", size = 2.2,
      colour = PAL[["ink2"]], hjust = 1) +
  coord_cartesian(clip = "off") +
  scale_y_continuous(breaks = seq_along(levels(P$cmp)), labels = levels(P$cmp),
                     expand = expansion(add = c(0.5, 0.9))) +
  labs(title = "b   At every seed, γ = 0.001 matched or beat no physics",
       subtitle = "Paired differences, one row per seed, computed on the same resampled pedons. Filled: the 95% interval excludes zero.",
       x = "difference in pooled R²  (test)", y = NULL) +
  theme_fig() + theme(axis.text.y = element_text(colour = PAL[["ink"]], size = 7.2),
                      panel.grid.major.y = element_blank())

fig <- pa / pb + plot_layout(heights = c(1.9, 1)) +
  plot_annotation(caption = paste0(
    "Seeds 2026, 2027 and 2028 for each network configuration (one seed for the sigmoid head, as fixed in the protocol). Rosetta is deterministic.\n",
    "All models are scored on the same records: the test horizons for which every Rosetta variant returned parameters (477 of 479).\n",
    "Fits with physics evaluate S1 on one curve per soil (soilFlux 0.2.1, protocol amendment 4)."),
    theme = theme_fig())
save_fig(fig, "fig05_test", 7.2, 7.0)
