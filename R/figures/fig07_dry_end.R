## Figure 7 -- the dry end against external measurements (r06, amendment 3c).
##
## Hohenbrink et al. (2023), GFZ Data Services, CC BY 4.0: 429 samples, mostly
## from Germany and Luxembourg,
## dewpoint (WP4C) water contents at pF 4.2-6.3, none of it seen in training.
## (a) measured against predicted at every dry-end point, seed-2026 fits.
## (b) RMSE by suction band, every seed, with the same soils' HYPROP curve at
##     the NCSS suctions (pF <= 3.8) as the reference for how well the models
##     transfer to these soils where they were trained.
## Reads dry_end_results.rds from PTF_LDM_DIR/models (written by r06).
source("_design.R")
suppressPackageStartupMessages(library(patchwork))

X   <- readRDS(file.path(MOD, "dry_end_results.rds"))
D   <- X$dry

MODS <- c("monotone_nophys_l4-1000_l5-1000_in"      = "no physics",
          "clip"                                    = "no physics, clipped at 0",
          "monotone_phys_l4-1000_l5-1000_in_g0.001" = "γ = 0.001 (selected)",
          "monotone_phys_l4-1000_l5-1000_in_g0.01"  = "γ = 0.01",
          "monotone_phys_l4-1000_l5-1000_in"        = "published weights",
          "Rosetta3_H3"                             = "Rosetta 3")
MC <- setNames(unname(GCOL[c("nophys", "clip", "g0001", "g001", "g1", "rosetta")]), MODS)
LT <- setNames(c("solid", "22", "solid", "solid", "solid", "solid"), MODS)
NP <- names(MODS)[1]
SEEDS <- 2026:2028

## predictions per model and seed, the clipped control built from the fits
## without physics; every score below is recomputed from these and checked
## against r06's table
preds <- function(k, s, what = "pred_dry") {
  if (k == "Rosetta3_H3") return(X[[what]][[k]])
  if (k == "clip") return(pmax(X[[what]][[sprintf("%s_s%d", NP, s)]], 0))
  X[[what]][[sprintf("%s_s%d", k, s)]]
}
rmse <- function(p, o) sqrt(mean((p - o)^2))
BANDS <- c("(4.2,5]" = "4.2–5", "(5,5.5]" = "5–5.5", "(5.5,6.3]" = "5.5–6.3")
GL <- c("1.8–3.7\n(training\nsuctions)", unname(BANDS))
sc <- do.call(rbind, lapply(names(MODS), function(k) {
  ss <- if (k == "Rosetta3_H3") NA else SEEDS
  do.call(rbind, lapply(ss, function(s) {
    pd <- preds(k, s); pw <- preds(k, s, "pred_wet")
    rbind(data.frame(cfg = MODS[[k]], seed = s, grp = GL[1], RMSE = rmse(pw, X$wet$theta)),
          data.frame(cfg = MODS[[k]], seed = s, grp = unname(BANDS),
                     RMSE = sapply(names(BANDS), function(b) rmse(pd[D$band == b], D$theta[D$band == b]))),
          data.frame(cfg = MODS[[k]], seed = s, grp = "all", RMSE = rmse(pd, D$theta)))
  }))
}))
tt <- X$table
chk <- function(k, band, set = "dry_primary") {
  ids <- if (k == "Rosetta3_H3") k else sprintf("%s_s%d", k, SEEDS)
  mean(tt$RMSE[tt$model %in% ids & tt$set == set & tt$band == band])
}
for (k in setdiff(names(MODS), "clip")) {
  stopifnot(isTRUE(all.equal(mean(sc$RMSE[sc$cfg == MODS[[k]] & sc$grp == "all"]), chk(k, "all"))),
            isTRUE(all.equal(mean(sc$RMSE[sc$cfg == MODS[[k]] & sc$grp == GL[1]]), chk(k, "all", "wet_reference"))))
}
sc$cfg <- factor(sc$cfg, levels = MODS)

# ------------------------------------------------------------ (a) scatter
MA <- MODS[c(NP, "monotone_phys_l4-1000_l5-1000_in_g0.001", "monotone_phys_l4-1000_l5-1000_in", "Rosetta3_H3")]
a <- do.call(rbind, lapply(names(MA), function(k)
  data.frame(model = MODS[[k]], obs = D$theta, pred = preds(k, 2026))))
a$model <- factor(a$model, levels = MA)
st <- do.call(rbind, lapply(split(a, a$model), function(z)
  data.frame(model = z$model[1],
             txt = sprintf("RMSE %.3f\nbias %+.3f\nbelow 0: %.0f%%",
                           rmse(z$pred, z$obs), mean(z$pred - z$obs), 100 * mean(z$pred < 0)))))
LIM <- c(-0.3, 0.45)
stopifnot(all(a$pred >= LIM[1] & a$pred <= LIM[2]))   # nothing drawn off-scale

pa <- ggplot(a, aes(obs, pred)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0,
           fill = PAL[["flag"]], alpha = 0.06) +
  geom_abline(slope = 1, intercept = 0, colour = PAL[["ink3"]], linewidth = 0.35) +
  geom_hline(yintercept = 0, colour = PAL[["rule"]], linewidth = 0.35) +
  geom_point(aes(colour = model), size = 0.45, alpha = 0.45, stroke = 0) +
  geom_text(data = st, aes(x = 0.012, y = 0.445, label = txt), inherit.aes = FALSE,
            hjust = 0, vjust = 1, size = 2.05, family = FONT, colour = PAL[["ink2"]],
            lineheight = 1.1) +
  scale_colour_manual(values = MC) +
  scale_x_continuous(limits = c(0, 0.26), breaks = seq(0, 0.25, 0.1)) +
  scale_y_continuous(limits = LIM, breaks = round(seq(-0.3, 0.4, 0.1), 1),
                     labels = function(x) sub("^-", "−", sprintf("%.1f", x))) +
  facet_wrap(~ model, nrow = 1) +
  coord_cartesian(clip = "off") +
  lab(0.255, 0.235, "1:1", size = 2.0, colour = PAL[["ink3"]], hjust = 1, vjust = 1) +
  labs(title = "a   Without physics, many dry-end predictions are negative",
       subtitle = sprintf("All %s dewpoint measurements drier than pF 4.2, on %d external samples; networks: seed 2026. Tinted: θ < 0, impossible.",
                          format(nrow(D), big.mark = ","), length(unique(D$Sample_ID))),
       x = expression(measured~theta~(m^3~m^-3)), y = expression(predicted~theta~(m^3~m^-3))) +
  theme_fig() + theme(panel.spacing = unit(10, "pt"), strip.text = element_text(family = FONT_S))

# ------------------------------------------------------- (b) RMSE by band
t <- sc[sc$grp != "all", ]
t$x <- match(t$grp, GL); stopifnot(!anyNA(t$x))
mb <- aggregate(RMSE ~ cfg + x, t, mean)
lastp <- mb[mb$x == 4, ]
o <- order(lastp$RMSE); yy <- lastp$RMSE[o]
for (i in seq_along(yy)[-1]) yy[i] <- max(yy[i], yy[i - 1] + 0.0085)
lastp$y[o] <- yy

pb <- ggplot(t, aes(x, RMSE, colour = cfg)) +
  annotate("rect", xmin = 1.5, xmax = 4.4, ymin = -Inf, ymax = Inf, fill = PAL[["panel"]]) +
  lab(2.95, 0.131, "drier than any measurement used in training", size = 2.1,
      colour = PAL[["ink2"]]) +
  geom_line(data = mb, aes(group = cfg, linetype = cfg), linewidth = 0.6) +
  geom_point(size = 1.2, alpha = 0.7) +
  geom_text(data = lastp, aes(x = 4.5, y = y, label = cfg), hjust = 0, size = 2.15,
            family = FONT_M, show.legend = FALSE) +
  scale_colour_manual(values = MC) + scale_linetype_manual(values = LT) +
  scale_x_continuous(breaks = 1:4, labels = GL, expand = expansion(add = c(0.25, 0.1))) +
  scale_y_continuous(limits = c(0, 0.135), breaks = seq(0, 0.12, 0.03)) +
  coord_cartesian(clip = "off") +
  labs(title = "b   Without physics the error grows with dryness",
       subtitle = "RMSE per suction band; points: seeds, lines: their mean. Left: the\nsame samples at the suctions of the training data (evaporation curves).",
       x = "pF band", y = expression(RMSE~(m^3~m^-3))) +
  theme_fig() + theme(plot.margin = margin(4, 112, 4, 4))

# ---------------------------------------------- (c) all dry points together
cc <- sc[sc$grp == "all", ]
cc$cfg <- factor(cc$cfg, levels = rev(MODS))
cm <- aggregate(RMSE ~ cfg, cc, mean)
pc <- ggplot(cc, aes(RMSE, cfg, colour = cfg)) +
  geom_point(size = 1.8, alpha = 0.55) +
  geom_point(data = cm, shape = 124, size = 5) +
  geom_text(data = cm, aes(label = sprintf("%.3f", RMSE)), nudge_y = 0.4, size = 2.3,
            family = FONT_M) +
  scale_colour_manual(values = MC) +
  scale_x_continuous(limits = c(0.02, 0.10), breaks = seq(0.02, 0.10, 0.02)) +
  labs(title = "c   Clipping at 0 recovers most of the gain",
       subtitle = "RMSE over all dry points; dots: seeds, bar: mean.",
       x = expression(RMSE~(m^3~m^-3)), y = NULL) +
  theme_fig() + theme(axis.text.y = element_text(colour = PAL[["ink"]], size = 7.4),
                      panel.grid.major.y = element_blank())

fig <- pa / (pb | pc + plot_layout()) + plot_layout(heights = c(1, 1.05)) +
  plot_annotation(caption = paste0(
    "Data: Hohenbrink et al. (2023a), GFZ Data Services, CC BY 4.0; dewpoint water contents on disturbed subsamples, per core volume.\n",
    "Models used as fitted on the NCSS data, with no refit or recalibration; Rosetta 3 with bulk density. Clipped at 0: the fits without physics\n",
    "with negative predictions set to zero."),
    theme = theme_fig())
fig[[2]] <- fig[[2]] + plot_layout(widths = c(1.7, 1))
save_fig(fig, "fig07_dry_end", 7.2, 6.4)
