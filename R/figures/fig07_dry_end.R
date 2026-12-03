## Figure 7 -- the dry end against independent measurements (r06, amendment 3c).
##
## Hohenbrink et al. (2023), GFZ Data Services, CC BY 4.0: 429 German soils,
## dewpoint (WP4C) water contents at pF 4.2-6.3, none of it seen in training.
## (a) measured against predicted at every dry-end point, seed-2026 fits.
## (b) RMSE by suction band, every seed, with the same soils' HYPROP curve at
##     the NCSS suctions (pF <= 3.8) as the reference for how well the models
##     transfer to these soils where they were trained.
## Reads dry_end_results.rds from PTF_LDM_DIR/models (written by r06).
source("_design.R")
suppressPackageStartupMessages(library(patchwork))

MOD <- file.path(Sys.getenv("PTF_LDM_DIR",
                            unset = file.path(path.expand("~"), "ptf-ldm-build-v2")), "models")
X   <- readRDS(file.path(MOD, "dry_end_results.rds"))
D   <- X$dry

MODS <- c("monotone_nophys_l4-1000_l5-1000_in"      = "monotone, no physics",
          "monotone_phys_l4-1000_l5-1000_in_g0.001" = "monotone, γ = 0.001 (selected)",
          "monotone_phys_l4-1000_l5-1000_in_g0.01"  = "monotone, γ = 0.01",
          "monotone_phys_l4-1000_l5-1000_in"        = "monotone, published weights",
          "Rosetta3_H3"                             = "Rosetta 3 (texture + bulk density)")
MC <- setNames(c(PAL[["ink"]], PAL[["hard"]], PAL[["soft"]], PAL[["flag"]], PAL[["ink3"]]), MODS)
MA <- MODS[names(MODS) != "monotone_phys_l4-1000_l5-1000_in_g0.01"]   # panel a
cfg <- function(m) MODS[sub("_s20[0-9]{2}$", "", m)]

# ------------------------------------------------------------ (a) scatter
a <- do.call(rbind, lapply(names(MA), function(k) {
  id <- if (k == "Rosetta3_H3") k else paste0(k, "_s2026")
  stopifnot(id %in% names(X$pred_dry))
  data.frame(model = MODS[[k]], obs = D$theta, pred = X$pred_dry[[id]])
}))
a$model <- factor(a$model, levels = MA)
st <- do.call(rbind, lapply(split(a, a$model), function(z)
  data.frame(model = z$model[1],
             txt = sprintf("RMSE %.3f\nbias %+.3f\nbelow 0: %.0f%%",
                           sqrt(mean((z$pred - z$obs)^2)), mean(z$pred - z$obs),
                           100 * mean(z$pred < 0)))))
LIM <- c(-0.3, 0.45)
stopifnot(all(a$pred >= LIM[1] & a$pred <= LIM[2]))   # nothing drawn off-scale
a$pc <- a$pred

pa <- ggplot(a, aes(obs, pc)) +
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
                     labels = function(x) sub("^-", "\u2212", sprintf("%.1f", x))) +
  facet_wrap(~ model, nrow = 1, labeller = as_labeller(function(x) sub(" \\(texture \\+ bulk density\\)", "\n(texture + BD)", sub(", ", ",\n", sub(" \\(selected\\)", "", x))))) +
  coord_cartesian(clip = "off") +
  labs(title = "a   Measured and predicted water content at the dry end",
       subtitle = "Every WP4C point above pF 4.2 (1,177 points, 429 soils); networks at seed 2026.\nTinted: below zero, physically impossible.",
       x = expression(measured~theta~(m^3~m^-3)), y = expression(predicted~theta)) +
  theme_fig() + theme(panel.spacing = unit(10, "pt"))

# ------------------------------------------------------- (b) RMSE by band
t <- X$table
t <- t[t$set %in% c("dry_primary", "wet_reference") & t$band != "all" |
       t$set == "wet_reference" & t$band == "all", ]
t$cfg <- cfg(t$model); t <- t[!is.na(t$cfg), ]
t$grp <- ifelse(t$set == "wet_reference", "pF 1.8–3.7\n(NCSS suctions)",
         c("[4.2,5]" = "pF 4.2–5", "(4.2,5]" = "pF 4.2–5", "(5,5.5]" = "pF 5–5.5",
           "(5.5,6.3]" = "pF 5.5–6.3")[t$band])
GL <- c("pF 1.8–3.7\n(NCSS suctions)", "pF 4.2–5", "pF 5–5.5", "pF 5.5–6.3")
t$x <- match(t$grp, GL); stopifnot(!anyNA(t$x))
t$cfg <- factor(t$cfg, levels = MODS)
mb <- aggregate(RMSE ~ cfg + x, t, mean)
lastp <- mb[mb$x == 4, ]
o <- order(lastp$RMSE); yy <- lastp$RMSE[o]
for (i in seq_along(yy)[-1]) yy[i] <- max(yy[i], yy[i - 1] + 0.0075)
lastp$y[o] <- yy

pb <- ggplot(t, aes(x, RMSE, colour = cfg)) +
  annotate("rect", xmin = 1.5, xmax = 4.45, ymin = -Inf, ymax = Inf, fill = PAL[["panel"]]) +
  lab(2.97, 0.128, "beyond every measurement used in training", size = 2.1,
      colour = PAL[["ink2"]]) +
  geom_line(data = mb, aes(group = cfg), linewidth = 0.6) +
  geom_point(size = 1.3, alpha = 0.8) +
  geom_text(data = lastp, aes(x = 4.12, y = y, label = cfg), hjust = 0, size = 2.15,
            family = FONT_M, show.legend = FALSE) +
  scale_colour_manual(values = MC) +
  scale_x_continuous(breaks = 1:4, labels = GL, expand = expansion(add = c(0.25, 1.55))) +
  scale_y_continuous(limits = c(0, 0.135), breaks = seq(0, 0.12, 0.03)) +
  coord_cartesian(clip = "off") +
  labs(title = "b   Error grows towards the dry end without physics, and shrinks with it",
       subtitle = "RMSE per suction band; points are seeds 2026–2028, lines their mean.\nLeft: the same soils' evaporation curve at the NCSS suctions.",
       x = NULL, y = expression(RMSE~(m^3~m^-3))) +
  theme_fig()

fig <- pa / pb + plot_layout(heights = c(1, 1.05)) +
  plot_annotation(caption = paste0(
    "Data: Hohenbrink et al. (2023), GFZ Data Services, doi:10.5880/fidgeo.2023.012, CC BY 4.0.\nUndisturbed 250 cm³ rings, water content per core volume. ",
    "Models used as fitted on the NCSS data: no refit,\nno recalibration. Rosetta 3 parameters from the USDA ROSETTA service."),
    theme = theme_fig())
save_fig(fig, "fig07_dry_end", 7.2, 6.2)
