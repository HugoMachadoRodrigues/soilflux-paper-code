## Figure 6 -- what the weak physics buys, and where the violations that
## remain sit along the curve.
##
## (a, b) share of the 477 common test curves that are below zero, or above
##        1.05 x porosity, at each pF of the audit grid. Same thresholds and
##        grid as the audit tables; Rosetta audited on the same terms (r05).
## (c)    one test horizon (the Figure 1 Loam) under each model.
## Network curves are the seed-2026 fits.
source("_design.R")
suppressPackageStartupMessages(library(patchwork))

C    <- readRDS("cache.rds")
PF   <- C$pf
MEAS <- range(C$obs_test$pF)
por  <- C$horizons$porosity[match(rownames(C$curves$mono_g0001), C$horizons$labsampnum)]
stopifnot(!anyNA(por))

MODS <- c(mono_nophys = "monotone, no physics",
          mono_g0001  = "monotone, γ = 0.001",
          mono_eq0001 = "monotone, γ = 0.001, S3 equality",
          rosetta3    = "Rosetta 3 (texture + bulk density)")
MC <- setNames(unname(GCOL[c("nophys", "g0001", "eq", "rosetta")]), MODS)
LT <- setNames(c("solid", "solid", "solid", "22"), MODS)

share <- do.call(rbind, lapply(names(MODS), function(k) {
  m <- C$curves[[k]]
  stopifnot(identical(rownames(m), rownames(C$curves$mono_g0001)))
  data.frame(model = MODS[[k]], pF = PF,
             neg = 100 * colMeans(m < -1e-3),
             over = 100 * colMeans(m > por * 1.05))
}))
share$model <- factor(share$model, levels = MODS)

band <- annotate("rect", xmin = MEAS[1], xmax = MEAS[2], ymin = -Inf, ymax = Inf,
                 fill = PAL[["panel"]])
sp <- function(y, ttl, ylab) {
  ggplot(share, aes(pF, .data[[y]], colour = model, linetype = model)) + band +
    geom_line(linewidth = 0.65) +
    scale_colour_manual(values = MC) + scale_linetype_manual(values = LT) +
    scale_x_continuous(breaks = seq(-2, 7, 1)) +
    scale_y_continuous(limits = c(0, 118), breaks = seq(0, 100, 25)) +
    labs(title = ttl, x = "pF", y = ylab) + theme_fig()
}
pa <- sp("over", "a   Too wet (above 1.05 × porosity): most curves still exceed it at the wet end", "% of test curves") +
  lab(mean(MEAS), 96, "measured", size = 2.1, colour = PAL[["ink2"]], vjust = 1)
pb <- sp("neg", "b   Too dry (below zero): making S3 an equality reduced negative predictions at the dry end", "% of test curves") +
  geom_vline(xintercept = c(6.2, 7.6), colour = PAL[["ink3"]], linewidth = 0.3, linetype = "22") +
  lab(6.15, 108, "S2 asks θ ≥ 0", size = 2.0, colour = PAL[["ink2"]], hjust = 1) +
  lab(7.55, 116, "S3 asks θ ≤ 0", size = 2.0, colour = PAL[["ink2"]], hjust = 1)

## direct labels in (b), at the right end, spaced so they do not collide
end <- share[share$pF == max(PF), ]
end$y <- end$neg
o <- order(end$y); yy <- end$y[o]
for (i in seq_along(yy)[-1]) yy[i] <- max(yy[i], yy[i - 1] + 12)
end$y[o] <- yy
pb <- pb + geom_text(data = end, aes(x = 7.75, y = y, label = model), hjust = 0,
                     size = 2.15, family = FONT_M, show.legend = FALSE) +
  coord_cartesian(clip = "off") + theme(plot.margin = margin(4, 128, 4, 4))
st <- share[share$pF == min(PF), ]
st$y <- st$over; o <- order(st$y); yy <- st$y[o]
for (i in seq_along(yy)[-1]) yy[i] <- max(yy[i], yy[i - 1] + 12)
st$y[o] <- yy
pa <- pa + geom_text(data = st, aes(x = 7.75, y = c(80, 64, 48, 32)[seq_len(nrow(st))], label = model), hjust = 0,
                     size = 2.15, family = FONT_M, show.legend = FALSE) +
  coord_cartesian(clip = "off") + theme(plot.margin = margin(4, 128, 4, 4))

# --------------------------------------------------------- (c) one horizon
i   <- match(C$pick, rownames(C$curves$mono_g0001))
POR <- por[i]
ex  <- do.call(rbind, lapply(names(MODS), function(k)
  data.frame(model = MODS[[k]], pF = PF, theta = C$curves[[k]][i, ])))
ex$model <- factor(ex$model, levels = MODS)
ob <- C$obs_test[C$obs_test$labsampnum == C$pick, ]
ce <- ex[ex$pF == max(PF), ]; ce$y <- ce$theta
o <- order(ce$y); yy <- ce$y[o]
for (j in seq_along(yy)[-1]) yy[j] <- max(yy[j], yy[j - 1] + 0.05)
ce$y[o] <- yy
pc <- ggplot(ex, aes(pF, theta, colour = model, linetype = model)) + band +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = POR * 1.05, ymax = Inf,
           fill = PAL[["flag"]], alpha = 0.06) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0,
           fill = PAL[["flag"]], alpha = 0.06) +
  geom_hline(yintercept = c(0, POR), colour = PAL[["ink3"]], linewidth = 0.3,
             linetype = c("solid", "22")) +
  geom_line(linewidth = 0.7) +
  geom_point(data = ob, aes(pF, theta_n), inherit.aes = FALSE, shape = 21, size = 1.6,
             fill = "white", colour = PAL[["ink"]], stroke = 0.45) +
  lab(7.5, POR + 0.012, "porosity", size = 2.1, colour = PAL[["ink2"]], hjust = 1, vjust = 0) +
  lab(7.5, POR * 1.05 + 0.2, "too wet", size = 2.1, colour = PAL[["flag"]], hjust = 1, vjust = 1) +
  lab(-1.9, -0.02, "too dry", size = 2.1, colour = PAL[["flag"]], hjust = 0, vjust = 1) +
  scale_colour_manual(values = MC) + scale_linetype_manual(values = LT) +
  scale_x_continuous(breaks = seq(-2, 7, 1)) +
  geom_text(data = ce, aes(x = 7.75, y = y, label = model),
            hjust = 0, size = 2.15, family = FONT_M, show.legend = FALSE) +
  coord_cartesian(clip = "off") +
  labs(title = "c   One test horizon under each model",
       subtitle = sprintf("%s (%s). Circles: its measurements. Tinted: physically impossible.",
                          C$horizons$Texture[i], C$pick),
       x = "pF", y = expression(theta~(m^3~m^-3))) +
  theme_fig() + theme(plot.margin = margin(4, 128, 4, 4))

fig <- pa / pb / pc + plot_layout(heights = c(1, 1, 1.15)) +
  plot_annotation(caption = paste0(
    "Grey band: the suctions measured anywhere in the data. Network curves: seed 2026. The audit grid is 200 points from pF −2 to 7.6, the domain\n",
    "the models are asked about; Rosetta (van Genuchten) cannot go below θr, so it is never negative, but can exceed porosity through θs."),
    theme = theme_fig())
save_fig(fig, "fig06_physics", 7.2, 7.4)
