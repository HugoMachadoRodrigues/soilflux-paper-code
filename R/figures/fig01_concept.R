## Figure 1 -- the question, on measured soils only. Three soils of the external
## collection whose curve was measured from near saturation to pF 6: what each
## part of the curve means for a crop, and the part the national archive holds.
source("_design.R")
E  <- readRDS("cache_ext.rds"); C <- readRDS("cache.rds")
MEAS <- range(C$obs_test$pF)
## by rule: among samples with >= 4 dewpoint points beyond pF 4.2 reaching pF 6,
## the one closest to the texture named (sand, silt loam, clay)
o  <- E$obs; d <- o[o$MeasType == "WP4" & o$pF > 4.2, ]
n  <- tapply(d$pF, d$Sample_ID, length); mx <- tapply(d$pF, d$Sample_ID, max)
ok <- names(n)[n >= 4 & mx >= 6]
s  <- E$samples[E$samples$Sample_ID %in% ok, ]
near <- function(sa, si, cl) s$Sample_ID[which.min((s$sand - sa)^2 + (s$silt - si)^2 + (s$clay - cl)^2)]
P  <- c(Sand = near(93, 5, 2), `Silt loam` = near(20, 65, 15), Clay = near(15, 30, 55))
stopifnot(!anyDuplicated(P))
ob <- o[o$Sample_ID %in% P, ]; ob$soil <- factor(names(P)[match(ob$Sample_ID, P)], names(P))
hy <- ob[ob$MeasType == "HyProp" & ob$pF >= 0, ]
ln <- do.call(rbind, lapply(split(ob[ob$pF >= 0, ], ob$soil[ob$pF >= 0]), function(z) {
  z <- z[order(z$pF), ]; g <- c(seq(0, max(z$pF[z$MeasType == "HyProp"]), 0.05))
  h <- z[z$MeasType == "HyProp", ]; h <- h[!duplicated(h$pF), ]
  w <- z[z$MeasType == "WP4", ]
  data.frame(soil = z$soil[1], pF = c(g, w$pF), theta = c(approx(h$pF, h$theta, g, rule = 2)$y, w$theta)) }))
wp <- ob[ob$MeasType == "WP4", ]
SC <- c(Sand = "#D09A45", `Silt loam` = "#9A5F27", Clay = "#4E2E14")   # one hue, coarse to fine
SH <- c(Sand = 21, `Silt loam` = 22, Clay = 24)
YT <- 0.66
zones <- data.frame(x0 = c(0, FC, WP), x1 = c(FC, WP, 7),
  fill = c("#CFE0F2", "#CFE8D8", "#F3E3C3"),
  t1 = c("Drains away", "Available to crops", "Lost only by evaporation"))
lb <- data.frame(soil = factor(names(P), names(P)), pF = c(1.98, 0.15, 2.72), theta = c(0.21, 0.333, 0.355))
gap <- do.call(rbind, lapply(split(ln, ln$soil), function(z) { m <- max(hy$pF[hy$soil == z$soil[1]])
  g <- z[z$pF <= m + 1e-6, ]; w <- z[z$pF > m + 1e-6, ]; rbind(g[nrow(g), ], w[1, ]) }))
ln$part <- ifelse(ln$pF <= tapply(hy$pF, hy$soil, max)[as.character(ln$soil)] + 1e-6, "a", "b")
p <- ggplot() +
  geom_rect(data = zones, aes(xmin = x0, xmax = x1, ymin = 0, ymax = YT, fill = I(fill)), alpha = 0.55) +
  geom_vline(xintercept = c(FC, WP), colour = "white", linewidth = 1) +
  geom_text(data = zones, aes((x0 + x1) / 2, YT - 0.025, label = t1), family = FONT_S, size = 3.1,
            colour = PAL[["ink"]]) +
  geom_line(data = ln, aes(pF, theta, group = paste(soil, part), colour = soil), linewidth = 1) +
  geom_line(data = gap, aes(pF, theta, colour = soil), linewidth = 0.6, linetype = "22") +
  geom_point(data = wp, aes(pF, theta, shape = soil, colour = soil), fill = "white", size = 2.2, stroke = 0.8) +
  geom_text(data = lb, aes(pF, theta, label = soil), family = FONT_S, size = 3.1, hjust = 0, colour = PAL[["ink"]]) +
  scale_colour_manual(values = SC) +
  scale_shape_manual(values = SH) +
  annotate("segment", x = c(FC, WP), xend = c(FC, WP), y = 0, yend = YT - 0.055, colour = PAL[["ink2"]],
           linewidth = 0.35, linetype = "22") +
  lab(FC + 0.05, 0.575, "field capacity", size = 2.7, hjust = 0, colour = PAL[["ink2"]]) +
  lab(WP + 0.05, 0.575, "wilting point", size = 2.7, hjust = 0, colour = PAL[["ink2"]]) +
  ## what the archive holds
  annotate("rect", xmin = MEAS[1], xmax = MEAS[2], ymin = -0.052, ymax = -0.022, fill = PAL[["ink"]]) +
  lab(mean(MEAS), -0.037, "national archive", size = 2.7, family = FONT_S, colour = "white") +
  annotate("rect", xmin = MEAS[2] + 0.03, xmax = 7, ymin = -0.052, ymax = -0.022, fill = "white",
           colour = PAL[["ink3"]], linewidth = 0.35, linetype = "22") +
  lab((MEAS[2] + 7) / 2, -0.037, "no measurements: model only", size = 2.7, colour = PAL[["ink2"]]) +
  annotate("rect", xmin = 0, xmax = MEAS[1] - 0.03, ymin = -0.052, ymax = -0.022, fill = "white",
           colour = PAL[["ink3"]], linewidth = 0.35, linetype = "22") +
  lab(MEAS[1] / 2, -0.037, "no data", size = 2.7, colour = PAL[["ink2"]]) +
  scale_x_continuous(breaks = 0:7, limits = c(0, 7), expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(0, 0.6, 0.1), limits = c(-0.055, YT), expand = c(0, 0)) +
  labs(x = XPF, y = YTH) + theme_fig(10) +
  theme(panel.grid.major = element_blank(), plot.margin = margin(4, 10, 4, 4))
message("  samples: ", paste(names(P), P, collapse = "; "))
save_fig(p, "fig01_concept", 7.2, 3.9)
