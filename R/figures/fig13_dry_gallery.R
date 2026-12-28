## Figure 13 -- whole curves on six external soils, one per texture group. By
## rule: in each group, the sample with the most dewpoint points beyond pF 4.2,
## ties broken by closeness to the group's median texture.
source("_design.R"); suppressPackageStartupMessages(library(patchwork))
E <- readRDS("cache_ext.rds"); s <- E$samples; o <- E$obs
cls <- as.character(soilFlux::classify_texture(s$sand, s$silt, s$clay)); print(table(cls))
s$grp <- factor(TGRP[cls], TLEV); stopifnot(!anyNA(s$grp)); print(table(s$grp))
n <- table(o$Sample_ID[o$MeasType == "WP4" & o$pF > 4.2]); s$n <- as.integer(n[s$Sample_ID])
P <- sapply(TLEV, function(g) { z <- s[s$grp == g, ]; c0 <- apply(z[c("sand", "silt", "clay")], 2, median); z <- z[z$n == max(z$n), ]
  z$Sample_ID[which.min(rowSums(sweep(as.matrix(z[c("sand", "silt", "clay")]), 2, c0)^2))] })
print(P)
d <- do.call(rbind, lapply(names(CORE), function(k) do.call(rbind, lapply(TLEV, function(g) data.frame(model = CORE[[k]], grp = g, pF = E$pf, theta = E$curves[[k]][P[[g]], ])))))
d$model <- factor(d$model, CORE); d$grp <- factor(d$grp, TLEV); d <- d[d$pF >= 1, ]
ob <- o[o$Sample_ID %in% P & o$pF >= 1 & o$MeasType != "AirEntry", ]; ob$grp <- factor(names(P)[match(ob$Sample_ID, P)], TLEV)
hy <- ob[ob$MeasType == "HyProp" & ob$pF >= 1.08, ]; hy <- hy[order(hy$grp, hy$pF), ]
hy <- hy[!duplicated(paste(hy$grp, round(hy$pF / 0.12))), ]; w <- ob[ob$MeasType == "WP4", ]
message(sprintf("  range %.2f %.2f", min(d$theta), max(d$theta))); f1 <- factor(TLEV[1], TLEV); MEAS <- c(1.79, WP)
p <- ggplot(d, aes(pF, theta)) + band_meas(MEAS, 0) + zone_bad(-Inf, 0) +
  annotate("segment", x = 1, xend = 7.6, y = 0, yend = 0, colour = PAL[["ink2"]], linewidth = 0.35) +
  geom_line(aes(colour = model, linetype = model), linewidth = 0.85) +
  geom_point(data = hy, shape = 21, fill = "white", colour = PAL[["ink"]], size = 1.1, stroke = 0.5) +
  geom_point(data = w, shape = 21, fill = PAL[["ink"]], colour = "white", size = 2.3, stroke = 0.5) +
  geom_text(data = data.frame(grp = f1, pF = 1.15, theta = -0.09, t = "below zero"), aes(label = t), hjust = 0, size = 2.7, family = FONT_M, colour = PAL[["flag"]]) +
  geom_point(data = data.frame(grp = f1, pF = 4.0, theta = c(0.52, 0.46)), shape = 21, fill = c("white", PAL[["ink"]]), colour = c(PAL[["ink"]], "white"), size = c(1.1, 2.3), stroke = 0.5) +
  geom_text(data = data.frame(grp = f1, pF = 4.2, theta = c(0.52, 0.46), t = c("evaporation method", "dewpoint")), aes(label = t), hjust = 0, size = 2.6, family = FONT) +
  scale_colour_manual(values = CCOL) + scale_linetype_manual(values = CLTY) + facet_wrap(~ grp, nrow = 2) +
  scale_pf(breaks = 1:7, expand = c(0, 0)) + scale_y_continuous(breaks = seq(0, 0.6, 0.2), labels = minus) + coord_cartesian(xlim = c(1, 7.6), ylim = c(-0.13, 0.58), expand = FALSE) +
  labs(x = XPF, y = YTH) + theme_fig() + key_top + theme(panel.spacing = unit(11, "pt"))
save_fig(p, "fig13_dry_gallery", 7.2, 4.5)
