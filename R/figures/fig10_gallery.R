## Figure 10 -- whole predicted curves for one test horizon per texture group.
## By rule: among horizons with the most suctions measured in their group, the
## one closest to the group's median curve. No choice by eye.
source("_design.R")
C <- readRDS("cache.rds"); o <- C$obs_test; MEAS <- range(o$pF)
o$grp <- TGRP[C$horizons$Texture[match(o$labsampnum, C$horizons$labsampnum)]]
P <- sapply(TLEV, function(g) { z <- o[o$grp == g, ]; med <- tapply(z$theta_n, round(z$pF, 2), median)
  n <- table(z$labsampnum); z <- z[z$labsampnum %in% names(n)[n == max(n)], ]
  names(which.min(tapply(abs(z$theta_n - med[as.character(round(z$pF, 2))]), z$labsampnum, mean))) })
print(P); H <- C$horizons[match(P, C$horizons$labsampnum), ]
d <- do.call(rbind, lapply(names(CORE), function(k) do.call(rbind, lapply(TLEV, function(g)
  data.frame(model = CORE[[k]], grp = g, pF = C$pf, theta = C$curves[[k]][P[[g]], ])))))
d$model <- factor(d$model, CORE); d$grp <- factor(d$grp, TLEV)
ob <- o[o$labsampnum %in% P, ]; ob$grp <- factor(ob$grp, TLEV)
por <- data.frame(grp = factor(TLEV, TLEV), por = H$porosity); YL <- c(-0.13, 0.9)
f1 <- factor(TLEV[1], TLEV)
p <- ggplot(d, aes(pF, theta)) + zone_bad(-Inf, 0) +
  geom_rect(data = por, aes(xmin = MEAS[1], xmax = MEAS[2], ymin = 0, ymax = por), inherit.aes = FALSE, fill = "#E6EBEF") +
  geom_rect(data = por, aes(xmin = -Inf, xmax = Inf, ymin = por, ymax = Inf), inherit.aes = FALSE, fill = PAL[["flag"]], alpha = 0.10) +
  annotate("segment", x = -2, xend = 7.6, y = 0, yend = 0, colour = PAL[["ink2"]], linewidth = 0.35) +
  geom_segment(data = por, aes(x = -2, xend = 7.6, y = por, yend = por), colour = PAL[["ink2"]], linewidth = 0.35, linetype = "22") +
  geom_line(aes(colour = model, linetype = model), linewidth = 0.85) +
  geom_point(data = ob, aes(pF, theta_n), shape = 21, fill = "white", colour = PAL[["ink"]], size = 1.9, stroke = 0.7) +
  geom_text(data = data.frame(grp = f1, pF = c(7.4, 7.4, -1.75), theta = c(0.755, por$por[1] - 0.03, -0.09), t = c("wetter than the pores allow", "porosity", "below zero")),
            aes(label = t), hjust = c(1, 1, 0), size = 2.7, family = FONT_M, colour = c(PAL[["flag"]], PAL[["ink2"]], PAL[["flag"]])) +
  scale_colour_manual(values = CCOL) + scale_linetype_manual(values = CLTY) + facet_wrap(~ grp, nrow = 2) +
  scale_pf(breaks = seq(-2, 7, 1), expand = c(0, 0)) + scale_y_continuous(breaks = seq(0, 0.8, 0.2)) + coord_cartesian(ylim = YL, expand = FALSE) +
  labs(x = XPF, y = YTH) + theme_fig() + key_top + theme(panel.spacing = unit(11, "pt"))
message(sprintf("  range %.2f %.2f", min(d$theta), max(d$theta)))
save_fig(p, "fig10_gallery", 7.2, 4.7)
