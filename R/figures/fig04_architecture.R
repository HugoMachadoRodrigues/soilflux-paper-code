## Figure 4 -- how the model builds a curve: from five soil properties to a rate
## of water loss, and from that rate to a curve that can only fall. One real
## horizon under the selected fit; nothing is schematic except the boxes.
source("_design.R"); suppressPackageStartupMessages(library(patchwork))
C  <- readRDS("cache.rds"); i <- match(C$pick, rownames(C$curves$mono_g0001))
m1 <- data.frame(pF = C$pf, theta = C$curves$mono_g0001[i, ])
## the rate is constant between knots: its value there is the slope between two
## grid points that fall inside the same knot interval
kn <- seq(-2, 7.6, length.out = 64)
s1 <- do.call(rbind, lapply(1:63, function(k) { j <- which(m1$pF >= kn[k] - 1e-9 & m1$pF <= kn[k + 1] + 1e-9)
  data.frame(pF = (kn[k] + kn[k + 1]) / 2, s = -diff(m1$theta[range(j)]) / diff(m1$pF[range(j)])) }))
s1 <- rbind(data.frame(pF = -2, s = s1$s[1]), s1, data.frame(pF = 7.6, s = s1$s[63]))
obs <- C$obs_test[C$obs_test$labsampnum == C$pick, ]; hz <- C$horizons[C$horizons$labsampnum == C$pick, ]
MEAS <- range(C$obs_test$pF); P0 <- 3.5
TS <- m1$theta[1]; t0 <- approx(m1$pF, m1$theta, P0)$y; area <- TS - t0
stopifnot(all(diff(m1$theta) <= 1e-7), min(s1$s) > 0)
G <- GCOL[["g0001"]]
# ---- (a) inputs, network, outputs
inp <- data.frame(l = c("Sand", "Silt", "Clay", "Organic carbon", "Bulk density"),
  v = c(sprintf("%.0f%%", c(hz$sand, hz$silt, hz$clay)), sprintf("%.1f%%", hz$soc), sprintf("%.2f g cm⁻³", hz$bd_gcm3)), y = 5:1)
rr <- function(x0, x1, y0, y1, fill, col = NA, r = 5) annotation_custom(
  roundrectGrob(r = unit(r, "pt"), gp = gpar(fill = fill, col = col, lwd = 1.1)), x0, x1, y0, y1)
arr <- function(x, y, xe, ye) annotate("segment", x = x, y = y, xend = xe, yend = ye, colour = PAL[["ink2"]], linewidth = 0.55,
                                       arrow = arrow(length = unit(5, "pt"), type = "closed"))
nod <- expand.grid(l = 1:3, k = 1:6); nod$x <- 47 + (nod$l - 1) * 6.5; nod$y <- 0.55 + nod$k * 0.72
ed <- merge(nod, nod, by = NULL); ed <- ed[ed$l.y == ed$l.x + 1 & abs(ed$k.x - ed$k.y) <= 1, ]
pa <- ggplot() + scale_x_continuous(limits = c(0, 100), expand = c(0, 0)) + scale_y_continuous(limits = c(-0.2, 6.6), expand = c(0, 0))
for (k in 1:5) pa <- pa + rr(0, 30, inp$y[k] - 0.4, inp$y[k] + 0.4, "#EEF2F4")
pa <- pa + geom_text(data = inp, aes(1.4, y, label = l), hjust = 0, size = 2.9, family = FONT_M) +
  geom_text(data = inp, aes(28.8, y, label = v), hjust = 1, size = 2.7, family = FONT, colour = PAL[["ink2"]]) +
  lab(0, 6.2, "Soil properties", size = 3.1, family = FONT_S, hjust = 0) +
  lab(53.5, 6.2, "Convolutional network", size = 3.1, family = FONT_S) +
  lab(74, 6.2, "What it predicts", size = 3.1, family = FONT_S, hjust = 0) +
  rr(42, 65, 0.6, 5.5, "#F6F8F9") +
  geom_segment(data = ed, aes(x.x, y.x, xend = x.y, yend = y.y), colour = "#C3CBD1", linewidth = 0.3) +
  geom_point(data = nod, aes(x, y), shape = 21, fill = "white", colour = PAL[["ink2"]], size = 2.7, stroke = 0.6) +
  lab(53.5, 0.18, "64 suctions, pF −2 to 7.6", size = 2.5, colour = PAL[["ink2"]]) +
  arr(31.5, 3, 40.5, 3) + arr(66.5, 4.3, 72.5, 4.3) + arr(66.5, 1.9, 72.5, 1.9) +
  rr(74, 100, 3.45, 5.15, "#E3F2EF") + rr(74, 100, 1.05, 2.75, "#E3F2EF") +
  annotate("text", x = 76, y = 4.62, label = "theta[s]", parse = TRUE, size = 4, hjust = 0, colour = PAL[["ink"]]) +
  lab(76, 3.92, "saturated water content", size = 2.6, hjust = 0) +
  annotate("text", x = 76, y = 2.22, label = "s > 0", parse = TRUE, size = 4, hjust = 0, colour = PAL[["ink"]]) +
  lab(76, 1.52, "rate of water loss, always positive", size = 2.35, hjust = 0) +
  labs(title = "(a)") + coord_cartesian(clip = "off") + theme_blank()
# ---- (b) rate, (c) curve
YB <- 0.125
pb <- ggplot(s1, aes(pF, s)) + band_meas(MEAS) +
  geom_area(data = rbind(s1[s1$pF <= P0, ], data.frame(pF = P0, s = approx(s1$pF, s1$s, P0)$y)), fill = G, alpha = 0.30) + geom_line(colour = G, linewidth = 1) +
  annotate("segment", x = P0, xend = P0, y = 0, yend = approx(s1$pF, s1$s, P0)$y, colour = G, linewidth = 0.6) +
  lab(1.9, 0.03, sprintf("water lost\nby pF 3.5:\n%.2f", area), size = 2.8, family = FONT_M) +
  scale_pf(limits = c(-2, 7.6), expand = c(0, 0)) + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
  labs(title = "(b)", x = XPF, y = expression("Rate of water loss,"~italic(s)/9.6)) + theme_fig() + theme(plot.margin = margin(4, 10, 4, 4))
neg <- m1[m1$theta <= 0, ]
pc <- ggplot(m1, aes(pF, theta)) + band_meas(MEAS, 0) + zone_bad(-Inf, 0) +
  annotate("segment", x = -2, xend = 7.6, y = 0, yend = 0, colour = PAL[["ink3"]], linewidth = 0.35) +
  annotate("segment", x = -2, xend = P0, y = TS, yend = TS, colour = PAL[["ink2"]], linewidth = 0.4, linetype = "22") +
  annotate("segment", x = P0, xend = P0, y = TS, yend = t0 + 0.02, colour = G, linewidth = 1, arrow = arrow(length = unit(5, "pt"), type = "closed")) +
  geom_line(colour = G, linewidth = 1) +
  geom_point(data = obs, aes(pF, theta_n), shape = 21, fill = "white", colour = PAL[["ink"]], size = 2.1, stroke = 0.7) +
  annotate("text", x = -1.8, y = TS + 0.03, label = "theta[s]", parse = TRUE, size = 3.8, hjust = 0) +
  lab(P0 + 0.2, (TS + t0) / 2 + 0.06, sprintf("%.2f lost", area), size = 2.8, hjust = 0, family = FONT_M) +
  lab(4.4, 0.155, "measured", size = 2.8, hjust = 0, family = FONT_M) +
  lab(-1.8, -0.035, "impossible: below zero", size = 2.6, hjust = 0, colour = PAL[["flag"]], family = FONT_M) +
  scale_pf(limits = c(-2, 7.6), expand = c(0, 0)) + scale_y_continuous(limits = c(-0.07, TS + 0.06), breaks = seq(0, 0.6, 0.1), expand = c(0, 0)) +
  labs(title = "(c)", x = XPF, y = YTH) + theme_fig() + theme(plot.margin = margin(4, 8, 4, 8))
message(sprintf("  thetas %.3f, lost %.3f", TS, area))
save_fig(pa / (pb | pc) + plot_layout(heights = c(0.8, 1)), "fig04_architecture", 7.2, 5.2)
