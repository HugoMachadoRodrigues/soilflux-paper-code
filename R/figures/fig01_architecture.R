## Figure 1 -- what the monotone-integral head does, and what it does not.
##
## Every curve is real output of the selected model (monotone head, gamma =
## 0.001, seed 2026) for one test horizon, a Loam chosen by rule as the one
## closest to the median curve of its class (see _cache.R). The shaded area in
## (b) and the drop it causes in (c) are the same number drawn twice, because
## that identity is the architecture. Panel (c) also shows what the
## architecture does NOT guarantee: the curve still crosses zero.
source("_design.R")
suppressPackageStartupMessages(library(patchwork))

C  <- readRDS("cache.rds")
i  <- match(C$pick, rownames(C$curves$mono_g0001))
m1 <- data.frame(pF = C$pf, theta = C$curves$mono_g0001[i, ])
s1 <- data.frame(pF = (m1$pF[-1] + m1$pF[-nrow(m1)]) / 2,
                 s  = -diff(m1$theta) / diff(m1$pF))
obs <- C$obs_test[C$obs_test$labsampnum == C$pick, ]
MEAS <- range(C$obs_test$pF)                     # measured suctions, all test data
PF_STAR <- 3.0
TS      <- m1$theta[1]
th_star <- approx(m1$pF, m1$theta, PF_STAR)$y
area    <- TS - th_star
pf0     <- m1$pF[which(m1$theta < 0)[1]]

stopifnot(all(diff(m1$theta) <= 1e-7), min(s1$s) >= -1e-6)   # the claim, re-checked

# ------------------------------------------------------- (a) the flow, 0..100
bx <- function(x, y, w, h, fill = PAL[["paper"]], border = PAL[["rule"]], lw = 0.4)
  annotate("rect", xmin = x - w/2, xmax = x + w/2, ymin = y - h/2, ymax = y + h/2,
           fill = fill, colour = border, linewidth = lw)
ar <- function(x1, y1, x2, y2, col = PAL[["ink3"]])
  annotate("segment", x = x1, y = y1, xend = x2, yend = y2, colour = col,
           linewidth = 0.45, arrow = arrow(length = unit(3.6, "pt"), type = "closed"))

pa <- ggplot() + xlim(0, 146) + ylim(0, 100) +
  lab(3, 92, "INPUTS", size = 1.95, family = FONT_S, colour = PAL[["ink3"]], hjust = 0) +
  bx(15, 66, 26, 34) +
  lab(15, 76, "sand   silt   clay", size = 2.55, family = FONT_M) +
  lab(15, 66, "organic carbon", size = 2.55, family = FONT_M) +
  lab(15, 56, "bulk density", size = 2.55, family = FONT_M) +
  bx(15, 26, 26, 20) +
  lab(15, 31, "K fixed knots", size = 2.55, family = FONT_M) +
  lab(15, 20, "pF −2 to 7.6", size = 2.2, colour = PAL[["ink2"]]) +
  ar(28.5, 62, 36, 52) + ar(28.5, 30, 36, 42) +
  bx(45, 47, 18, 26, fill = PAL[["panel"]]) +
  lab(45, 52, "convolutional\nnetwork", size = 2.6, family = FONT_S) +
  lab(45, 38.5, "shared trunk", size = 2.2, colour = PAL[["ink2"]]) +
  ar(54.5, 53, 61, 72) + ar(54.5, 41, 61, 26) +
  bx(76, 78, 35, 20) +
  lab(76, 83, "theta[s]", size = 3.1, family = FONT_M, parse = TRUE) +
  lab(76, 72, "saturated water content", size = 2.2, colour = PAL[["ink2"]]) +
  bx(76, 24, 35, 30, border = PAL[["hard"]], lw = 0.6) +
  lab(76, 33, "s(t)  at K knots", size = 2.55, family = FONT_M, colour = PAL[["hard"]]) +
  lab(76, 23, "passed through softplus", size = 2.2, colour = PAL[["ink2"]]) +
  lab(76, 14, "so the integrand is non-negative", size = 2.2,
      family = FONT_M, colour = PAL[["hard"]]) +
  ar(93.8, 78, 99, 60) + ar(93.8, 24, 99, 42) +
  annotate("text", x = 122, y = 58,
           label = "theta(pF)==theta[s]-integral(softplus(s(t))*dt, -2, pF)",
           parse = TRUE, size = 3.5, family = FONT_M, colour = PAL[["ink"]]) +
  lab(122, 30, "the integral can only grow,\nso θ can only fall",
      size = 2.3, colour = PAL[["ink2"]]) +
  ## the pF asked for enters only here, in the upper limit of the integral
  ## (soilFlux 0.2.1, R/model.R: pf_in is used by the interpolation, not the CNN)
  bx(122, 90, 30, 16) +
  lab(122, 93, "pF", size = 2.7, family = FONT_M) +
  lab(122, 86, "the suction asked for", size = 2.2, colour = PAL[["ink2"]]) +
  ar(122, 81.5, 122, 72) +
  coord_cartesian(expand = FALSE, clip = "off") + theme_blank() +
  labs(title = "a   How one curve is built") +
  theme(plot.margin = margin(2, 2, 2, 2))

# ----------------------------------------------------- (b) the integrand
meas_band <- annotate("rect", xmin = MEAS[1], xmax = MEAS[2], ymin = -Inf, ymax = Inf,
                      fill = PAL[["panel"]])
cut_s <- s1[s1$pF <= PF_STAR, ]
YB <- max(s1$s) * 1.25
pb <- ggplot(s1, aes(pF, s)) + meas_band +
  geom_area(data = cut_s, fill = PAL[["hard"]], alpha = 0.20) +
  geom_line(colour = PAL[["hard"]], linewidth = 0.8) +
  geom_hline(yintercept = 0, colour = PAL[["ink3"]], linewidth = 0.35) +
  annotate("segment", x = PF_STAR, xend = PF_STAR, y = 0,
           yend = approx(s1$pF, s1$s, PF_STAR)$y,
           colour = PAL[["hard"]], linewidth = 0.45, linetype = "22") +
  lab(-1.7, YB * 0.95, sprintf("shaded area\n= %.3f", area), size = 2.5,
      family = FONT_M, colour = PAL[["hard"]], hjust = 0, vjust = 1) +
  lab(PF_STAR + 0.2, YB * 0.06, "pF 3", size = 2.2, colour = PAL[["ink2"]], hjust = 0) +
  lab(mean(MEAS), YB * 0.97, "measured\nsuctions", size = 2.1,
      colour = PAL[["ink2"]], vjust = 1) +
  scale_x_continuous(breaks = seq(-2, 7, 3), limits = c(-2, 7.6)) +
  scale_y_continuous(limits = c(0, YB)) +
  labs(title = "b   The integrand is never negative",
       x = "pF", y = "softplus( s(t) )") +
  theme_fig()

# ------------------------------------------------------ (c) the curve
pc <- ggplot(m1, aes(pF, theta)) + meas_band +
  annotate("rect", xmin = -2, xmax = PF_STAR, ymin = th_star, ymax = TS,
           fill = PAL[["hard"]], alpha = 0.20) +
  geom_hline(yintercept = 0, colour = PAL[["ink3"]], linewidth = 0.35) +
  geom_line(colour = PAL[["hard"]], linewidth = 0.9) +
  geom_line(data = m1[m1$theta < 0, ], colour = PAL[["flag"]], linewidth = 0.9) +
  geom_point(data = obs, aes(pF, theta_n), shape = 21, size = 1.6,
             fill = "white", colour = PAL[["ink"]], stroke = 0.45) +
  annotate("segment", x = -2, xend = PF_STAR, y = TS, yend = TS,
           colour = PAL[["ink3"]], linewidth = 0.35, linetype = "22") +
  lab(-1.8, TS + 0.03, "theta[s]", size = 2.9, family = FONT_M, hjust = 0, parse = TRUE) +
  lab(PF_STAR + 0.25, (TS + th_star) / 2 + 0.03,
      sprintf("this drop is\nthat same area\n(%.3f)", area), size = 2.4,
      colour = PAL[["hard"]], family = FONT_M, hjust = 0) +
  lab(7.6, 0.30, sprintf("falling is guaranteed;\nstaying above zero is not\n(below zero past pF %.1f)", pf0),
      size = 2.1, colour = PAL[["flag"]], hjust = 1, vjust = 1) +
  scale_x_continuous(breaks = seq(-2, 7, 3), limits = c(-2, 7.6)) +
  labs(title = "c   So the curve can only fall",
       x = "pF", y = expression(theta~(m^3~m^-3))) +
  theme_fig()

# ------------------------------------- (d) where the four penalties act
PEN <- data.frame(
  k  = c("S4", "S1", "S2", "S3"),
  x0 = c(-2, 5, 6.2, 7.6), x1 = c(-0.3, 7.6, 6.2, 7.6), y = c(1, 2, 1, 1),
  txt = c("S4  flat wet plateau\n(pF −2 to −0.3)", "S1  straight dry end  (pF 5 to 7.6)",
          "S2  θ ≥ 0\nat pF 6.2", "S3  θ ≤ 0\nat pF 7.6"))
pd <- ggplot() +
  annotate("rect", xmin = MEAS[1], xmax = MEAS[2], ymin = 0.2, ymax = 2.6, fill = PAL[["panel"]]) +
  lab(mean(MEAS), 1.4, "the data term:\nmeasured suctions", size = 2.3, colour = PAL[["ink2"]]) +
  geom_segment(data = PEN[PEN$x0 < PEN$x1, ], aes(x = x0, xend = x1, y = y, yend = y),
               colour = PAL[["soft"]], linewidth = 1.6, lineend = "butt") +
  geom_point(data = PEN[PEN$x0 == PEN$x1, ], aes(x0, y), colour = PAL[["soft"]], size = 2.6) +
  geom_text(data = PEN[PEN$k == "S4", ], aes(x = -1.15, y = y - 0.25, label = txt), vjust = 1,
            size = 2.25, family = FONT_M, colour = PAL[["soft"]], lineheight = 1.05) +
  geom_text(data = PEN[PEN$k == "S1", ], aes(x = 6.3, y = y + 0.32, label = txt), vjust = 0,
            size = 2.25, family = FONT_M, colour = PAL[["soft"]]) +
  geom_text(data = PEN[PEN$k %in% c("S2", "S3"), ], aes(x = x0, y = y - 0.25, label = txt), vjust = 1,
            size = 2.25, family = FONT_M, colour = PAL[["soft"]], lineheight = 1.05) +
  scale_x_continuous(breaks = seq(-2, 7, 1), limits = c(-2.1, 7.9)) +
  scale_y_continuous(limits = c(-0.45, 2.9)) +
  labs(title = "d   Where the four physics penalties act: outside the measured suctions",
       subtitle = "Each penalty is evaluated at collocation points and added to the loss with weight γ × its published value.",
       x = "pF  (log10 of suction in cm)") +
  theme_fig() +
  theme(axis.text.y = element_blank(), axis.title.y = element_blank(), axis.ticks.y = element_blank(),
        panel.grid = element_blank(), panel.grid.major = element_blank(),
        axis.ticks.x = element_line(colour = PAL[["rule"]]))

fig <- pa / (pb | pc) / pd + plot_layout(heights = c(1, 1.32, 0.55)) +
  plot_annotation(caption = sprintf(
    "One test horizon (%s, %s), selected model: monotone head, physics weights × 0.001, seed 2026. Circles: its measured points. Grey band: the\nsuctions measured anywhere in the data (pF %.1f to %.1f); outside it the curve is extrapolated.",
    C$horizons$Texture[match(C$pick, C$horizons$labsampnum)], C$pick, MEAS[1], MEAS[2]),
    theme = theme_fig())
save_fig(fig, "fig01_architecture", 7.2, 6.3)
