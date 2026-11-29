## Figure 1 -- what the monotone-integral architecture does, and why the
## guarantee is structural rather than learned.
##
## Every curve is REAL output from the fitted M1 model for one held-out
## horizon (a Loam, 08N01042). The shaded area in (b) and the drop it causes
## in (c) are the same number drawn twice, because that identity is the
## architecture.
source("_design.R")
suppressPackageStartupMessages(library(patchwork))

A <- readRDS("cache_arch.rds")
PF_STAR <- 3.0
m1 <- A$m1; s1 <- A$s1
th_star <- approx(m1$pF, m1$theta, PF_STAR)$y
area    <- A$theta_s - th_star

stopifnot(all(diff(m1$theta) <= 0), min(s1$s) >= 0)   # the claim, re-checked

# ------------------------------------------------------- (a) the flow, 0..100
bx <- function(x, y, w, h, fill = PAL[["paper"]], border = PAL[["rule"]], lw = 0.4)
  annotate("rect", xmin = x - w/2, xmax = x + w/2, ymin = y - h/2, ymax = y + h/2,
           fill = fill, colour = border, linewidth = lw)
ar <- function(x1, y1, x2, y2, col = PAL[["ink3"]])
  annotate("segment", x = x1, y = y1, xend = x2, yend = y2, colour = col,
           linewidth = 0.45, arrow = arrow(length = unit(3.6, "pt"), type = "closed"))

pa <- ggplot() + xlim(0, 146) + ylim(0, 100) +
  ## --- inputs
  lab(3, 92, "INPUTS", size = 1.95, family = FONT_S, colour = PAL[["ink3"]], hjust = 0) +
  bx(15, 66, 26, 34) +
  lab(15, 76, "sand   silt   clay", size = 2.55, family = FONT_M) +
  lab(15, 66, "organic carbon", size = 2.55, family = FONT_M) +
  lab(15, 56, "bulk density", size = 2.55, family = FONT_M) +
  bx(15, 26, 26, 20) +
  lab(15, 31, "pF", size = 2.7, family = FONT_M) +
  lab(15, 20, "the suction asked for", size = 2.2, colour = PAL[["ink2"]]) +
  ar(28.5, 62, 36, 52) + ar(28.5, 30, 36, 42) +
  ## --- trunk
  bx(45, 47, 18, 26, fill = PAL[["panel"]]) +
  lab(45, 52, "CNN1D", size = 2.9, family = FONT_S) +
  lab(45, 42, "shared trunk", size = 2.2, colour = PAL[["ink2"]]) +
  ## --- two heads
  ar(54.5, 53, 61, 72) + ar(54.5, 41, 61, 26) +
  bx(76, 78, 35, 20) +
  lab(76, 83, "θₛ", size = 3.1, family = FONT_M) +
  lab(76, 72, "saturated water content", size = 2.2, colour = PAL[["ink2"]]) +
  bx(76, 24, 35, 30, border = PAL[["hard"]], lw = 0.6) +
  lab(76, 33, "s(t)  at K knots", size = 2.55, family = FONT_M, colour = PAL[["hard"]]) +
  lab(76, 23, "passed through softplus", size = 2.2, colour = PAL[["ink2"]]) +
  lab(76, 14, "so the slope cannot be negative", size = 2.2,
      family = FONT_M, colour = PAL[["hard"]]) +
  ## --- into the equation
  ar(93.8, 78, 99, 60) + ar(93.8, 24, 99, 42) +
  ## the equation everything feeds, in the panel itself
  annotate("text", x = 122, y = 58,
           label = "theta(pF)==theta[s]-integral(softplus(s(t))*dt)",
           parse = TRUE, size = 3.5, family = FONT_M,
           colour = PAL[["ink"]]) +
  lab(122, 40, "the integral can only grow,\nso \u03b8 can only fall",
      size = 2.3, colour = PAL[["ink2"]]) +
  coord_cartesian(expand = FALSE, clip = "off") + theme_blank() +
  labs(title = "a   How one curve is built") +
  theme(plot.margin = margin(2, 2, 2, 2))

# ----------------------------------------------------- (b) the integrand
cut_s <- s1[s1$pF <= PF_STAR, ]
pb <- ggplot(s1, aes(pF, s)) +
  geom_area(data = cut_s, fill = PAL[["hard"]], alpha = 0.20) +
  geom_line(colour = PAL[["hard"]], linewidth = 0.8) +
  geom_hline(yintercept = 0, colour = PAL[["ink3"]], linewidth = 0.35) +
  annotate("segment", x = PF_STAR, xend = PF_STAR, y = 0,
           yend = approx(s1$pF, s1$s, PF_STAR)$y,
           colour = PAL[["hard"]], linewidth = 0.45, linetype = "22") +
  lab(-1.7, 0.145, sprintf("shaded area\n= %.3f", area), size = 2.5,
      family = FONT_M, colour = PAL[["hard"]], hjust = 0, vjust = 1) +
  lab(PF_STAR + 0.2, 0.013, "pF 3", size = 2.2, colour = PAL[["ink2"]], hjust = 0) +
  annotate("segment", x = 6.4, xend = 7.3, y = 0.147, yend = 0.163,
           colour = PAL[["ink3"]], linewidth = 0.35,
           arrow = arrow(length = unit(2.6, "pt"), type = "closed")) +
  lab(6.3, 0.142, "dry-end regime:\nthe slope is driven\nto a constant",
      size = 2.1, colour = PAL[["ink2"]], hjust = 1, vjust = 1) +
  scale_x_continuous(breaks = seq(-2, 7, 3), limits = c(-2, 7.6)) +
  scale_y_continuous(limits = c(0, 0.175)) +
  labs(title = "b   The integrand is never negative",
       x = "pF", y = "softplus( s(t) )") +
  theme_fig()

# ------------------------------------------------------ (c) the curve
pc <- ggplot(m1, aes(pF, theta)) +
  annotate("rect", xmin = -2, xmax = PF_STAR, ymin = th_star, ymax = A$theta_s,
           fill = PAL[["hard"]], alpha = 0.20) +
  geom_line(colour = PAL[["hard"]], linewidth = 0.9) +
  geom_point(data = A$obs, aes(pF, theta), shape = 21, size = 1.6,
             fill = "white", colour = PAL[["ink"]], stroke = 0.45) +
  geom_hline(yintercept = 0, colour = PAL[["ink3"]], linewidth = 0.35) +
  annotate("segment", x = -2, xend = PF_STAR, y = A$theta_s, yend = A$theta_s,
           colour = PAL[["ink3"]], linewidth = 0.35, linetype = "22") +
  lab(-1.8, A$theta_s + 0.028, "θₛ", size = 2.9, family = FONT_M, hjust = 0) +
  lab(PF_STAR + 0.25, (A$theta_s + th_star) / 2,
      sprintf("this drop is\nthat same area\n(%.3f)", area), size = 2.4,
      colour = PAL[["hard"]], family = FONT_M, hjust = 0) +
  lab(5.2, 0.33, "circles: the seven\nmeasured points", size = 2.1,
      colour = PAL[["ink2"]], hjust = 0, vjust = 1) +
  scale_x_continuous(breaks = seq(-2, 7, 3), limits = c(-2, 7.6)) +
  labs(title = "c   So the curve can only fall",
       x = "pF", y = expression(theta~(m^3~m^-3))) +
  theme_fig()

fig <- pa / (pb | pc) + plot_layout(heights = c(1, 1.32))
save_fig(fig, "fig01_architecture", 7.2, 4.9)
