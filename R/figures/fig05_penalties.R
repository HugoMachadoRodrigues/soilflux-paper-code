## Figure 5 -- what each of the four penalties asks. Schematic: two idealised
## curves per panel, one that is charged and one that is not; the orange part is
## what the penalty charges. No values on the vertical axis, because none is data.
source("_design.R"); suppressPackageStartupMessages(library(patchwork))
W <- GCOL[["g1"]]; N <- PAL[["ink"]]; G <- GCOL[["g0001"]]
panel <- function(k, what, where, xl, brk, bad, good, YL = c(-0.09, 0.26), layers = NULL, zone = FALSE) {
  x <- seq(max(xl[1], -2), min(xl[2], 7.6), length.out = 200)
  d <- data.frame(x, b = bad(x), g = good(x))
  ggplot(d, aes(x)) + (if (zone) zone_bad(-Inf, 0)) +
    annotate("segment", x = xl[1], xend = xl[2], y = 0, yend = 0, colour = PAL[["ink3"]], linewidth = 0.4) +
    layers(d) + geom_line(aes(y = g), colour = G, linewidth = 1, linetype = "22") +
    geom_line(aes(y = b), colour = N, linewidth = 1) +
    coord_cartesian(xlim = xl, ylim = YL, expand = FALSE) + scale_pf(breaks = brk) +
    scale_y_continuous(breaks = 0, labels = "0") +
    labs(title = paste0(k, "  ", what), subtitle = where, x = XPF, y = expression("Water content,"~theta)) + theme_fig() +
    theme(plot.title = element_text(size = 9.4, margin = margin(b = 1)), panel.grid.major = element_blank(),
          plot.subtitle = element_text(size = 8.3, margin = margin(b = 5)), plot.margin = margin(4, 9, 4, 4))
}
dry <- c(4.2, 7.9)
ex  <- function(x, a, b, r) b + (a - b) * exp(-(x - 4.2) / r)
p1 <- panel("S1", "Straight", "between pF 5 and 7.6", dry, 5:7,
  function(x) 0.215 * (1 - ((x - 4.2) / 3.4))^2.6, function(x) { b5 <- 0.215 * (1 - 0.8/3.4)^2.6
    ifelse(x < 5, 0.215 * (1 - ((x - 4.2) / 3.4))^2.6, b5 * (7.6 - x) / 2.6) },
  layers = function(d) geom_ribbon(data = d[d$x >= 5, ], aes(ymin = b, ymax = g), fill = W, alpha = 0.5))
f2 <- function(x) ex(x, 0.2, -0.11, 1.45); g2 <- function(x) 0.2 * ((7.6 - x) / 3.4)^1.3
p2 <- panel("S2", "Not below zero", "at pF 6.2", dry, 5:7, f2, g2, zone = TRUE,
  layers = function(d) annotate("segment", x = 6.2, xend = 6.2, y = 0, yend = f2(6.2), colour = W, linewidth = 2.6))
f3 <- function(x) ex(x, 0.2, 0.075, 0.9)
p3 <- panel("S3", "Not above zero", "at oven dryness, pF 7.6", dry, 5:7, f3, g2,
  layers = function(d) annotate("segment", x = 7.6, xend = 7.6, y = 0, yend = f3(7.6), colour = W, linewidth = 2.6))
f4 <- function(x) 0.47 - 0.045 * (x + 2) - 0.004 * (x + 2)^2; g4 <- function(x) 0.40 - 0.02 * pmax(0, x + 0.3)^1.7
p4 <- panel("S4", "Flat", "between pF −2 and −0.3", c(-2, 1.7), -2:1, f4, g4, YL = c(0.24, 0.52),
  layers = function(d) geom_ribbon(data = d[d$x <= -0.3, ], aes(ymin = b, ymax = 0.47), fill = W, alpha = 0.5))
k  <- data.frame(x = c(0, 0.27, 0.53), t = c("curve that is penalised", "curve that is not", "what the penalty charges"))
pk <- ggplot(k) + annotate("segment", x = 0, xend = 0.035, y = 0, yend = 0, colour = N, linewidth = 1) +
  annotate("segment", x = 0.27, xend = 0.305, y = 0, yend = 0, colour = G, linewidth = 1, linetype = "22") +
  annotate("segment", x = 0.505, xend = 0.53, y = 0, yend = 0, colour = W, linewidth = 3.4) +
  geom_text(aes(c(0.045, 0.315, 0.54), 0, label = t), hjust = 0, size = 3, family = FONT_M) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + theme_blank() + theme(plot.margin = margin(0, 4, 2, 30))
row <- p1 + p2 + p3 + p4 + plot_layout(nrow = 1, axis_titles = "collect")
save_fig(pk / row + plot_layout(heights = c(0.08, 1)), "fig05_penalties", 7.2, 2.75)
