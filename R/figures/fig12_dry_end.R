## Figure 12 -- the external dry end: predicted against measured beyond the
## wilting point, and error and bias along the whole range of suction.
source("_design.R"); suppressPackageStartupMessages(library(patchwork))
X <- readRDS(file.path(MOD, "dry_end_results.rds")); D <- X$dry; W <- X$wet
ST <- c("monotone_nophys_l4-1000_l5-1000_in", "monotone_phys_l4-1000_l5-1000_in_g0.001", "monotone_phys_l4-1000_l5-1000_in", "Rosetta3_H3")
ids <- function(i) if (i == 4) ST[4] else sprintf("%s_s%d", ST[i], 2026:2028)
a <- do.call(rbind, lapply(1:4, function(i) data.frame(model = CORE[[i]], obs = D$theta, pred = X$pred_dry[[ids(i)[1]]], pF = D$pF)))
a$model <- factor(a$model, CORE); LY <- c(-0.27, 0.45); message(sprintf("  predicted %.3f to %.3f", min(a$pred), max(a$pred))); stopifnot(all(a$pred > LY[1] & a$pred < LY[2]), max(a$obs) < 0.27)
f1 <- factor(CORE[1], CORE)
pa <- ggplot(a, aes(obs, pred)) + zone_bad(-Inf, 0) + annotate("segment", x = 0, xend = 0.27, y = 0, yend = 0, colour = PAL[["ink2"]], linewidth = 0.35) +
  geom_point(aes(colour = pF), size = 0.75, alpha = 0.75, stroke = 0) +
  annotate("segment", x = 0, y = 0, xend = 0.27, yend = 0.27, colour = PAL[["ink"]], linewidth = 0.5, linetype = "22") +
  geom_text(data = data.frame(model = f1, obs = c(0.26, 0.262), pred = c(0.15, -0.24), t = c("1:1", "below zero")), aes(label = t), hjust = 1, size = 2.7, family = FONT_M, colour = c(PAL[["ink"]], PAL[["flag"]])) +
  scale_colour_gradientn(colours = c("#9CC3DE", "#3F86B5", "#0D3B5C", "#04121D"), breaks = c(4.5, 5, 5.5, 6), name = "Suction, pF") +
  facet_wrap(~ model, nrow = 1) + coord_cartesian(xlim = c(0, 0.27), ylim = LY, expand = FALSE) +
  scale_x_continuous(breaks = c(0, 0.1, 0.2)) + scale_y_continuous(breaks = seq(-0.2, 0.4, 0.1), labels = minus) +
  labs(title = "(a)", x = expression("Measured water content"~(m^3~m^-3)), y = expression("Predicted"~(m^3~m^-3))) + theme_fig() +
  theme(panel.spacing = unit(11, "pt"), strip.text = element_text(size = 8.4), legend.position = "top", legend.justification = "right", legend.margin = margin(0, 0, -6, 0),
        legend.title = element_text(size = 7.8, colour = PAL[["ink2"]]), legend.text = element_text(size = 7.6), legend.key.width = unit(24, "pt"), legend.key.height = unit(6, "pt"), legend.title.position = "left")
## error along suction: the wet part at the archive's suctions, the dry part in
## bins of 0.35 pF; groups of fewer than 30 points are not drawn
br <- seq(4.2, 6.3, length.out = 7); D$b <- cut(D$pF, br, include.lowest = TRUE); stopifnot(!anyNA(D$b))
KM <- c(CORE, clip = "No physics, clipped at zero")
KM <- KM[c(1, 5, 2, 3, 4)]; KC <- c(CCOL, setNames(GCOL[["clip"]], KM[[2]])); KL <- c(CLTY, setNames("22", KM[[2]]))
one <- function(i, clip = FALSE) do.call(rbind, lapply(ids(i), function(m) { q <- function(p) if (clip) pmax(p, 0) else p
  rw <- split(q(X$pred_wet[[m]]) - W$theta, round(W$pF, 2)); rd <- split(q(X$pred_dry[[m]]) - D$theta, D$b); mp <- tapply(D$pF, D$b, mean)
  z <- rbind(data.frame(pF = as.numeric(names(rw)), n = lengths(rw), rmse = sapply(rw, function(e) sqrt(mean(e^2))), bias = sapply(rw, mean)),
             data.frame(pF = mp, n = lengths(rd), rmse = sapply(rd, function(e) sqrt(mean(e^2))), bias = sapply(rd, mean)))
  data.frame(model = if (clip) KM[[2]] else CORE[[i]], z) }))
s <- rbind(one(1), one(1, TRUE), one(2), one(3), one(4)); s <- s[s$n >= 30, ]
s <- aggregate(cbind(rmse, bias) ~ model + pF, s, mean); s$model <- factor(s$model, KM)
print(reshape(s[c("model", "pF", "bias")], idvar = "pF", timevar = "model", direction = "wide"), digits = 2)
s <- s[!(s$model == KM[[2]] & s$pF < 4.2), ]
ln <- function(y, t, yl, sc) ggplot(s, aes(pF, .data[[y]], colour = model, linetype = model)) +
  annotate("rect", xmin = 1.6, xmax = WP, ymin = -Inf, ymax = Inf, fill = "#E6EBEF") +
  annotate("segment", x = 1.6, xend = 6.35, y = 0, yend = 0, colour = PAL[["ink2"]], linewidth = 0.4) +
  geom_line(linewidth = 0.9) + geom_point(data = s[s$model != KM[[2]], ], size = 1.5) +
  scale_colour_manual(values = KC, breaks = unname(KM)) + scale_linetype_manual(values = KL, breaks = unname(KM)) + scale_x_continuous(breaks = 2:6, limits = c(1.6, 6.35), expand = c(0, 0)) + sc +
  labs(title = t, x = XPF, y = yl) + theme_fig() + key_top + guides(colour = guide_legend(nrow = 1), linetype = guide_legend(nrow = 1)) + theme(legend.key.width = unit(21, "pt"), legend.text = element_text(size = 7.8))
pb <- ln("rmse", "(b)", expression("RMSE"~(m^3~m^-3)), scale_y_continuous(limits = c(0, 0.15), breaks = seq(0, 0.15, 0.05), expand = c(0, 0))) +
  lab((1.6 + WP) / 2, 0.14, "range of the training data", size = 2.7, family = FONT_M, colour = PAL[["ink2"]])
pc <- ln("bias", "(c)", expression("Mean error"~(m^3~m^-3)), scale_y_continuous(limits = c(-0.1, 0.085), breaks = seq(-0.1, 0.05, 0.05), labels = minus, expand = c(0, 0))) +
  lab(1.75, 0.075, "too wet", size = 2.7, family = FONT_M, colour = PAL[["ink2"]], hjust = 0) + lab(1.75, -0.09, "too dry", size = 2.7, family = FONT_M, colour = PAL[["ink2"]], hjust = 0)
low <- wrap_elements(full = (pb | pc) + plot_layout(guides = "collect") & theme(legend.position = "top", legend.justification = "left"))
save_fig(wrap_elements(full = pa) / low + plot_layout(heights = c(1, 1.1)), "fig12_dry_end", 7.2, 5.9)
