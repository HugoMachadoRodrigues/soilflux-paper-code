## Figure 6 -- the effect of the physics weight on whole curves and on accuracy.
source("_design.R"); suppressPackageStartupMessages(library(patchwork))
C <- readRDS("cache.rds"); PF <- C$pf; MEAS <- range(C$obs_test$pF)
K <- c(mono_nophys = "No physics (γ = 0)", mono_g0001 = "Weak physics (γ = 0.001)", mono_g1 = "Published weights (γ = 1)")
KC <- setNames(unname(GCOL[c("nophys", "g0001", "g1")]), K)
d <- do.call(rbind, lapply(names(K), function(k) { m <- C$curves[[k]]
  data.frame(model = K[[k]], id = rep(rownames(m), each = 200), pF = rep(PF, nrow(m)), theta = as.vector(t(m))) }))
d$model <- factor(d$model, K)
md <- aggregate(theta ~ pF + model, d, median)
om <- aggregate(theta_n ~ pF, C$obs_test, function(x) quantile(x, c(.1, .5, .9))); om <- data.frame(pF = om$pF, om$theta_n)
names(om)[-1] <- c("lo", "m", "hi"); f1 <- factor(K[1], K)
pa <- ggplot(d, aes(pF, theta)) + band_meas(MEAS, 0) + zone_bad(-Inf, 0) +
  geom_line(aes(group = id, colour = model), linewidth = 0.16, alpha = 0.22) +
  annotate("segment", x = -2, xend = 7.6, y = 0, yend = 0, colour = PAL[["ink2"]], linewidth = 0.35) +
  geom_line(data = md, colour = "white", linewidth = 2) + geom_line(data = md, aes(colour = model), linewidth = 1.1) +
  geom_linerange(data = om, aes(x = pF, ymin = lo, ymax = hi), inherit.aes = FALSE, linewidth = 0.4) +
  geom_point(data = om, aes(pF, m), shape = 21, fill = "white", size = 1.6, stroke = 0.6) +
  geom_text(data = data.frame(model = f1, pF = c(-1.8, 2.98), theta = c(-0.17, 0.79), t = c("impossible", "measured"), c = c(PAL[["flag"]], PAL[["ink"]])),
            aes(label = t, colour = NULL), colour = c(PAL[["flag"]], PAL[["ink"]]), size = 2.7, family = FONT_M, hjust = c(0, 0.5)) +
  scale_colour_manual(values = KC) + facet_wrap(~ model) + scale_pf(breaks = seq(-2, 7, 1), expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(-0.2, 0.8, 0.2), labels = minus) + coord_cartesian(ylim = c(-0.22, 0.86), expand = FALSE) +
  labs(title = "(a)", x = XPF, y = YTH) + theme_fig() + theme(panel.spacing = unit(12, "pt"))
stopifnot(min(d$theta) > -0.5)
message(sprintf("  drawn range %.2f to %.2f", min(d$theta), max(d$theta)))
v <- C$validation_table; v <- v[v$form == "inequality" & v$head != "sigmoid", ]
ph <- v[v$physics, ]; ref <- colMeans(v[!v$physics & v$head == "monotone", c("R2_within", "spread_ratio")])
mn <- aggregate(cbind(R2_within, spread_ratio) ~ head + gamma, ph, mean)
HL <- c(monotone = "monotone", integral = "signed")
gp <- function(y, t, yl, ylim, off, ref_dy) { e <- mn[mn$gamma == 1, ]
  ggplot(ph, aes(gamma, .data[[y]])) + (if (y == "spread_ratio") annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = 0.5, fill = PAL[["flag"]], alpha = 0.10)) +
    geom_hline(yintercept = ref[[y]], colour = GCOL[["nophys"]], linewidth = 0.6, linetype = "22") +
    lab(1.0, ref[[y]] + ref_dy, "no physics", size = 2.7, family = FONT_M, colour = GCOL[["nophys"]], hjust = 1) +
    geom_line(data = mn, aes(linetype = head), colour = PAL[["ink2"]], linewidth = 0.6) +
    geom_point(aes(fill = I(gamma_col(gamma)), shape = head), colour = "white", size = 2.6, stroke = 0.4,
               position = position_jitter(width = 0.04, height = 0, seed = 2)) +
    geom_text(data = e, aes(x = 1.25, y = .data[[y]] + off[head], label = HL[head]), hjust = 0, size = 2.7, family = FONT_M) +
    scale_shape_manual(values = c(monotone = 21, integral = 24)) + scale_linetype_manual(values = c(monotone = "solid", integral = "42")) +
    scale_x_log10(breaks = c(0.001, 0.01, 0.1, 1), labels = c("0.001\nselected", "0.01", "0.1", "1\npublished"), expand = expansion(mult = c(0.06, 0.05))) +
    coord_cartesian(ylim = ylim, clip = "off") + labs(title = t, x = "Physics weight, γ", y = yl) + theme_fig() + theme(plot.margin = margin(4, 48, 4, 4)) }
pb <- gp("R2_within", "(b)", expression("Accuracy within suctions,"~italic(R)[w]^2), c(0.2, 0.66), c(monotone = 0, integral = 0), 0.027)
pc <- gp("spread_ratio", "(c)", expression("Spread between soils,"~kappa), c(0, 1.02), c(monotone = 0, integral = 0), 0.06) +
  lab(0.001, 0.08, "degenerate", size = 2.7, family = FONT_M, colour = PAL[["flag"]], hjust = 0)
save_fig(wrap_elements(full = pa) / (pb | pc) + plot_layout(heights = c(1.1, 1)), "fig06_collapse", 7.2, 5.6)
