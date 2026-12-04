## Figure 3 -- the weight scale: at the published weights the physics terms
## draw the soils' curves together and cost accuracy; scaled down, they do not.
##
## (a) every common test horizon, seed-2026 fits, drawn over the domain the
##     model is asked about; the observed spread is the grey cloud of points.
## (b, c) VALIDATION results over the weight scale gamma, every seed fitted:
##     gamma = 1, 0.01 and 0.001 have three seeds (stage 2), 0.1 has one.
source("_design.R")
suppressPackageStartupMessages(library(patchwork))

C    <- readRDS("cache.rds")
PF   <- C$pf
MEAS <- range(C$obs_test$pF)

# ------------------------------------------------ (a) all test curves, 3 weights
long_curves <- function(k, lbl) {
  m <- C$curves[[k]]
  data.frame(model = lbl, id = rep(rownames(m), each = length(PF)),
             pF = rep(PF, nrow(m)), theta = as.vector(t(m)))
}
LBL <- c(mono_nophys = "no physics  (γ = 0)", mono_g0001 = "γ = 0.001  (selected)",
         mono_g1 = "published weights  (γ = 1)")
d <- do.call(rbind, Map(long_curves, names(LBL), LBL))
d$model <- factor(d$model, levels = LBL)
COLM <- setNames(unname(GCOL[c("nophys", "g0001", "g1")]), LBL)
ob <- C$obs_test
ob <- do.call(rbind, lapply(LBL, function(l) transform(ob, model = l)))
ob$model <- factor(ob$model, levels = LBL)

## spread of the predictions between soils at pF 2.5, same records each panel
sp <- sapply(names(LBL), function(k) {
  j <- which.min(abs(PF - 2.5)); sd(C$curves[[k]][, j]) })
sp_obs <- sd(C$obs_test$theta_n[abs(C$obs_test$pF - 2.53) < 0.05])
ann <- data.frame(model = factor(LBL, levels = LBL), pF = 7.5, theta = 0.92,
                  txt = sprintf("spread between soils at pF 2.5:\n%.3f  (measured %.3f)", sp, sp_obs))
zone <- data.frame(model = factor(LBL[1], levels = LBL),
                   x = c(-0.1, mean(MEAS), 5.9), y = -0.36,
                   txt = c("extrapolated", "measured", "extrapolated"))

pa <- ggplot(d, aes(pF, theta)) +
  annotate("rect", xmin = MEAS[1], xmax = MEAS[2], ymin = -Inf, ymax = Inf,
           fill = PAL[["panel"]]) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0,
           fill = PAL[["flag"]], alpha = 0.05) +
  geom_hline(yintercept = 0, colour = PAL[["ink3"]], linewidth = 0.3) +
  geom_line(aes(group = id, colour = model), linewidth = 0.18, alpha = 0.16) +
  geom_point(data = ob, aes(pF, theta_n), colour = PAL[["ink"]], size = 0.35,
             alpha = 0.22, stroke = 0, position = position_jitter(width = 0.04, height = 0, seed = 1)) +
  geom_text(data = ann, aes(label = txt), size = 2.1, family = FONT, hjust = 1, vjust = 1,
            colour = PAL[["ink2"]], lineheight = 1.1) +
  geom_text(data = zone, aes(x, y, label = txt), size = 2.0, family = FONT,
            colour = PAL[["ink2"]]) +
  scale_colour_manual(values = COLM) +
  facet_wrap(~ model, nrow = 1) +
  scale_x_continuous(breaks = seq(-2, 7, 3)) +
  coord_cartesian(ylim = c(-0.4, 0.95)) +
  labs(title = "a   The weights reshape the curves where nothing was measured",
       subtitle = sprintf("All %d test horizons, monotone head, seed 2026. Dots: the measurements. Tinted: θ < 0, physically impossible.",
                          nrow(C$curves$mono_g1)),
       x = "pF  (log10 of suction in cm)", y = expression(theta~(m^3~m^-3))) +
  theme_fig() + theme(strip.text = element_text(family = FONT_S))
pa <- pa + theme(strip.text = element_text(family = FONT_S, colour = PAL[["ink"]]))

# ------------------------------------------- (b, c) validation over gamma
v <- C$validation_table
v <- v[v$form == "inequality", ]
v$degenerate <- v$curves_flat >= 1 | !(v$spread_ratio >= 0.5)
HEADL <- c(monotone = "monotone head", integral = "signed-integral head")
ph  <- v[v$physics & v$head != "sigmoid", ]
ref <- aggregate(cbind(R2_within, spread_ratio) ~ head, v[!v$physics & v$head != "sigmoid", ], mean)
mn  <- aggregate(cbind(R2_within, spread_ratio) ~ head + gamma, ph, mean)
ph$col <- gamma_col(ph$gamma)

gpanel <- function(y, ylab, ttl, ylim, extra = NULL) {
  ggplot(ph, aes(gamma, .data[[y]])) +
    extra +
    geom_hline(yintercept = mean(ref[[y]]), colour = GCOL[["nophys"]],
               linewidth = 0.4, linetype = "11") +
    geom_line(data = mn, aes(linetype = head), colour = PAL[["ink2"]], linewidth = 0.5) +
    geom_point(aes(fill = I(col), shape = head), colour = "white", size = 2.1, stroke = 0.35,
               position = position_jitter(width = 0.03, height = 0, seed = 2)) +
    scale_shape_manual(values = c(monotone = 21, integral = 24)) +
    scale_linetype_manual(values = c(monotone = "solid", integral = "42")) +
    scale_x_log10(breaks = c(0.001, 0.01, 0.1, 1), labels = c("0.001", "0.01", "0.1", "1\npublished"),
                  expand = expansion(mult = 0.12)) +
    coord_cartesian(ylim = ylim) +
    labs(title = ttl, x = "physics weight scale  γ  (log)", y = ylab) + theme_fig()
}
endlab <- function(y, dy = c(0, 0)) {
  e <- mn[mn$gamma == 1, ]; e <- e[match(c("monotone", "integral"), e$head), ]
  list(lab(1.25, e[[y]][1] + dy[1], "monotone", size = 2.2, colour = PAL[["ink2"]], hjust = 0),
       lab(1.25, e[[y]][2] + dy[2], "signed\nintegral", size = 2.2, colour = PAL[["ink2"]], hjust = 0))
}
r0 <- mean(ref$R2_within)
pb <- gpanel("R2_within", "within-suction R²  (validation)",
             "b   Accuracy returns as the weights shrink", c(0.2, 0.66)) +
  endlab("R2_within") +
  lab(0.13, r0 + 0.022, "dotted: no physics, either head", size = 2.1,
      colour = GCOL[["nophys"]], hjust = 0) +
  lab(0.00105, 0.30, sprintf("sigmoid head with physics:\nR² %.1f at every γ (off scale)",
                             mean(v$R2_within[v$physics & v$head == "sigmoid"])),
      size = 2.1, colour = PAL[["ink2"]], hjust = 0, vjust = 1) +
  coord_cartesian(ylim = c(0.2, 0.66), clip = "off") +
  theme(plot.margin = margin(4, 34, 4, 4))
pc <- gpanel("spread_ratio", "SD(predicted) / SD(measured), pF 2.5",
             "c   Neither integral head collapsed (S3 ≤ 0)", c(0, 1),
             extra = annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = 0.5,
                              fill = PAL[["flag"]], alpha = 0.06)) +
  endlab("spread_ratio", c(-0.055, -0.03)) +
  geom_hline(yintercept = 0.5, colour = PAL[["flag"]], linewidth = 0.35) +
  lab(0.00105, 0.30, "below 0.5: degenerate, every soil\ngets nearly the same curve\n(rule fixed before any γ < 1 fit)",
      size = 2.1, colour = PAL[["flag"]], hjust = 0, vjust = 1) +
  lab(0.0011, mean(ref$spread_ratio) - 0.07, "dotted: no physics, either head", size = 2.1,
      colour = GCOL[["nophys"]], hjust = 0) +
  coord_cartesian(ylim = c(0, 1), clip = "off") +
  theme(plot.margin = margin(4, 34, 4, 4))

fig <- pa / (pb | pc) + plot_layout(heights = c(1, 1.05)) +
  plot_annotation(caption = paste0(
    "b, c: validation pedons, one point per fitted seed (three seeds at γ = 1, 0.01 and 0.001, one at 0.1); lines join the means.\n",
    "γ multiplies all four physics weights together, keeping the published ratios; point colour follows γ, as in every figure.\n",
    "c shows the two integral heads only; the sigmoid head with physics did collapse (Table 1)."),
    theme = theme_fig())
suppressWarnings(save_fig(fig, "fig03_collapse", 7.2, 5.8))
