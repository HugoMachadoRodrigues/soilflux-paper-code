## Figure 4 -- what the published weights do to the training problem.
##
## (a) the ablation (validation, monotone head; seeds 2026-2028, cap 300
##     epochs, early stopping as every other fit): accuracy with each physics
##     term switched off, and with the data term weighted tenfold.
## (b) the size of each term's gradient at initialisation and at the fitted
##     gamma = 1 networks (r07).
source("_design.R")
suppressPackageStartupMessages(library(patchwork))

C   <- readRDS("cache.rds")

# ------------------------------------------------------------- (a) ablation
a  <- C$ablation_v2$per_fit
LBL <- c(all_on  = "all four terms (published)",
         no_S4   = "without S4 (wet plateau)",
         no_S1   = "without S1 (dry-end linearity)",
         S2S3    = "S2 and S3 only",
         data10x = "all four, data term × 10")
a$lbl  <- factor(LBL[a$cell],  levels = rev(LBL))
a$collapsed <- a$sd_soils < 0.01
am <- do.call(rbind, lapply(split(a, a$cell), function(z)
  data.frame(cell = z$cell[1], lbl = z$lbl[1], R2_within = mean(z$R2_within),
             sd_lo = min(z$sd_soils), sd_hi = max(z$sd_soils),
             n_coll = sum(z$collapsed), collapsed = all(z$collapsed))))
ref <- C$validation_table
ref <- mean(ref$R2_within[ref$head == "monotone" & !ref$physics & ref$seed %in% 2026:2028])

a$col  <- ifelse(a$cell == "data10x", PAL[["ink2"]], GCOL[["g1"]])
am$col <- ifelse(am$cell == "data10x", PAL[["ink2"]], GCOL[["g1"]])
stopifnot(!any(am$collapsed))
pa <- ggplot(a, aes(R2_within, lbl)) +
  geom_vline(xintercept = ref, colour = GCOL[["nophys"]], linewidth = 0.4, linetype = "11") +
  geom_point(aes(colour = I(col)), size = 2, alpha = 0.55) +
  geom_point(data = am, aes(colour = I(col)), shape = 124, size = 5) +
  geom_text(data = am, aes(label = sprintf("%.3f", R2_within), colour = I(col)),
            nudge_y = 0.36, size = 2.3, family = FONT_M) +
  lab(ref - 0.004, 5.45, "no physics", size = 2.1, colour = GCOL[["nophys"]], hjust = 1) +
  scale_x_continuous(limits = c(0.38, 0.62), breaks = seq(0.4, 0.6, 0.05)) +
  scale_y_discrete(expand = expansion(add = c(0.5, 0.8))) +
  coord_cartesian(clip = "off") +
  labs(title = "a   Removing S1, S4 or both did not restore validation accuracy; weighting the data tenfold did",
       subtitle = sprintf("Monotone head at the published weights, validation pedons. Dots: seeds 2026–2028; bar: mean.\nNone of these fits collapsed (between-soil SD %.3f–%.3f).",
                          min(a$sd_soils), max(a$sd_soils)),
       x = "within-suction R²  (validation)", y = NULL) +
  theme_fig() + theme(axis.text.y = element_text(colour = PAL[["ink"]], size = 7.4),
                      panel.grid.major.y = element_blank())

# ----------------------------------------------- (b) gradient norm per term
## r07: global L2 norm of the gradient of each weighted term (gamma = 1) with
## respect to every trainable weight, mean of 20 training batches, before the
## optimiser's clipping; S1 evaluated on one curve per soil (soilFlux 0.2.1).
g <- C$gradients
g <- g[!g$s1_dropout & (g$state == "init" | (!is.na(g$tree) & g$tree == basename(MOD))), ]
TERMS <- c(data = "data (MSE)", S1 = "S1  dry-end linearity", S2 = "S2  θ(6.2) ≥ 0",
           S3 = "S3  θ(7.6) ≤ 0", S4 = "S4  wet plateau")
gl <- do.call(rbind, lapply(names(TERMS), function(k)
  data.frame(term = TERMS[[k]], state = ifelse(g$state == "init", "at initialisation",
                                               "fitted, published weights (3 seeds)"),
             norm = g[[k]])))
gl$term  <- factor(gl$term, levels = rev(TERMS))
zero <- gl[gl$norm <= 0, ]; gl <- gl[gl$norm > 0, ]
gm <- aggregate(norm ~ term + state, gl, function(x) exp(mean(log(x))))
gw <- reshape(gm, idvar = "term", timevar = "state", direction = "wide")
names(gw) <- c("term", "init", "fit")
SC <- c("at initialisation" = PAL[["ink"]], "fitted, published weights (3 seeds)" = GCOL[["g1"]])
s2 <- gw[gw$term == TERMS[["S2"]], ]
pb <- ggplot(gl, aes(norm, term)) +
  geom_segment(data = gw, aes(x = init, xend = fit, y = term, yend = term),
               colour = PAL[["rule"]], linewidth = 0.6,
               arrow = arrow(length = unit(3, "pt"), type = "closed")) +
  geom_point(data = gl[gl$state != "at initialisation", ], colour = GCOL[["g1"]], size = 1.9, alpha = 0.85) +
  geom_point(data = gl[gl$state == "at initialisation", ], shape = 21, fill = "white",
             colour = PAL[["ink"]], size = 2.1, stroke = 0.6) +
  { if (nrow(zero)) geom_text(data = unique(zero[, c("term", "state")])[1, , drop = FALSE],
                              aes(x = 1e-6, y = term, label = "zero in every state"),
                              hjust = 0, size = 2.1, family = FONT, colour = PAL[["ink2"]],
                              inherit.aes = FALSE) } +
  lab(s2$init, as.numeric(s2$term) + 0.42, "at initialisation", size = 2.1,
      colour = PAL[["ink"]], hjust = 0.5) +
  lab(s2$fit, as.numeric(s2$term) + 0.42, "after training (3 seeds)", size = 2.1,
      colour = GCOL[["g1"]], hjust = 0.5) +
  scale_x_log10(breaks = 10^seq(-6, 3, 3), labels = c("10⁻⁶", "10⁻³", "1", "10³"),
                limits = c(1e-6, 1e4)) +
  labs(title = "b   At initialisation the S2 gradient is over three orders of magnitude above the data gradient",
       subtitle = "Norm of each weighted term's gradient at the published weights (γ = 1), monotone head, mean of 20 training batches, before clipping.",
       x = "gradient norm (log scale)", y = NULL) +
  theme_fig() + theme(axis.text.y = element_text(colour = PAL[["ink"]], size = 7.4),
                      panel.grid.major.y = element_blank())

fig <- pa / pb + plot_layout(heights = c(1, 0.8)) +
  plot_annotation(caption = paste0(
    "S1: zero second difference of θ in pF 5–7.6; S2: θ(6.2) ≥ 0; S3: θ(7.6) ≤ 0; S4: flat θ in pF −2 to −0.3.\n",
    "Neither panel establishes a mechanism; they show where the published weights put the pressure on the fit."),
    theme = theme_fig())
save_fig(fig, "fig04_mechanism", 7.2, 5.2)
