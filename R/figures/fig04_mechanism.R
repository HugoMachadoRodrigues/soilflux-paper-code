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

pa <- ggplot(a, aes(R2_within, lbl)) +
  geom_vline(xintercept = ref, colour = PAL[["ink3"]], linewidth = 0.4, linetype = "22") +
  geom_vline(xintercept = 0, colour = PAL[["rule"]], linewidth = 0.4) +
  geom_segment(data = am, aes(x = 0, xend = R2_within, yend = lbl,
                   colour = collapsed), linewidth = 0.5) +
  geom_point(aes(colour = collapsed), size = 1.9, alpha = 0.85) +
  geom_text(data = am, aes(label = sprintf("SD between soils %s; collapsed %d of 3",
                                           ifelse(sd_hi < 0.01, sprintf("%.4f–%.4f", sd_lo, sd_hi),
                                                  sprintf("%.3f–%.3f", sd_lo, sd_hi)), n_coll),
                x = 0.64), hjust = 0, size = 2.05,
            family = FONT, colour = PAL[["ink2"]]) +
  scale_colour_manual(values = c(`TRUE` = PAL[["flag"]], `FALSE` = PAL[["hard"]])) +
  lab(ref - 0.01, 0.45, "no physics, mean of 3 seeds", size = 2.05, colour = PAL[["ink2"]],
      hjust = 1, vjust = 0.5) +
  scale_x_continuous(limits = c(-0.25, 1.12), breaks = seq(-0.2, 0.6, 0.2)) +
  coord_cartesian(clip = "off") +
  labs(title = "a   Removing S1, S4 or both did not restore validation accuracy; weighting the data tenfold did",
       subtitle = "Validation, monotone head, published weights. Points: seeds 2026–2028, line to their mean.\nRed: collapsed (between-soil SD < 0.01).",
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
SC <- c("at initialisation" = PAL[["flag"]], "fitted, published weights (3 seeds)" = PAL[["hard"]])
pb <- ggplot(gl, aes(norm, term, colour = state)) +
  geom_point(size = 1.9, alpha = 0.85) +
  { if (nrow(zero)) geom_text(data = unique(zero[, c("term", "state")])[1, , drop = FALSE],
                              aes(x = 1e-6, y = term, label = "zero in every state"),
                              hjust = 0, size = 2.1, family = FONT, colour = PAL[["ink2"]],
                              inherit.aes = FALSE) } +
  scale_colour_manual(values = SC, name = NULL) +
  scale_x_log10(breaks = 10^seq(-6, 3, 3), labels = c("10⁻⁶", "10⁻³", "1", "10³"),
                limits = c(1e-6, 1e4)) +
  labs(title = "b   At initialisation the S2 gradient is over three orders of magnitude above the data gradient",
       subtitle = "Norm of each weighted term's gradient (γ = 1), monotone head, mean of 20 training batches, before clipping.",
       x = "gradient norm (log scale)", y = NULL) +
  theme_fig() + theme(axis.text.y = element_text(colour = PAL[["ink"]], size = 7.4),
                      panel.grid.major.y = element_blank(), legend.position = "bottom")

fig <- pa / pb + plot_layout(heights = c(1, 0.8)) +
  plot_annotation(caption = paste0(
    "S1: zero second difference of θ in pF 5–7.6; S2: θ(6.2) ≥ 0; S3: θ(7.6) ≤ 0; S4: flat θ in pF −2 to −0.3.\n",
    "Neither panel establishes a mechanism; they show where the published weights put the pressure on the fit."),
    theme = theme_fig())
save_fig(fig, "fig04_mechanism", 7.2, 5.2)
