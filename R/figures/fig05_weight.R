## Figure 5 -- what the penalty weight does, under each output head.
##
## Two things at once, because the paper argues from both: the weight barely
## moves accuracy under the monotone head and ruins it under the free head
## (a), and the free head's apparent perfect compliance at large weights is
## the degenerate solution, not a success (b). That second panel is the
## warning the Results section rests on.
source("_design.R")
suppressPackageStartupMessages({ library(patchwork); library(ggtext) })

MOD <- file.path(Sys.getenv("PTF_LDM_DIR",
                            unset = file.path(path.expand("~"), "ptf-ldm-build")),
                 "models")
lam <- utils::read.csv(file.path(MOD, "lambda_sensitivity.csv"))

MONO <- PAL[["hard"]]; FREE <- PAL[["soft"]]
lam$col   <- ifelse(lam$head == "monotone", MONO, FREE)
lam$degen <- lam$pct_flat_degenerate > 99
## draw the monotone series last so it stays visible where the two coincide
lam <- lam[order(lam$head == "monotone", lam$lambda45), ]

# ------------------------------------------------------------ (a) accuracy
pa <- ggplot(lam, aes(lambda45, R2_pooled, colour = col)) +
  geom_hline(yintercept = 0, colour = PAL[["ink3"]], linewidth = 0.35) +
  geom_line(aes(group = head), linewidth = 0.6) +
  geom_point(size = 2) +
  geom_point(data = lam[lam$degen, ], size = 3.6, shape = 21, stroke = 0.6,
             fill = NA, colour = PAL[["flag"]]) +
  scale_colour_identity() + scale_x_log10(breaks = c(1, 10, 100, 1000)) +
  lab(1.1, 0.95, "monotone integral", size = 2.4, family = FONT_M,
      colour = MONO, hjust = 0) +
  lab(1.1, -1.25, "free output head", size = 2.4, family = FONT_M,
      colour = FREE, hjust = 0) +
  lab(1000, -4.25, "circled: collapsed to θ ≡ 0", size = 2.1,
      colour = PAL[["flag"]], hjust = 1, vjust = 0) +
  coord_cartesian(ylim = c(-5.2, 1.1)) +
  labs(title = "a   Accuracy barely moves — under one head only",
       subtitle = sprintf("Monotone head: pooled R² spans %.3f over three orders of<br>magnitude. Free head: no weight gives a usable model.",
                          diff(range(lam$R2_pooled[lam$head == "monotone"]))),
       x = expression(lambda[4] == lambda[5]), y = expression(pooled~italic(R)^2)) +
  theme_fig() +
  theme(plot.subtitle = element_markdown(size = 7.9, colour = PAL[["ink2"]],
                                         lineheight = 1.3))

# ------------------------------------------- (b) are the constraints met?
ss <- rbind(
  transform(lam[, c("lambda45", "head", "col", "degen")],
            pct = lam$pct_S2_met, which = "S2:  θ(6.2) ≥ 0"),
  transform(lam[, c("lambda45", "head", "col", "degen")],
            pct = lam$pct_S3_met, which = "S3:  θ(7.6) ≤ 0"))

pb <- ggplot(ss, aes(lambda45, pct, colour = col)) +
  geom_line(aes(group = head), linewidth = 0.6) +
  geom_point(size = 1.9) +
  geom_point(data = ss[ss$degen, ], size = 3.4, shape = 21, stroke = 0.6,
             fill = NA, colour = PAL[["flag"]]) +
  facet_wrap(~which) +
  scale_colour_identity() + scale_x_log10(breaks = c(1, 10, 100, 1000)) +
  coord_cartesian(ylim = c(-5, 108)) +
  scale_y_continuous(breaks = c(0, 25, 50, 75, 100)) +
  labs(title = "b   And perfect compliance can mean nothing at all",
       subtitle = "Per cent of held-out curves meeting each dry-end constraint. The free head goes from satisfying S3 in no curve at all<br>to satisfying both in every curve \u2014 by predicting \u03b8 \u2261 0, which meets them at zero cost. The monotone head never reaches 100% on S2.",
       x = expression(lambda[4] == lambda[5]), y = "% of test curves") +
  theme_fig() +
  theme(plot.subtitle = element_markdown(size = 7.9, colour = PAL[["ink2"]],
                                         lineheight = 1.3),
        panel.spacing = unit(12, "pt"))

fig <- pa / pb + plot_layout(heights = c(1.15, 1))
save_fig(fig, "fig05_weight", 7.2, 6.2)
