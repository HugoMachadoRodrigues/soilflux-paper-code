## Figure 4 -- where the pooled accuracy actually comes from, and which
## texture classes it is safe to read.
##
## A pooled R2 over a continuous PTF is flattered by the shape of the
## retention curve, which is nearly the same for every soil. The figure
## separates that from the thing a pedotransfer function exists to do: tell
## soils apart at a given suction.
source("_design.R")
suppressPackageStartupMessages({ library(patchwork); library(ggtext) })

B   <- Sys.getenv("PTF_LDM_DIR", unset = file.path(path.expand("~"), "ptf-ldm-build"))
cmp <- readRDS(file.path(B, "models", "model_comparison.rds"))
te  <- as.data.frame(cmp$primary$test)
obs <- te$theta_n; prd <- as.numeric(cmp$primary$preds$M1)

R2 <- function(o, p) 1 - sum((o - p)^2) / sum((o - mean(o))^2)
null_pred <- ave(obs, te$matric_head, FUN = mean)   # "predict the suction mean"
r2_pool   <- R2(obs, prd)
r2_within <- 1 - sum((obs - prd)^2) / sum((obs - null_pred)^2)
f_between <- var(null_pred) / var(obs)

# ------------------------------------------------ (a) the scatter, by suction
pa <- ggplot(data.frame(o = obs, p = prd, pF = te$pF), aes(o, p, colour = pF)) +
  geom_abline(slope = 1, intercept = 0, colour = PAL[["ink3"]], linewidth = 0.4) +
  geom_point(size = 0.55, alpha = 0.45, stroke = 0) +
  scale_colour_viridis_c(option = "mako", direction = -1, begin = 0.08, end = 0.80,
                         name = "pF", guide = guide_colourbar(
                           barwidth = unit(0.18, "cm"), barheight = unit(1.5, "cm"),
                           ticks = FALSE, frame.colour = NA)) +
  lab(0.015, 0.595, "each band is one\nof the seven suctions", size = 2.1,
      colour = PAL[["ink2"]], hjust = 0, vjust = 1) +
  coord_equal(xlim = c(0, 0.62), ylim = c(0, 0.62)) +
  labs(title = "a   The pooled scatter is layered by suction",
       subtitle = "Much of the agreement is knowing which end of<br>the curve a point sits at",
       x = expression(observed~theta~(m^3~m^-3)),
       y = expression(predicted~theta~(m^3~m^-3))) +
  theme_fig() +
  theme(legend.position = "inside", legend.position.inside = c(0.88, 0.26),
        legend.text = element_text(size = 6.2, colour = PAL[["ink3"]]),
        legend.title = element_text(size = 6.8, colour = PAL[["ink2"]],
                                    family = FONT_M),
        plot.subtitle = element_markdown(size = 7.9, colour = PAL[["ink2"]],
                                         lineheight = 1.3))

# ------------------------------------------- (b) skill at each suction alone
by_h <- do.call(rbind, lapply(split(seq_along(obs), te$matric_head), function(i)
  data.frame(pF = te$pF[i[1]], n = length(i), r2 = R2(obs[i], prd[i]))))

pb <- ggplot(by_h, aes(pF, r2)) +
  geom_hline(yintercept = r2_pool, colour = PAL[["ink3"]], linewidth = 0.4,
             linetype = "22") +
  geom_hline(yintercept = r2_within, colour = PAL[["soft"]], linewidth = 0.4,
             linetype = "22") +
  geom_line(colour = PAL[["ink3"]], linewidth = 0.4) +
  geom_point(aes(size = n), colour = PAL[["hard"]]) +
  scale_size_continuous(range = c(1.3, 3.4), guide = "none") +
  lab(4.25, r2_pool + 0.035, sprintf("pooled R²  %.3f", r2_pool), size = 2.3,
      colour = PAL[["ink2"]], hjust = 1, family = FONT_M) +
  lab(4.25, r2_within + 0.035, sprintf("within-suction R²  %.3f", r2_within),
      size = 2.3, colour = PAL[["soft"]], hjust = 1, family = FONT_M) +
  coord_cartesian(ylim = c(0, 0.85), xlim = c(1.7, 4.3)) +
  labs(title = "b   No single suction reaches the pooled value",
       subtitle = "Point area: measurements at that suction",
       x = "pF", y = expression(italic(R)^2~at~that~suction)) +
  theme_fig()

# ------------------------------------------------- (c) the variance, split up
vp <- data.frame(
  part = factor(c("between suctions", "within, explained", "within, unexplained"),
                levels = c("between suctions", "within, explained",
                           "within, unexplained")),
  frac = c(f_between, (1 - f_between) * r2_within,
           (1 - f_between) * (1 - r2_within)))
vp$col <- c(PAL[["ink3"]], PAL[["hard"]], "#E3C9BF")
vp$xmid <- cumsum(vp$frac) - vp$frac / 2

pc <- ggplot(vp) +
  geom_rect(aes(xmin = cumsum(frac) - frac, xmax = cumsum(frac),
                ymin = 0, ymax = 1, fill = col), colour = "white", linewidth = 0.6) +
  geom_text(aes(x = xmid, y = 0.5, label = sprintf("%.0f%%", 100 * frac)),
            colour = "white", family = FONT_S, size = 2.7) +
  geom_text(aes(x = xmid, y = -0.22, label = sub(", ", ",\n", part)),
            colour = PAL[["ink2"]], family = FONT, size = 2.15, lineheight = 1.1,
            vjust = 1) +
  scale_fill_identity() +
  coord_cartesian(xlim = c(0, 1), ylim = c(-0.95, 1.05), expand = FALSE) +
  labs(title = "c   Where the variance in θ lives",
       subtitle = "Half is curve shape, which any monotone model gets right") +
  theme_blank()

# ------------------------------------------ (d) which classes can be read
cls <- do.call(rbind, lapply(split(seq_along(obs), te$Texture), function(i)
  data.frame(Texture = te$Texture[i[1]], n = length(i),
             r2 = if (length(i) > 2) R2(obs[i], prd[i]) else NA_real_)))
cls <- cls[!is.na(cls$r2), ]
cls$thin <- cls$n < 100

pd <- ggplot(cls, aes(n, r2)) +
  ## finite bounds: -Inf or 0 on a log scale produces NaNs and a warning
  annotate("rect", xmin = min(cls$n) * 0.72, xmax = 100, ymin = -Inf, ymax = Inf,
           fill = PAL[["panel"]], colour = NA) +
  geom_hline(yintercept = r2_pool, colour = PAL[["ink3"]], linewidth = 0.4,
             linetype = "22") +
  geom_point(aes(colour = ifelse(thin, PAL[["ink3"]], PAL[["hard"]])), size = 1.8) +
  ggrepel::geom_text_repel(aes(label = Texture), size = 2.1, family = FONT,
                           colour = PAL[["ink2"]], seed = 1, box.padding = 0.22,
                           min.segment.length = 0.4, segment.size = 0.2,
                           segment.colour = PAL[["rule"]], max.overlaps = 20) +
  scale_colour_identity() +
  scale_x_log10(breaks = c(30, 100, 300, 1000)) +
  lab(26, 0.90, "fewer than 100 observations:\nnot a class-level result", size = 2.0,
      colour = PAL[["ink3"]], hjust = 0, vjust = 1) +
  geom_hline(yintercept = 0, colour = PAL[["ink3"]], linewidth = 0.35) +
  lab(1000, 0.035, "no better than predicting the mean", size = 1.95,
      colour = PAL[["ink3"]], hjust = 1) +
  coord_cartesian(ylim = c(-0.22, 0.92)) +
  labs(title = "d   And which texture classes can be read at all",
       subtitle = "Dashed line: the pooled value",
       x = "test observations in the class (log scale)",
       y = expression(italic(R)^2~within~the~class)) +
  theme_fig()

fig <- (pa | pb) / (pc | pd) + plot_layout(heights = c(1.25, 1))
save_fig(fig, "fig04_skill", 7.2, 6.0)
