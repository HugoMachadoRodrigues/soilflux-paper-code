## Figure 6 -- the form of the dry-end residual S3, its weight, and how
## much of the difference survives the random seed.
##
## Four claims the paper makes about the soft constraints, in reading order:
## (a) under the monotone head the weight barely matters, and under the free
##     head there is no weight that works at all; (b) stating S3 as an equality
##     pins the dry end where the published inequality does not; (c) it does so
##     at a weight the published configuration does not use, because at the
##     published weight it destroys the fit; (d) once the seed is resampled,
##     only the dry-end advantage survives.
source("_design.R")
suppressPackageStartupMessages({ library(patchwork); library(ggtext) })

MOD <- file.path(Sys.getenv("PTF_LDM_DIR",
                            unset = file.path(path.expand("~"), "ptf-ldm-build")),
                 "models")
s3c  <- utils::read.csv(file.path(MOD, "s3_form_control.csv"))
l100 <- utils::read.csv(file.path(MOD, "lambda100_control.csv"))

MONO <- PAL[["hard"]]; FREE <- PAL[["soft"]]

# ------------------------------- (b, c) the form of S3, at matched weights
g26 <- s3c[s3c$seed == 2026, ]
g26$col <- ifelse(g26$s3_form == "equality", MONO, PAL[["ink3"]])

pa <- ggplot(g26, aes(lambda5, mean_abs_theta_76, colour = col)) +
  geom_line(aes(group = s3_form), linewidth = 0.6) + geom_point(size = 2) +
  scale_colour_identity() + scale_x_log10(breaks = c(1, 10, 100, 1000)) +
  lab(1.15, 0.052, "S3 as published\nmax(0, θ)", size = 2.3, family = FONT_M,
      colour = PAL[["ink3"]], hjust = 0, vjust = 1) +
  lab(1.6, 0.0006, "S3 as an equality,  |\u03b8|", size = 2.3, family = FONT_M,
      colour = MONO, hjust = 0, vjust = 0) +
  labs(title = "a   The equality pins the dry end",
       subtitle = "Distance of the predicted θ at pF 7.6 from zero",
       x = expression(lambda[5]), y = expression(mean~group("|", theta(7.6), "|"))) +
  theme_fig()

pb <- ggplot(g26, aes(lambda5, R2_pooled, colour = col)) +
  geom_line(aes(group = s3_form), linewidth = 0.6) + geom_point(size = 2) +
  scale_colour_identity() + scale_x_log10(breaks = c(1, 10, 100, 1000)) +
  annotate("segment", x = 560, xend = 950, y = 0.33, yend = 0.17,
           colour = PAL[["flag"]], linewidth = 0.35,
           arrow = arrow(length = unit(2.6, "pt"), type = "closed")) +
  lab(520, 0.36, "the published weight\ndestroys the fit", size = 2.15,
      colour = PAL[["flag"]], hjust = 1, vjust = 0) +
  labs(title = "b   But only away from the published weight",
       subtitle = "Same fits, scored on accuracy",
       x = expression(lambda[5]), y = expression(pooled~italic(R)^2)) +
  theme_fig()

# ------------------------------------------- (d) what survives the seed
## l100 carries no `stage` column, so both tables are reduced to what they
## share before being stacked
KEEP <- c("s3_form", "lambda4", "lambda5", "seed", "R2_pooled",
          "mean_abs_theta_76")
pick <- function(d, tag) { z <- d[, KEEP, drop = FALSE]; z$tag <- tag; z }
cfg <- rbind(
  pick(s3c[s3c$s3_form == "inequality" & s3c$lambda5 == 1000, ],
       "published\nmax(0,\u03b8), \u03bb\u2085 = 1000"),
  pick(s3c[s3c$s3_form == "inequality" & s3c$lambda5 == 1, ],
       "matched control\nmax(0,\u03b8), \u03bb\u2085 = 1"),
  pick(s3c[s3c$s3_form == "equality" & s3c$lambda5 == 1, ],
       "candidate\n|\u03b8|, \u03bb\u2085 = 1"),
  pick(l100, "rival weight\nmax(0,\u03b8), \u03bb\u2084 = \u03bb\u2085 = 100"))
stopifnot(all(table(cfg$tag) == 3))   # three seeds each, as the text claims

MET <- c(R2_pooled = "pooled~italic(R)^2",
         mean_abs_theta_76 = "mean~group('|',theta(7.6),'|')")
agg <- do.call(rbind, lapply(names(MET), function(m)
  do.call(rbind, lapply(split(cfg, cfg$tag), function(z)
    data.frame(tag = z$tag[1], metric = MET[[m]], n = nrow(z),
               mid = mean(z[[m]]), lo = min(z[[m]]), hi = max(z[[m]]))))))
agg$tag    <- factor(agg$tag, levels = rev(unique(cfg$tag)))
agg$metric <- factor(agg$metric, levels = unname(MET))
agg$col    <- ifelse(grepl("candidate", agg$tag), MONO, PAL[["ink3"]])

pc <- ggplot(agg, aes(mid, tag, colour = col)) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 1.1, alpha = 0.45) +
  geom_point(size = 2) +
  facet_wrap(~metric, scales = "free_x", nrow = 1, labeller = label_parsed) +
  scale_colour_identity() +
  labs(title = "c   Three seeds each: only the dry end separates them",
       subtitle = "Point is the mean over seeds, bar the full range. The candidate's accuracy advantage sits inside\nthe seed spread; its dry-end advantage does not.",
       x = NULL, y = NULL) +
  theme_fig() +
  theme(axis.text.y = element_text(size = 6.9, colour = PAL[["ink"]],
                                   lineheight = 1.15, hjust = 1),
        panel.grid.major.y = element_blank(),
        panel.spacing = unit(14, "pt"))

fig <- (pa | pb) / pc + plot_layout(heights = c(1.15, 1))
save_fig(fig, "fig06_residual", 7.2, 5.2)
