## graphical_abstract.R -- the graphical abstract, drawn from the same results
## as the figures and in the same visual system (_design.R).
##
## (a) one test horizon (the Loam of Figure 10), seed-2026 monotone fits: no
##     physics, the published weights, and 0.001 of them;
## (b) test pooled R2 per seed, the same three fits and Rosetta 3;
## (c) RMSE on the external dewpoint measurements drier than pF 4.2
##     (Hohenbrink et al. 2023a), per seed, with the truncated control.
## Every number is read from the cache or the r06 results; nothing is typed in.
source("_design.R")
suppressPackageStartupMessages(library(patchwork))

C    <- readRDS("cache.rds")
DRY  <- readRDS(file.path(MOD, "dry_end_results.rds"))
PF   <- C$pf
MEAS <- range(C$obs_test$pF)
SEEDS <- 2026:2028

COL <- c(nophys = GCOL[["nophys"]], g1 = GCOL[["g1"]], g0001 = GCOL[["g0001"]],
         clip = PAL[["ink2"]], ros = GCOL[["rosetta"]])

# ------------------------------------------------------------ (a) one horizon
i   <- match(C$pick, rownames(C$curves$mono_g0001))
POR <- C$horizons$porosity[match(C$pick, C$horizons$labsampnum)]
cv  <- rbind(data.frame(k = "nophys", pF = PF, theta = C$curves$mono_nophys[i, ]),
             data.frame(k = "g1",     pF = PF, theta = C$curves$mono_g1[i, ]),
             data.frame(k = "g0001",  pF = PF, theta = C$curves$mono_g0001[i, ]))
ob  <- C$obs_test[C$obs_test$labsampnum == C$pick, ]
end <- cv[cv$pF == max(PF), ]
end$txt <- c(nophys = "no physics", g1 = "published weights",
             g0001 = "0.001 × published")[end$k]
## keep the three end labels apart
o <- order(end$theta); yy <- end$theta[o]
for (j in seq_along(yy)[-1]) yy[j] <- max(yy[j], yy[j - 1] + 0.055)
end$y <- NA; end$y[o] <- yy

YL <- c(min(-0.12, min(cv$theta) - 0.02), max(POR * 1.05, max(cv$theta)) + 0.03)
pa <- ggplot(cv, aes(pF, theta, colour = k)) +
  annotate("rect", xmin = MEAS[1], xmax = MEAS[2], ymin = -Inf, ymax = Inf,
           fill = PAL[["panel"]]) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0,
           fill = PAL[["flag"]], alpha = 0.07) +
  geom_hline(yintercept = 0, colour = PAL[["ink3"]], linewidth = 0.3) +
  geom_line(linewidth = 0.8) +
  geom_point(data = ob, aes(pF, theta_n), inherit.aes = FALSE, shape = 21,
             size = 1.9, fill = "white", colour = PAL[["ink"]], stroke = 0.5) +
  geom_text(data = end, aes(x = max(PF) + 0.15, y = y, label = txt), hjust = 0,
            size = 3.2, family = FONT_M) +
  lab(mean(MEAS), YL[2], "measured\nin the archive", size = 2.9,
      colour = PAL[["ink2"]], vjust = 1) +
  lab(-0.1, YL[2], "not measured", size = 2.9, colour = PAL[["ink2"]], vjust = 1) +
  lab(5.9, YL[2], "not measured", size = 2.9, colour = PAL[["ink2"]], vjust = 1) +
  lab(-1.9, -0.012, "θ < 0: impossible", size = 2.9, colour = PAL[["flag"]],
      hjust = 0, vjust = 1) +
  scale_colour_manual(values = COL) +
  scale_x_continuous(breaks = seq(-2, 7, 1), expand = expansion(mult = c(0.01, 0))) +
  scale_y_continuous(breaks = seq(0, 0.6, 0.2)) +
  coord_cartesian(ylim = YL, clip = "off") +
  labs(title = "Outside the measured range, the penalties shape the curve",
       subtitle = sprintf("One test horizon, %s. Circles: its measurements.",
                          tolower(C$horizons$Texture[C$horizons$labsampnum == C$pick])),
       x = "pF (log10 of suction in cm)", y = expression(theta~(m^3~m^-3))) +
  theme_fig(11) + theme(plot.margin = margin(4, 112, 4, 4))

# ---------------------------------------------------- (b) test accuracy
T  <- C$test$table
r2 <- function(cfg) T$R2_pooled[T$model %in% sprintf("%s_s%d", cfg, SEEDS)]
b  <- rbind(
  data.frame(k = "nophys", m = "no physics",        v = r2("monotone_nophys_l4-1000_l5-1000_in")),
  data.frame(k = "g1",     m = "published weights", v = r2("monotone_phys_l4-1000_l5-1000_in")),
  data.frame(k = "g0001",  m = "0.001 × published", v = r2("monotone_phys_l4-1000_l5-1000_in_g0.001")),
  data.frame(k = "ros",    m = "Rosetta 3",         v = T$R2_pooled[T$model == "Rosetta3_H3"]))
stopifnot(nrow(b) == 10)
LV <- c("Rosetta 3", "published weights", "no physics", "0.001 × published")
b$m <- factor(b$m, levels = LV)
bm <- aggregate(v ~ m + k, b, mean)
pb <- ggplot(b, aes(v, m, colour = k)) +
  geom_point(size = 2.4, alpha = 0.55) +
  geom_point(data = bm, shape = 124, size = 6) +
  geom_text(data = bm, aes(label = sprintf("%.3f", v)), nudge_y = 0.36,
            size = 3.1, family = FONT_M) +
  scale_colour_manual(values = COL) +
  scale_x_continuous(limits = c(0.72, 0.87), breaks = seq(0.72, 0.87, 0.05)) +
  labs(title = "Published weights cost accuracy",
       subtitle = "Test pedons; dots: seeds, bar: mean.",
       x = expression(pooled~R^2), y = NULL) +
  theme_fig(11) + theme(axis.text.y = element_text(colour = PAL[["ink"]], size = 10),
                         panel.grid.major.y = element_blank())

# --------------------------------------------- (c) external dry end
obs  <- DRY$dry$theta
rmse <- function(p) sqrt(mean((p - obs)^2))
pd   <- function(cfg) DRY$pred_dry[sprintf("%s_s%d", cfg, SEEDS)]
NP   <- "monotone_nophys_l4-1000_l5-1000_in"; G3 <- "monotone_phys_l4-1000_l5-1000_in_g0.001"
cc <- rbind(
  data.frame(k = "nophys", m = "no physics",                v = sapply(pd(NP), rmse)),
  data.frame(k = "clip",   m = "no physics, clipped at 0",  v = sapply(pd(NP), function(p) rmse(pmax(p, 0)))),
  data.frame(k = "g0001",  m = "0.001 × published",         v = sapply(pd(G3), rmse)),
  data.frame(k = "ros",    m = "Rosetta 3",                 v = rmse(DRY$pred_dry$Rosetta3_H3)))
## the same numbers as Table 3
DT <- DRY$table
chk <- function(cfg) mean(DT$RMSE[DT$model %in% sprintf("%s_s%d", cfg, SEEDS) &
                                  DT$set == "dry_primary" & DT$band == "all"])
stopifnot(isTRUE(all.equal(mean(cc$v[cc$k == "nophys"]), chk(NP))),
          isTRUE(all.equal(mean(cc$v[cc$k == "g0001"]), chk(G3))))
cc$m <- factor(cc$m, levels = rev(c("no physics", "Rosetta 3", "no physics, clipped at 0",
                                    "0.001 × published")))
cm <- aggregate(v ~ m + k, cc, mean)
pc <- ggplot(cc, aes(v, m, colour = k)) +
  geom_point(size = 2.4, alpha = 0.55) +
  geom_point(data = cm, shape = 124, size = 6) +
  geom_text(data = cm, aes(label = sprintf("%.3f", v)), nudge_y = 0.36,
            size = 3.1, family = FONT_M) +
  scale_colour_manual(values = COL) +
  scale_x_continuous(limits = c(0.02, 0.10), breaks = seq(0.02, 0.10, 0.02)) +
  labs(title = "Dry end: clipping at zero gives most of the gain",
       subtitle = sprintf("%s external dewpoint measurements, pF 4.2–6.3.",
                          format(length(obs), big.mark = ",")),
       x = expression(RMSE~(m^3~m^-3)), y = NULL) +
  theme_fig(11) + theme(axis.text.y = element_text(colour = PAL[["ink"]], size = 10),
                         panel.grid.major.y = element_blank())

ga <- pa + pb + pc + plot_layout(widths = c(1.45, 1, 1)) +
  plot_annotation(caption = paste(
    "Continuous pedotransfer function with physics penalties, trained on the United States national soil characterization database.",
    "Monotone network; external data: Hohenbrink et al. (2023a), CC BY 4.0."),
    theme = theme_fig(11))
save_fig(ga, "graphical_abstract", 13.28, 5.31)
