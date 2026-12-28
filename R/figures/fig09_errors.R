## Figure 9 -- where the test error is: by suction, by texture, and the paired
## differences between models with their bootstrap intervals.
source("_design.R"); suppressPackageStartupMessages(library(patchwork))
tt <- readRDS(file.path(MOD, "test_results.rds")); C <- readRDS("cache.rds"); ob <- C$obs_test
ob$grp <- factor(TGRP[C$horizons$Texture[match(ob$labsampnum, C$horizons$labsampnum)]], TLEV); stopifnot(!anyNA(ob$grp))
ST <- c("monotone_nophys_l4-1000_l5-1000_in", "monotone_phys_l4-1000_l5-1000_in_g0.001", "monotone_phys_l4-1000_l5-1000_in", "Rosetta3_H3")
ids <- function(i) if (i == 4) ST[4] else sprintf("%s_s%d", ST[i], 2026:2028)
by <- function(key) do.call(rbind, lapply(1:4, function(i) { r <- sapply(ids(i), function(m) tapply((tt$predictions[[m]] - ob$theta_n)^2, key, function(x) sqrt(mean(x))))
  data.frame(model = CORE[[i]], k = rownames(r), y = rowMeans(r), lo = apply(r, 1, min), hi = apply(r, 1, max)) }))
s <- by(round(ob$pF, 2)); s$k <- as.numeric(s$k); g <- by(ob$grp); g$k <- factor(g$k, TLEV)
s$model <- factor(s$model, CORE); g$model <- factor(g$model, CORE)
## same numbers as the audit script wrote
ps <- C$ncss_checks$per_suction; z <- ps[ps$model == "Rosetta3_H3", ]
stopifnot(max(abs(z$RMSE - s$y[s$model == CORE[4]][match(round(z$pF, 2), s$k[s$model == CORE[4]])])) < 1e-8)
YL <- c(0, 0.097)
sc <- list(scale_colour_manual(values = CCOL), scale_fill_manual(values = CCOL), scale_linetype_manual(values = CLTY, guide = "none"),
           scale_shape_manual(values = setNames(c(21, 22, 24, 23), CORE)), scale_y_continuous(limits = YL, expand = c(0, 0), breaks = seq(0, 0.08, 0.02)))
yl <- expression("RMSE"~(m^3~m^-3))
pa <- ggplot(s, aes(k, y, colour = model)) + geom_line(aes(linetype = model), linewidth = 0.8) +
  geom_point(aes(fill = model, shape = model), colour = "white", size = 2.6, stroke = 0.5) + sc +
  scale_x_continuous(breaks = c(1.79, 2.53, 3.31, 4.18), labels = c("1.8", "2.5\nfield\ncapacity", "3.3", "4.2\nwilting\npoint")) +
  labs(title = "(a)", x = XPF, y = yl) + theme_fig() + key_top
nh <- table(factor(TGRP[C$horizons$Texture], TLEV))
pb <- ggplot(g, aes(k, y, colour = model, group = model)) +
  geom_linerange(aes(ymin = lo, ymax = hi), position = position_dodge(0.6), linewidth = 0.8, alpha = 0.6) +
  geom_point(aes(fill = model, shape = model), colour = "white", size = 2.6, stroke = 0.5, position = position_dodge(0.6)) + sc +
  scale_x_discrete(labels = sprintf("%s\n(%d)", sub(" ", "\n", TLEV), nh)) +
  labs(title = "(b)", x = "Texture (test horizons)", y = NULL) + theme_fig() + theme(panel.grid.major.x = element_blank())
pb <- pb + guides(colour = "none", fill = "none", shape = "none")
B <- tt$boot_R2; T <- tt$table; r2 <- function(m) T$R2_pooled[T$model == m]
pr <- function(a, b, l, col) do.call(rbind, lapply(2026:2028, function(sd) { ia <- sprintf("%s_s%d", a, sd); ib <- if (b == "Rosetta3_H3") b else sprintf("%s_s%d", b, sd)
  q <- quantile(B[ia, ] - B[ib, ], c(.025, .975)); data.frame(l, col, seed = sd, e = r2(ia) - r2(ib), lo = q[[1]], hi = q[[2]]) }))
P <- rbind(pr(ST[2], ST[1], "Weak physics against no physics", CCOL[[2]]), pr(ST[3], ST[1], "Published weights against no physics", CCOL[[3]]),
           pr(ST[1], ST[4], "No physics against Rosetta 3", CCOL[[1]]), pr(ST[2], ST[4], "Weak physics against Rosetta 3", CCOL[[2]]),
           pr(ST[3], ST[4], "Published weights against Rosetta 3", CCOL[[3]]))
P$l <- factor(P$l, rev(unique(P$l))); P$y <- as.numeric(P$l) - (P$seed - 2027) * 0.22; P$sg <- P$lo > 0 | P$hi < 0
pc <- ggplot(P) + geom_vline(xintercept = 0, colour = PAL[["ink2"]], linewidth = 0.45) +
  geom_segment(aes(lo, y, xend = hi, yend = y, colour = I(col)), linewidth = 0.9, alpha = 0.55) +
  geom_point(aes(e, y, fill = I(ifelse(sg, col, "white")), colour = I(col)), shape = 21, size = 2.2, stroke = 0.7) +
  lab(-0.004, 5.68, "less accurate", size = 2.8, family = FONT_M, colour = PAL[["ink2"]], hjust = 1) +
  lab(0.004, 5.68, "more accurate", size = 2.8, family = FONT_M, colour = PAL[["ink2"]], hjust = 0) +
  scale_y_continuous(breaks = 1:5, labels = levels(P$l), expand = expansion(add = c(0.5, 0.45))) + scale_x_continuous(labels = minus, breaks = seq(-0.15, 0.15, 0.05)) +
  labs(title = "(c)", x = expression("Difference in test"~italic(R)^2), y = NULL) + theme_fig() +
  theme(axis.text.y = element_text(colour = PAL[["ink"]], size = 8.4), panel.grid.major.y = element_blank(), axis.line.y = element_blank(), axis.ticks.y = element_blank())
top <- wrap_elements(full = (pa | pb) + plot_layout(widths = c(1, 1.5), guides = "collect") & theme(legend.position = "top", legend.justification = "left"))
save_fig(top / wrap_elements(full = pc) + plot_layout(heights = c(1.12, 1)), "fig09_errors", 7.2, 5.9)
