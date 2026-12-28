## Figure 7 -- why the published weights cost accuracy (validation, 3 seeds).
source("_design.R"); suppressPackageStartupMessages(library(patchwork))
C <- readRDS("cache.rds"); a <- C$ablation_v2$per_fit
L <- c(all_on = "All four penalties", no_S4 = "Without S4 (wet end)", no_S1 = "Without S1 (straight)", S2S3 = "Only S2 and S3 (dry end)",
       data10x = "All four, data × 10")
a$lbl <- factor(L[a$cell], rev(L)); stopifnot(!anyNA(a$lbl))
v <- C$validation_table; r0 <- mean(v$R2_within[v$head == "monotone" & !v$physics & v$seed %in% 2026:2028])
am <- aggregate(R2_within ~ lbl + cell, a, mean); O <- GCOL[["g1"]]
ar <- aggregate(R2_within ~ lbl + cell, a, range); ar <- data.frame(ar[1:2], lo = ar$R2_within[, 1], hi = ar$R2_within[, 2])
colf <- function(x) ifelse(x == "data10x", PAL[["ink"]], O); X0 <- 0.38
pa <- ggplot(am, aes(R2_within, lbl)) +
  geom_linerange(data = ar, aes(xmin = lo, xmax = hi, y = lbl, colour = I(colf(cell))), inherit.aes = FALSE, linewidth = 2.4, alpha = 0.25) +
  geom_vline(xintercept = r0, colour = GCOL[["nophys"]], linewidth = 0.6, linetype = "22") +
  geom_point(data = a, aes(colour = I(colf(cell))), size = 1.6, alpha = 0.6) +
  geom_point(aes(fill = I(colf(cell))), shape = 21, colour = "white", size = 3.6, stroke = 0.7) +
  lab(r0 - 0.004, 5.62, "no physics", size = 2.8, family = FONT_M, colour = GCOL[["nophys"]], hjust = 1) +
  scale_x_continuous(limits = c(X0, 0.62), breaks = seq(0.4, 0.6, 0.05), expand = c(0, 0)) + scale_y_discrete(expand = expansion(add = c(0.5, 0.9))) +
  labs(title = "(a)", x = expression("Validation accuracy within suctions,"~italic(R)[w]^2), y = NULL) + theme_fig() +
  theme(axis.text.y = element_text(colour = PAL[["ink"]], size = 8.4), panel.grid.major.y = element_blank(), axis.line.y = element_blank(), axis.ticks.y = element_blank())
g <- C$gradients; g <- g[!g$s1_dropout & (g$state == "init" | (!is.na(g$tree) & g$tree == basename(MOD))), ]
TM <- c(data = "Measurements", S2 = "S2, not below zero", S1 = "S1, straight", S4 = "S4, flat", S3 = "S3, not above zero")
g2 <- do.call(rbind, lapply(names(TM), function(k) data.frame(t = TM[[k]], st = g$state, y = g[[k]])))
g2$t <- factor(g2$t, rev(TM)); FL <- 1e-4; TM <- unname(TM) |> setNames(names(TM))
pos <- g2[g2$y > 0, ]; zero <- unique(g2[g2$y <= 0, c("t", "st")]); print(zero)
gm <- aggregate(y ~ t + st, pos, function(x) exp(mean(log(x))))
gw <- merge(gm[gm$st == "init", c("t", "y")], gm[gm$st == "fit", c("t", "y")], by = "t", suffixes = c("0", "1"))
KS <- c(init = "before training", fit = "after training")
pb <- ggplot(pos, aes(y, t)) +
  geom_segment(data = gw, aes(x = y0, xend = y1, y = t, yend = t), colour = "#C3CBD1", linewidth = 0.9) +
  geom_point(aes(fill = st, shape = st, colour = st), size = 2.8, stroke = 0.8) +
  scale_fill_manual(values = c(init = "white", fit = O)) + scale_colour_manual(values = c(init = PAL[["ink"]], fit = "white")) + scale_shape_manual(values = c(init = 21, fit = 21)) +
  geom_text(data = data.frame(t = factor(TM[["S2"]], rev(TM)), y = gm$y[gm$t == TM[["S2"]]][match(c("init", "fit"), gm$st[gm$t == TM[["S2"]]])], l = KS),
            aes(label = l), nudge_y = 0.4, size = 2.7, family = FONT_M) +
  lab(FL * 1.3, 1, "zero throughout", size = 2.7, colour = PAL[["ink2"]], hjust = 0) +
  scale_x_log10(limits = c(FL, 3e4), breaks = 10^seq(-3, 3, 1), labels = c("0.001", "0.01", "0.1", "1", "10", "100", "1000"), expand = c(0, 0)) +
  scale_y_discrete(limits = unname(rev(TM)), expand = expansion(add = c(0.5, 0.7))) +
  labs(title = "(b)", x = "Gradient norm (log scale)", y = NULL) + theme_fig() +
  theme(axis.text.y = element_text(colour = PAL[["ink"]], size = 8.4), panel.grid.major.y = element_blank(), axis.line.y = element_blank(), axis.ticks.y = element_blank())
save_fig(pa / pb, "fig07_mechanism", 7.2, 4.8)
