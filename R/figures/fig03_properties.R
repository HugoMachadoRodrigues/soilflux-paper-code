## Figure 3 -- the soils: the five predictors by partition, and the measured
## water content by suction and texture group.
source("_design.R"); suppressPackageStartupMessages(library(patchwork))
B    <- Sys.getenv("PTF_LDM_DIR", unset = file.path(path.expand("~"), "ptf-ldm-build-v2"))
l    <- readRDS(file.path(B, "ldm_long.rds")); sp <- readRDS(file.path(B, "ldm_split.rds"))
l    <- l[l$max_rise <= 0.02, ]; l$set <- sp$set[match(l$pedon_key, sp$pedon_key)]
h    <- l[!duplicated(l$labsampnum), ]
V    <- c(sand = "Sand (%)", silt = "Silt (%)", clay = "Clay (%)", oc = "Organic carbon (%)", bd = "Bulk density (g cm⁻³)")
SETS <- c(train = "Training", validation = "Validation", test = "Test")
PCOL <- c(Training = "#9AA3AA", Validation = "#D99000", Test = "#2A78D6")
d <- do.call(rbind, lapply(names(V), function(k) data.frame(v = V[[k]], x = as.numeric(h[[k]]), set = SETS[h$set])))
d$v <- factor(d$v, V); d$set <- factor(d$set, rev(SETS))
oc_hi <- quantile(h$oc, 0.99); n_oc <- sum(h$oc > oc_hi)
d <- d[!(d$v == V[["oc"]] & d$x > oc_hi), ]
md <- aggregate(x ~ v + set, d, median)
## densities stop at the observed range, so no mass is drawn below zero
dn <- do.call(rbind, lapply(split(d, list(d$v, d$set)), function(z) { k <- density(z$x, from = min(z$x), to = max(z$x), n = 300)
  data.frame(v = z$v[1], set = z$set[1], x = k$x, y = k$y) }))
dn$h <- dn$y / ave(dn$y, dn$v, FUN = max) * 0.86; md$x2 <- md$x
dn$b <- as.numeric(dn$set); md$b <- as.numeric(md$set)
pa <- ggplot(dn, aes(x, group = set)) +
  geom_ribbon(aes(ymin = b, ymax = b + h, fill = set)) +
  geom_segment(data = md, aes(x = x, xend = x, y = b, yend = b + 0.5), colour = PAL[["ink"]], linewidth = 0.5) +
  geom_point(data = md, aes(x, b), shape = 21, fill = "white", colour = PAL[["ink"]], size = 1.6, stroke = 0.6) +
  facet_wrap(~ v, nrow = 1, scales = "free_x") + scale_fill_manual(values = PCOL) +
  scale_y_continuous(breaks = 1:3, labels = levels(d$set), limits = c(0.9, 3.95), expand = c(0, 0)) +
  scale_x_continuous(breaks = function(l) if (l[2] > 60) seq(0, 100, 25) else if (l[2] > 3) seq(0, 8, 2) else seq(0.5, 2, 0.5),
                     labels = function(x) format(x, trim = TRUE)) +
  labs(title = "(a)", x = NULL, y = NULL) + theme_fig() +
  theme(axis.text.y = element_text(colour = PAL[["ink"]], size = 8.4, vjust = 0), panel.grid.major.y = element_blank(),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(), panel.spacing = unit(11, "pt"),
        strip.text = element_text(size = 7.6, family = FONT_M))
l$grp <- factor(TGRP[l$Texture], TLEV); stopifnot(!anyNA(l$grp))
q <- do.call(rbind, lapply(split(l, list(l$grp, round(l$pF, 2))), function(z) { k <- quantile(z$theta, c(.1,.25,.5,.75,.9))
  data.frame(grp = z$grp[1], pF = z$pF[1], n = nrow(z), a = k[1], b = k[2], m = k[3], c = k[4], d = k[5]) }))
nh <- table(factor(TGRP[h$Texture], TLEV))
all <- aggregate(theta ~ pF, l, median)
q$lab <- q$grp
nn <- data.frame(lab = factor(TLEV, TLEV), t = sprintf("n = %d", nh))
pb <- ggplot(q, aes(pF)) +
  geom_ribbon(aes(ymin = a, ymax = d), fill = "#C5DCEB") + geom_ribbon(aes(ymin = b, ymax = c), fill = "#7FB0CE") +
  geom_line(data = all, aes(y = theta), colour = PAL[["ink2"]], linewidth = 0.45, linetype = "22") +
  geom_line(aes(y = m), colour = "#12507A", linewidth = 0.8) + geom_point(aes(y = m), colour = "#12507A", size = 1.3) +
  facet_wrap(~ lab, nrow = 1) + scale_x_continuous(breaks = 2:4) + scale_y_continuous(limits = c(0, 0.6), expand = expansion(mult = c(0, 0.03))) +
  geom_text(data = nn, aes(x = 1.8, y = 0.025, label = t), hjust = 0, size = 2.5, family = FONT, colour = PAL[["ink2"]]) +
  labs(title = "(b)", x = XPF, y = YTH) + theme_fig() +
  theme(panel.spacing = unit(9, "pt"), strip.text = element_text(size = 8, family = FONT_M))
f1 <- levels(q$lab)[1]
an <- data.frame(lab = factor(f1, levels(q$lab)), x = 4.2, y = c(0.59, 0.545, 0.50, 0.455), t = c("median", "50% of soils", "80% of soils", "all textures"),
                 c = c("#12507A", "#7FB0CE", "#C5DCEB", PAL[["ink2"]]), w = c(0.9, 3, 3, 0.45), k = c("solid", "solid", "solid", "22"))
pb <- pb + geom_segment(data = an, aes(x = 2.1, xend = 2.5, y = y, yend = y, colour = I(c), linewidth = I(w), linetype = I(k))) +
  geom_text(data = an, aes(x = 2.6, y = y, label = t), hjust = 0, size = 2.35, family = FONT, colour = PAL[["ink"]])
message(sprintf("  organic carbon above %.1f%% not drawn: %d horizons", oc_hi, n_oc))
save_fig(pa / pb + plot_layout(heights = c(1, 1.15)), "fig03_properties", 7.2, 4.9)
