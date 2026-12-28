## Figure 11 -- physically impossible values outside the measured range: how
## many curves have them at each suction, and how large they are at both ends.
source("_design.R"); suppressPackageStartupMessages(library(patchwork))
C <- readRDS("cache.rds"); PF <- C$pf; MEAS <- range(C$obs_test$pF); m0 <- C$curves$mono_g0001
por <- C$horizons$porosity[match(rownames(m0), C$horizons$labsampnum)]; stopifnot(!anyNA(por))
K <- c(mono_nophys = "No physics", mono_g0001 = "Weak physics\n(selected)", mono_eq0001 = "Weak physics,\nS3 equality", mono_g1 = "Published\nweights", rosetta3 = "Rosetta 3\n")
K["mono_nophys"] <- "No physics\n"
KC <- setNames(unname(GCOL[c("nophys", "g0001", "g0001", "g1", "rosetta")]), K)
WET <- "#2A78D6"; DRY <- PAL[["flag"]]
s <- do.call(rbind, lapply(names(K), function(k) { m <- C$curves[[k]]; stopifnot(identical(rownames(m), rownames(m0)))
  data.frame(model = K[[k]], pF = PF, over = 100 * colMeans(m > 1.05 * por), neg = 100 * colMeans(m < -1e-3)) }))
s$model <- factor(s$model, K); f1 <- factor(K[1], K)
pa <- ggplot(s, aes(pF)) + band_meas(MEAS) +
  geom_area(aes(y = over), fill = WET, alpha = 0.35) + geom_line(aes(y = ifelse(over > 0, over, NA)), na.rm = TRUE, colour = WET, linewidth = 0.7) +
  geom_area(aes(y = neg), fill = DRY, alpha = 0.35) + geom_line(aes(y = ifelse(neg > 0, neg, NA)), na.rm = TRUE, colour = DRY, linewidth = 0.7) +
  geom_text(data = data.frame(model = f1, pF = c(-1.9, 7.5), y = c(10, 10), t = c("above\nporosity", "below\nzero")), aes(y = y, label = t), hjust = c(0, 1), size = 2.35, lineheight = 0.95, family = FONT_M) +
  facet_wrap(~ model, nrow = 1) + scale_pf(breaks = seq(-2, 6, 2), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 103), expand = c(0, 0), breaks = seq(0, 100, 25)) +
  labs(title = "(a)", x = XPF, y = "Curves with impossible values (%)") + theme_fig() + theme(panel.spacing = unit(11, "pt"), strip.text = element_text(size = 8.2, lineheight = 1))
e <- do.call(rbind, lapply(names(K), function(k) { m <- C$curves[[k]]
  data.frame(model = K[[k]], wet = m[, 1] - por, dry = m[, 200]) })); e$model <- factor(e$model, rev(K))
strip <- function(y, t, xl, lo, hi, lim, br, l, lx, lh) { md <- aggregate(e[[y]], list(model = e$model), median)
  message(sprintf("  %s range %.2f %.2f", y, min(e[[y]]), max(e[[y]])))
  ggplot(e, aes(.data[[y]], model)) + annotate("rect", xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf, fill = PAL[["flag"]], alpha = 0.10) +
    geom_vline(xintercept = 0, colour = PAL[["ink2"]], linewidth = 0.4) +
    geom_point(aes(colour = model), position = position_jitter(height = 0.27, width = 0, seed = 1), size = 0.55, alpha = 0.35, stroke = 0) +
    geom_point(data = md, aes(x, model, fill = model), shape = 21, colour = "white", size = 3.4, stroke = 0.9) +
    scale_colour_manual(values = KC) + scale_fill_manual(values = KC) + scale_x_continuous(limits = lim, breaks = br, labels = minus) +
    lab(lx, 5.72, l, size = 2.7, family = FONT_M, colour = PAL[["flag"]], hjust = lh) + scale_y_discrete(expand = expansion(add = c(0.5, 0.95)), labels = function(x) sub("\\n$", "", x)) +
    labs(title = t, x = xl, y = NULL) + theme_fig() + theme(axis.text.y = element_text(colour = PAL[["ink"]], size = 8, lineheight = 0.95), panel.grid.major.y = element_blank(), axis.line.y = element_blank(), axis.ticks.y = element_blank()) }
pb <- strip("wet", "(b)", expression("Wettest prediction minus porosity"~(m^3~m^-3)), 0, Inf, c(-0.36, 0.5), seq(-0.2, 0.4, 0.2), "impossible", 0.01, 0)
pc <- strip("dry", "(c)", expression("Water content at oven dryness"~(m^3~m^-3)), -Inf, 0, c(-0.37, 0.22), seq(-0.3, 0.2, 0.1), "impossible", -0.008, 1) + theme(axis.text.y = element_blank())
stopifnot(all(e$wet > -0.36 & e$wet < 0.5), all(e$dry > -0.37 & e$dry < 0.22))
save_fig(wrap_elements(full = pa) / wrap_elements(full = (pb | pc)) + plot_layout(heights = c(1, 1.15)), "fig11_physics", 7.2, 5.6)
