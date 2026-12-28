## Figure 8 -- predicted against measured water content on the test pedons.
source("_design.R"); suppressPackageStartupMessages(library(patchwork))
tt <- readRDS(file.path(MOD, "test_results.rds")); C <- readRDS("cache.rds"); o <- C$obs_test$theta_n
stopifnot(length(o) == tt$n_obs)
ID <- c("monotone_nophys_l4-1000_l5-1000_in_s2026", "monotone_phys_l4-1000_l5-1000_in_g0.001_s2026",
        "monotone_phys_l4-1000_l5-1000_in_s2026", "Rosetta3_H3")
d <- do.call(rbind, lapply(1:4, function(i) { p <- tt$predictions[[ID[i]]]
  r <- 1 - sum((o - p)^2) / sum((o - mean(o))^2)
  stopifnot(abs(r - tt$table$R2_pooled[tt$table$model == ID[i]]) < 1e-6)      # same rows, same order
  data.frame(model = CORE[[i]], obs = o, pred = p) }))
d$model <- factor(d$model, CORE); L <- c(0, 0.72)
message(sprintf("  outside the axes: %d", sum(d$obs > L[2] | d$pred > L[2] | d$pred < 0)))
qb <- do.call(rbind, lapply(split(d, d$model), function(z) { z$b <- cut(z$pred, unique(quantile(z$pred, 0:12 / 12)), include.lowest = TRUE)
  a <- aggregate(cbind(pred, obs) ~ b, z, mean); data.frame(model = z$model[1], a) }))
p <- ggplot(d, aes(pred, obs)) + geom_hex(aes(fill = after_stat(count)), binwidth = c(0.022, 0.022), colour = "white", linewidth = 0.1) +
  annotate("segment", x = 0, y = 0, xend = L[2], yend = L[2], colour = PAL[["ink2"]], linewidth = 0.45, linetype = "22") +
  geom_line(data = qb, colour = "white", linewidth = 2) + geom_line(data = qb, colour = "#D9480F", linewidth = 1) +
  geom_text(data = data.frame(model = factor(CORE[1], CORE), pred = c(0.71, 0.36), obs = c(0.56, 0.09), t = c("1:1", "mean of the\nmeasurements")),
            aes(label = t), hjust = c(1, 0), size = 2.6, lineheight = 0.95, family = FONT_M, colour = c(PAL[["ink2"]], "#B63A08")) +
  scale_fill_gradientn(colours = c("#E3EDF5", "#9CC3DE", "#3F86B5", "#0D3B5C"), trans = "sqrt", breaks = c(1, 10, 30, 60), name = "Measurements per cell") +
  facet_wrap(~ model, nrow = 1) + coord_equal(xlim = L, ylim = L, expand = FALSE) +
  scale_x_continuous(breaks = seq(0, 0.6, 0.2)) + scale_y_continuous(breaks = seq(0, 0.6, 0.2)) +
  labs(x = expression("Predicted water content"~(m^3~m^-3)), y = expression("Measured"~(m^3~m^-3))) + theme_fig() +
  theme(panel.spacing = unit(10, "pt"), strip.text = element_text(size = 8.1), legend.position = "top", legend.justification = "right", legend.margin = margin(0, 0, 0, 0),
        legend.title = element_text(size = 7.6, colour = PAL[["ink2"]]), legend.text = element_text(size = 7.4), legend.key.width = unit(24, "pt"), legend.key.height = unit(7, "pt"), legend.title.position = "left")
save_fig(p, "fig08_scatter", 7.2, 2.6)
