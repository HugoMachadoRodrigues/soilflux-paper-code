## Figure 4 -- where the collapse comes from.
##
## (a) the ablation (validation, monotone head; amendment 3b: seeds 2026-2028,
##     cap 300 epochs, early stopping as every other fit): which physics term,
##     switched off, lets the soils separate again. The first, one-seed
##     30-epoch run is drawn hollow beside it. It locates the trigger in this
##     setting, not a mechanism.
## (b) the loss terms during training, gamma = 1 against gamma = 0.01, same
##     head and seed (2027; histories are stored for the stage-2 fits).
source("_design.R")
suppressPackageStartupMessages(library(patchwork))

C   <- readRDS("cache.rds")
MOD <- file.path(Sys.getenv("PTF_LDM_DIR",
                            unset = file.path(path.expand("~"), "ptf-ldm-build-v2")), "models")

# ------------------------------------------------------------- (a) ablation
a  <- C$ablation_v2$per_fit
a0 <- C$ablation
LBL <- c(all_on  = "all four terms (published)",
         no_S4   = "without S4 (wet plateau)",
         no_S1   = "without S1 (dry-end linearity)",
         S2S3    = "S2 and S3 only",
         data10x = "all four, data term × 10")
a$lbl  <- factor(LBL[a$cell],  levels = rev(LBL))
a0$lbl <- factor(LBL[a0$cell], levels = rev(LBL))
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
  geom_point(data = a0, aes(R2_within, lbl), shape = 23, size = 1.9, stroke = 0.45,
             colour = PAL[["ink3"]], fill = NA) +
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
  labs(title = "a   Removing S1 is enough to separate the soils",
       subtitle = "Validation, monotone head. Points: seeds 2026–2028, 300-epoch cap, line to their mean;\nhollow: the first run (one seed, 30 epochs). Red: collapsed (between-soil SD < 0.01).",
       x = "within-suction R²  (validation)", y = NULL) +
  theme_fig() + theme(axis.text.y = element_text(colour = PAL[["ink"]], size = 7.4),
                      panel.grid.major.y = element_blank())

# ------------------------------------------------------- (b) loss terms
hist_of <- function(g, lbl) {
  id <- sprintf("monotone_phys_l4-1000_l5-1000_in%s_s2027", if (g == 1) "" else "_g0.01")
  h  <- readRDS(file.path(MOD, "results_g", paste0("history_", id, ".rds_hist")))
  rbind(data.frame(run = lbl, term = "data", epoch = h$epoch, value = h$L_data),
        data.frame(run = lbl, term = "physics", epoch = h$epoch, value = h$L_phys))
}
h <- rbind(hist_of(1, "published weights (× 1)"), hist_of(0.01, "physics weights × 0.01"))
h$run <- factor(h$run, levels = c("published weights (× 1)", "physics weights × 0.01"))
TC <- c(data = PAL[["ink"]], physics = PAL[["soft"]])
end <- do.call(rbind, lapply(split(h, list(h$run, h$term)), function(z) z[which.max(z$epoch), ]))

pb <- ggplot(h, aes(epoch, value, colour = term)) +
  geom_line(linewidth = 0.6) +
  geom_text(data = end[end$run == "published weights (× 1)", ],
            aes(label = term), hjust = 0, nudge_x = 3, size = 2.2, family = FONT_M) +
  scale_colour_manual(values = TC) +
  scale_y_log10(breaks = 10^(-3:1), labels = c("0.001", "0.01", "0.1", "1", "10")) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.45))) +
  facet_wrap(~ run, nrow = 1, scales = "free_x") +
  labs(title = "b   At the published weights the data term barely moves",
       subtitle = "Training loss per epoch, monotone head, seed 2027. Data: the MSE term; physics: the weighted sum of S1–S4 the optimiser sees.",
       x = "epoch", y = "loss (log scale)") +
  theme_fig() + theme(strip.text = element_text(colour = PAL[["ink"]]))

fig <- pa / pb + plot_layout(heights = c(0.95, 1)) +
  plot_annotation(caption = paste0(
    "S1: zero second difference of θ in pF 5–7.6; S2: θ(6.2) ≥ 0; S3: θ(7.6) ≤ 0; S4: flat θ in pF −2 to −0.3.\n",
    "The ablation shows which term triggers the collapse in this setting, not why it does."),
    theme = theme_fig())
save_fig(fig, "fig04_mechanism", 7.2, 5.2)
