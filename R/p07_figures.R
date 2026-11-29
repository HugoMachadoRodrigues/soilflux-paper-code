## p07_figures.R
##
## Every figure in the manuscript, drawn from the durable result files written
## by p01-p06. Nothing here refits a model; the two figures that need the
## fitted curves reload the saved weights.
##
## WHY THE FIGURES LIVE IN A SCRIPT AND NOT IN THE .Rmd. They are slow (two of
## them reload four TensorFlow models) and they are iterated on far more often
## than the text. Keeping them here means the manuscript knits in seconds and a
## figure can be redrawn without touching the prose. The manuscript includes
## the files and REFUSES TO BUILD if any is missing, so a stale figure cannot
## be typeset silently.
##
## Output: figures/*.png (300 dpi, for viewing) and figures/*.pdf (vector, what
## the manuscript includes).
##
## Depends on: ldm_long.rds, ldm_split.rds (p01); models/model_comparison.rds
## and models/ldm_M1..M4 (p02); models/lambda_sensitivity.csv (p03);
## models/s3_form_control.csv (p06).

suppressPackageStartupMessages({
  library(soilFlux); library(ggplot2); library(patchwork)
})

B       <- Sys.getenv("PTF_LDM_DIR",
           unset = file.path(path.expand("~"), "ptf-ldm-build"))
MOD     <- file.path(B, "models")
FIG     <- file.path(B, "figures")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

OBS_LO  <- 1.787; OBS_HI <- 4.185      # measured pF window
MONO_TOL <- 0.02

## Okabe-Ito, colour-blind safe.
COL <- c(M1 = "#0072B2", M2 = "#009E73", M3 = "#E69F00", M4 = "#D55E00",
         R2 = "#CC79A7", R3 = "#7F7F7F",
         train = "#0072B2", test = "#D55E00",
         ineq = "#7F7F7F", eq = "#0072B2")

LAB <- c(M1 = "M1  monotone + physics", M2 = "M2  monotone, no physics",
         M3 = "M3  free, no physics",   M4 = "M4  free + physics")

theme_pub <- function(base = 9) {
  theme_bw(base_size = base) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(linewidth = 0.2, colour = "grey88"),
          panel.border     = element_rect(linewidth = 0.4, colour = "grey30"),
          strip.background = element_rect(fill = "grey95", colour = "grey30",
                                          linewidth = 0.4),
          strip.text       = element_text(size = base - 0.5, face = "bold"),
          axis.ticks       = element_line(linewidth = 0.3, colour = "grey30"),
          legend.key       = element_blank(),
          legend.background = element_blank(),
          plot.title       = element_text(size = base + 1, face = "bold"),
          plot.subtitle    = element_text(size = base - 0.5, colour = "grey30"),
          plot.tag         = element_text(size = base + 1, face = "bold"))
}
theme_set(theme_pub())

save_fig <- function(p, name, w, h) {
  ggplot2::ggsave(file.path(FIG, paste0(name, ".png")), p,
                  width = w, height = h, units = "in", dpi = 300)
  ggplot2::ggsave(file.path(FIG, paste0(name, ".pdf")), p,
                  width = w, height = h, units = "in", device = cairo_pdf)
  message(sprintf("  wrote %s (%.1f x %.1f in)", name, w, h))
}

R2f <- function(o, p) 1 - sum((o - p)^2) / sum((o - mean(o))^2)

# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
long  <- readRDS(file.path(B, "ldm_long.rds"))
split <- readRDS(file.path(B, "ldm_split.rds"))
long$set <- split$set[match(long$pedon_key, split$pedon_key)]
prim  <- long[long$max_rise <= MONO_TOL, , drop = FALSE]

cmp   <- readRDS(file.path(MOD, "model_comparison.rds"))
te    <- as.data.frame(cmp$primary$test)
preds <- cmp$primary$preds
met   <- cmp$primary$metrics
mets  <- cmp$sensitivity$metrics

message("figures -> ", FIG)

# ---------------------------------------------------------------------------
# F1. Study area: where the pedons are
# ---------------------------------------------------------------------------
message("\nF1 study area")
ped <- prim[!duplicated(prim$pedon_key), ]
conus <- ped[ped$region == "CONUS" & !is.na(ped$lat), ]
states <- ggplot2::map_data("state")

n_off <- sum(ped$region %in% c("Alaska", "Hawaii"))
n_nocoord <- sum(ped$region == "no coordinates")

f1 <- ggplot() +
  geom_polygon(data = states, aes(long, lat, group = group),
               fill = "grey96", colour = "grey70", linewidth = 0.25) +
  geom_point(data = conus[conus$set == "train", ],
             aes(lon, lat, colour = "train"), size = 1.1, alpha = 0.75,
             shape = 16) +
  geom_point(data = conus[conus$set == "test", ],
             aes(lon, lat, colour = "test"), size = 1.4, alpha = 0.9,
             shape = 17) +
  scale_colour_manual(NULL,
    values = c(train = COL[["train"]], test = COL[["test"]]),
    labels = c(train = sprintf("training (%d pedons)",
                               sum(conus$set == "train")),
               test  = sprintf("test (%d pedons)", sum(conus$set == "test"))),
    breaks = c("train", "test")) +
  coord_map("albers", lat0 = 29.5, lat1 = 45.5,
            xlim = c(-125, -66), ylim = c(24, 50)) +
  labs(x = NULL, y = NULL,
       subtitle = sprintf(
         "NCSS Lab Data Mart pedons with >= 5 measured retention points, complete covariates and max rise <= %.2f m3 m-3.\n%d further US pedons (Alaska, Hawaii) and %d without coordinates are used in fitting but cannot be mapped.",
         MONO_TOL, n_off, n_nocoord)) +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        panel.grid = element_blank(),
        legend.position = c(0.14, 0.14),
        legend.text = element_text(size = 8),
        plot.subtitle = element_text(size = 7.2, colour = "grey25"))
save_fig(f1, "f1_study_area", 7.0, 4.6)

# ---------------------------------------------------------------------------
# F2. Texture triangle, with the USDA class regions drawn from the classifier
# ---------------------------------------------------------------------------
message("F2 texture triangle")
usda_class <- function(cl, si, sa) {
  ifelse(si + 1.5 * cl < 15, "Sand",
  ifelse(si + 1.5 * cl >= 15 & si + 2 * cl < 30, "Loamy Sand",
  ifelse((cl >= 7 & cl < 20 & sa > 52 & si + 2 * cl >= 30) |
         (cl < 7 & si < 50 & si + 2 * cl >= 30), "Sandy Loam",
  ifelse(cl >= 7 & cl < 27 & si >= 28 & si < 50 & sa <= 52, "Loam",
  ifelse((si >= 50 & cl >= 12 & cl < 27) | (si >= 50 & si < 80 & cl < 12), "Silt Loam",
  ifelse(si >= 80 & cl < 12, "Silt",
  ifelse(cl >= 20 & cl < 35 & si < 28 & sa > 45, "Sandy Clay Loam",
  ifelse(cl >= 27 & cl < 40 & sa > 20 & sa <= 45, "Clay Loam",
  ifelse(cl >= 27 & cl < 40 & sa <= 20, "Silty Clay Loam",
  ifelse(cl >= 35 & sa > 45, "Sandy Clay",
  ifelse(cl >= 40 & si >= 40, "Silty Clay", "Clay")))))))))))
}
## barycentric: sand at (0,0), silt at (1,0), clay at (0.5, sqrt(3)/2)
bary <- function(cl, si) data.frame(X = (si + 0.5 * cl) / 100,
                                    Y = (sqrt(3) / 2) * cl / 100)
gr <- expand.grid(cl = seq(0, 100, 0.5), si = seq(0, 100, 0.5))
gr <- gr[gr$cl + gr$si <= 100, ]
gr$sa <- 100 - gr$cl - gr$si
gr$cls <- usda_class(gr$cl, gr$si, gr$sa)
gr <- cbind(gr, bary(gr$cl, gr$si))

hz  <- prim[!duplicated(prim$labsampnum), ]
hz  <- cbind(hz, bary(hz$clay, hz$silt))
ctr <- aggregate(cbind(X, Y) ~ cls, gr, mean)
ctr$short <- c("Clay" = "C", "Clay Loam" = "CL", "Loam" = "L",
               "Loamy Sand" = "LS", "Sand" = "S", "Sandy Clay" = "SC",
               "Sandy Clay Loam" = "SCL", "Sandy Loam" = "SL",
               "Silt" = "Si", "Silt Loam" = "SiL", "Silty Clay" = "SiC",
               "Silty Clay Loam" = "SiCL")[ctr$cls]
tri <- bary(c(0, 0, 100), c(0, 100, 0))

f2 <- ggplot() +
  geom_raster(data = gr, aes(X, Y, fill = cls), alpha = 0.33,
              show.legend = FALSE) +
  geom_polygon(data = tri, aes(X, Y), fill = NA, colour = "grey25",
               linewidth = 0.4) +
  geom_point(data = hz[hz$set == "train", ], aes(X, Y, colour = "train"),
             size = 0.75, alpha = 0.55, shape = 16) +
  geom_point(data = hz[hz$set == "test", ], aes(X, Y, colour = "test"),
             size = 0.95, alpha = 0.8, shape = 17) +
  geom_text(data = ctr, aes(X, Y, label = short), size = 2.5,
            colour = "grey15", fontface = "bold") +
  scale_fill_viridis_d(option = "mako", begin = 0.25, end = 0.95) +
  scale_colour_manual(NULL,
    values = c(train = COL[["train"]], test = COL[["test"]]),
    labels = c(train = sprintf("training (%d horizons)",
                               sum(hz$set == "train")),
               test  = sprintf("test (%d horizons)", sum(hz$set == "test"))),
    breaks = c("train", "test")) +
  annotate("text", x = 0.5, y = -0.055, label = "sand -->", size = 2.6,
           colour = "grey30") +
  annotate("text", x = 0.17, y = 0.46, label = "clay -->", size = 2.6,
           colour = "grey30", angle = 60) +
  annotate("text", x = 0.84, y = 0.46, label = "<-- silt", size = 2.6,
           colour = "grey30", angle = -60) +
  coord_equal(xlim = c(-0.05, 1.05), ylim = c(-0.09, 0.93)) +
  labs(x = NULL, y = NULL) +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        panel.grid = element_blank(), panel.border = element_blank(),
        legend.position = c(0.84, 0.86), legend.text = element_text(size = 7.5))
save_fig(f2, "f2_texture_triangle", 5.4, 5.0)

# ---------------------------------------------------------------------------
# F3. Constraint structure: the 2x2, scored on accuracy AND on plausibility
# ---------------------------------------------------------------------------
message("F3 constraint structure")
acc <- data.frame(
  model = rep(met$model, 2),
  key   = rep(c("M1", "M2", "M3", "M4", "R3", "R2"), 2),
  stat  = rep(c("pooled~italic(R)^2", "within-suction~italic(R)^2"),
              each = nrow(met)),
  value = c(met$R2_pooled, met$R2_within), stringsAsFactors = FALSE)
acc$key <- factor(acc$key, levels = c("M1", "M2", "M3", "M4", "R3", "R2"))

## M4 is far off-scale; it is clipped and labelled rather than allowed to
## compress every other bar into invisibility.
YLO <- -0.35
acc$shown  <- pmax(acc$value, YLO)
acc$offsc  <- acc$value < YLO

pa <- ggplot(acc, aes(key, shown, fill = key)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_col(width = 0.68, colour = "grey20", linewidth = 0.25) +
  geom_text(data = acc[!acc$offsc, ],
            aes(label = sprintf("%.3f", value)), vjust = -0.4, size = 2.5) +
  geom_text(data = acc[acc$offsc, ],
            aes(y = YLO + 0.03, label = sprintf("%.2f", value)),
            vjust = 0, size = 2.5, colour = "white", fontface = "bold") +
  facet_wrap(~stat, labeller = label_parsed) +
  scale_fill_manual(values = COL[c("M1","M2","M3","M4","R3","R2")],
                    guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.13))) +
  coord_cartesian(ylim = c(YLO, 0.92)) +
  labs(x = NULL, y = expression(italic(R)^2),
       subtitle = "(a)  Accuracy on the held-out test set. The M4 bars are clipped; their true values are printed inside them.")

## Four failure modes, not three. theta < 0 OUTSIDE the measured window is
## included because it is the one axis on which M1 is the WORST model: the
## published S3 residual drives its dry end below zero in every curve. Leaving
## it out would make the recommended model look unblemished.
WHAT <- c("above porosity",
          "negative inside\nmeasured window",
          "negative outside\nmeasured window",
          "degenerate\n(theta == 0 everywhere)")
pll <- data.frame(
  key  = rep(c("M1", "M2", "M3", "M4"), times = 4),
  what = factor(rep(WHAT, each = 4), levels = WHAT),
  pct  = c(met$pct_over_porosity[1:4], met$pct_negative_in_window[1:4],
           met$pct_negative_extrap[1:4], met$pct_flat_degenerate[1:4]),
  stringsAsFactors = FALSE)
pll$key <- factor(pll$key, levels = c("M1", "M2", "M3", "M4"))

pb <- ggplot(pll, aes(key, pct, fill = key)) +
  geom_col(width = 0.68, colour = "grey20", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.1f", pct)), vjust = -0.4, size = 2.4) +
  facet_wrap(~what, nrow = 1) +
  scale_fill_manual(values = COL[c("M1","M2","M3","M4")], guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(x = NULL, y = "% of test curves",
       subtitle = "(b)  Physical plausibility over the full predicted domain (pF -2 to 7.6), which accuracy inside the measured window cannot see.")

f3 <- pa / pb +
  plot_annotation(
    caption = paste(
      "M1 monotone integral + physics residuals   |   M2 monotone integral only   |",
      "M3 free output head only   |   M4 free head + physics residuals   |   R2, R3 Rosetta"),
    theme = theme(plot.caption = element_text(size = 7, colour = "grey30",
                                              hjust = 0)))
save_fig(f3, "f3_constraint_structure", 8.4, 6.0)

# ---------------------------------------------------------------------------
# F4. Where the pooled skill comes from
# ---------------------------------------------------------------------------
message("F4 skill decomposition")
o  <- te$theta_n; pm <- as.numeric(preds$M1)
te$null_pred <- ave(o, te$matric_head, FUN = mean)
r2_mod  <- R2f(o, pm); r2_null <- R2f(o, te$null_pred)
skill   <- 1 - sum((o - pm)^2) / sum((o - te$null_pred)^2)
f_betw  <- var(te$null_pred) / var(o)

by_h <- do.call(rbind, lapply(split(seq_along(o), te$matric_head), function(i)
  data.frame(head_cm = te$matric_head[i[1]], pF = te$pF[i[1]], n = length(i),
             r2 = R2f(o[i], pm[i]))))

pa <- ggplot(data.frame(o = o, p = pm, pF = te$pF),
             aes(o, p, colour = pF)) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.4, colour = "grey30") +
  geom_point(size = 0.5, alpha = 0.45) +
  scale_colour_viridis_c(option = "viridis", direction = -1,
                         name = "pF") +
  coord_equal(xlim = c(0, 0.62), ylim = c(0, 0.62)) +
  labs(x = expression(observed~theta~(m^3~m^-3)),
       y = expression(predicted~theta~(m^3~m^-3)),
       subtitle = "(a)  Pooled scatter, layered by suction") +
  theme(legend.position = c(0.86, 0.26), legend.key.height = unit(0.35, "cm"),
        legend.key.width = unit(0.22, "cm"), legend.title = element_text(size = 7),
        legend.text = element_text(size = 6.5))

pb <- ggplot(by_h, aes(pF, r2)) +
  geom_hline(aes(yintercept = r2_mod, linetype = "pooled R2"),
             colour = COL[["M1"]], linewidth = 0.45) +
  geom_hline(aes(yintercept = skill, linetype = "within-suction R2"),
             colour = "grey25", linewidth = 0.45) +
  geom_line(linewidth = 0.4, colour = "grey40") +
  geom_point(aes(size = n), colour = COL[["M1"]]) +
  scale_size_continuous(range = c(1.2, 3.2), guide = "none") +
  scale_linetype_manual(NULL, values = c("pooled R2" = "dashed",
                                         "within-suction R2" = "dotted")) +
  coord_cartesian(ylim = c(0, 0.85)) +
  labs(x = "pF", y = expression(italic(R)^2~at~that~suction),
       subtitle = "(b)  No single suction attains the pooled value") +
  theme(legend.position = c(0.33, 0.14), legend.text = element_text(size = 7))

vp <- data.frame(
  part = factor(c("between suctions\n(curve shape)",
                  "within suction,\nexplained",
                  "within suction,\nunexplained"),
                levels = c("between suctions\n(curve shape)",
                           "within suction,\nexplained",
                           "within suction,\nunexplained")),
  frac = c(f_betw, (1 - f_betw) * skill, (1 - f_betw) * (1 - skill)))
pc <- ggplot(vp, aes(x = "", y = frac, fill = part)) +
  geom_col(width = 0.55, colour = "grey20", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.1f%%", 100 * frac)),
            position = position_stack(vjust = 0.5), size = 2.6) +
  scale_fill_manual(NULL, values = c("grey78", COL[["M1"]], "#F0A58F")) +
  labs(x = NULL, y = expression(fraction~of~observed~variance~"in"~theta),
       subtitle = "(c)  Variance partition") +
  theme(legend.position = "right", legend.text = element_text(size = 7),
        axis.ticks.x = element_blank())

## Drawn narrower than it looks natural at, and with a larger base size: the
## manuscript scales every figure to the text width, so a wide figure arrives
## with its type shrunk. 7.6 in scales by ~0.86 instead of ~0.68.
f4 <- (pa + pb + pc + plot_layout(widths = c(1, 1, 0.85))) & theme_pub(10.5)
save_fig(f4, "f5_skill_decomposition", 7.6, 3.0)

# ---------------------------------------------------------------------------
# F5. Predicted vs observed, by USDA texture class
# ---------------------------------------------------------------------------
message("F5 predicted vs observed by texture")
pv <- data.frame(o = o, p = pm, Texture = te$Texture, stringsAsFactors = FALSE)
ann <- do.call(rbind, lapply(split(pv, pv$Texture), function(g)
  data.frame(Texture = g$Texture[1], n = nrow(g),
             r2 = if (nrow(g) > 2) R2f(g$o, g$p) else NA_real_,
             rmse = sqrt(mean((g$o - g$p)^2)), stringsAsFactors = FALSE)))
ann <- ann[order(-ann$n), ]
lev <- ann$Texture
pv$Texture  <- factor(pv$Texture, levels = lev)
ann$Texture <- factor(ann$Texture, levels = lev)
ann$lab <- sprintf("italic(R)^2 == %s", ifelse(is.na(ann$r2), "NA",
                                               sprintf("%.2f", ann$r2)))
ann$lab2 <- sprintf("n == %d", ann$n)

f5 <- ggplot(pv, aes(o, p)) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.35, colour = "grey30") +
  geom_point(size = 0.55, alpha = 0.5, colour = COL[["M1"]]) +
  geom_text(data = ann, aes(x = 0.02, y = 0.60, label = lab), parse = TRUE,
            hjust = 0, size = 2.4, colour = "grey15") +
  geom_text(data = ann, aes(x = 0.02, y = 0.53, label = lab2), parse = TRUE,
            hjust = 0, size = 2.4, colour = "grey35") +
  facet_wrap(~Texture, ncol = 4) +
  coord_equal(xlim = c(0, 0.65), ylim = c(0, 0.65)) +
  scale_x_continuous(breaks = c(0, 0.2, 0.4, 0.6)) +
  scale_y_continuous(breaks = c(0, 0.2, 0.4, 0.6)) +
  labs(x = expression(observed~theta~(m^3~m^-3)),
       y = expression(predicted~theta~(m^3~m^-3)),
       subtitle = sprintf("M1, test set, ordered by number of observations. Panels with fewer than ~50 observations (Sandy Clay n = %d, Silty Clay n = %d) are not interpretable as class-level skill.",
                          ann$n[ann$Texture == "Sandy Clay"],
                          ann$n[ann$Texture == "Silty Clay"]))
save_fig(f5, "f6_pred_obs_texture", 7.2, 6.4)

message("\ndone: ", length(list.files(FIG, pattern = "\\.pdf$")), " figures so far")

# ---------------------------------------------------------------------------
# F6. What the four models actually predict, over the whole domain
# ---------------------------------------------------------------------------
## This is the figure the accuracy table cannot replace. Every model in F3(a)
## except M4 scores around 0.77 inside the measured window; outside it they
## disagree completely, and the disagreement is what the constraints are for.
message("F6 full-domain curves")

## One representative test horizon per texture class: the one whose measured
## curve is closest to the class median at every suction, among horizons with
## the full set of 7 points where possible.
pick_rep <- function(cls) {
  g <- te[te$Texture == cls, ]
  if (!nrow(g)) return(NULL)
  np <- table(g$labsampnum)
  cand <- names(np)[np == max(np)]
  g <- g[g$labsampnum %in% cand, ]
  med <- ave(g$theta_n, g$matric_head, FUN = stats::median)
  sc  <- tapply(abs(g$theta_n - med), g$labsampnum, mean)
  names(sc)[which.min(sc)]
}
CLS <- c("Sand", "Loamy Sand", "Sandy Loam", "Loam", "Silt Loam",
         "Silty Clay Loam")
reps <- stats::setNames(lapply(CLS, pick_rep), CLS)
reps <- reps[!vapply(reps, is.null, TRUE)]

nd <- te[te$labsampnum %in% unlist(reps), ]
nd <- nd[!duplicated(nd$labsampnum), ]
nd$Depth_label <- nd$depth

curves <- do.call(rbind, lapply(c("M1", "M2", "M3", "M4"), function(k) {
  f <- load_swrc_model(dir = MOD, name = paste0("ldm_", k))
  cu <- predict_swrc_dense(f, newdata = nd, n_points = 400L)
  cu <- as.data.frame(cu)
  cu$model <- k
  cu
}))
curves$Texture <- factor(curves$Texture, levels = CLS)
curves$model   <- factor(curves$model, levels = c("M1", "M2", "M3", "M4"),
                         labels = LAB)

obs <- te[te$labsampnum %in% unlist(reps), ]
obs$Texture <- factor(obs$Texture, levels = CLS)
por <- nd[, c("Texture", "porosity")]
por$Texture <- factor(por$Texture, levels = CLS)

f6 <- ggplot() +
  annotate("rect", xmin = OBS_LO, xmax = OBS_HI, ymin = -Inf, ymax = Inf,
           fill = "grey90", alpha = 0.55) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey45") +
  geom_hline(data = por, aes(yintercept = porosity),
             linetype = "dashed", linewidth = 0.35, colour = "grey35") +
  geom_line(data = curves, aes(pF, theta, colour = model), linewidth = 0.6) +
  geom_point(data = obs, aes(pF, theta_n), size = 1.25, shape = 21,
             fill = "white", colour = "grey10", stroke = 0.45) +
  facet_wrap(~Texture, ncol = 3) +
  scale_colour_manual(NULL, values = stats::setNames(
    unname(COL[c("M1","M2","M3","M4")]), LAB)) +
  scale_x_continuous(breaks = seq(-2, 7, 2)) +
  coord_cartesian(ylim = c(-0.15, 0.95)) +
  labs(x = "pF", y = expression(theta~(m^3~m^-3)),
       subtitle = "Grey band: the suction range in which measurements exist (pF 1.79-4.18). Dashed line: that horizon's porosity. Points: measured values.\nEverything outside the band is produced by the architecture and the residuals, not by data.") +
  theme(legend.position = "bottom", legend.text = element_text(size = 7.5),
        plot.subtitle = element_text(size = 7.2)) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE,
                               override.aes = list(linewidth = 1.1)))
save_fig(f6, "f4_full_domain_curves", 7.4, 5.8)

# ---------------------------------------------------------------------------
# F7. Sensitivity to the penalty weight
# ---------------------------------------------------------------------------
message("F7 lambda sensitivity")
ls_ <- utils::read.csv(file.path(MOD, "lambda_sensitivity.csv"),
                       stringsAsFactors = FALSE)
ls_$head <- factor(ls_$head, levels = c("monotone", "free"),
                   labels = c("monotone integral head", "free output head"))

pa <- ggplot(ls_, aes(lambda45, R2_pooled, colour = head, shape = head)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey45") +
  geom_line(linewidth = 0.5) + geom_point(size = 2) +
  scale_x_log10(breaks = c(1, 10, 100, 1000)) +
  scale_colour_manual(NULL, values = c(COL[["M1"]], COL[["M4"]])) +
  scale_shape_manual(NULL, values = c(16, 17)) +
  coord_cartesian(ylim = c(-5.2, 1)) +
  labs(x = expression(lambda[4] == lambda[5]), y = expression(pooled~italic(R)^2),
       subtitle = "(a)  Accuracy") +
  theme(legend.position = c(0.45, 0.45), legend.text = element_text(size = 7))

pb <- ggplot(ls_, aes(lambda45, pct_flat_degenerate, colour = head,
                      shape = head)) +
  geom_line(linewidth = 0.5) + geom_point(size = 2) +
  scale_x_log10(breaks = c(1, 10, 100, 1000)) +
  scale_colour_manual(NULL, values = c(COL[["M1"]], COL[["M4"]]),
                      guide = "none") +
  scale_shape_manual(NULL, values = c(16, 17), guide = "none") +
  labs(x = expression(lambda[4] == lambda[5]),
       y = "% of curves collapsed to theta == 0",
       subtitle = "(b)  Degeneracy")

ss <- data.frame(
  lambda45 = rep(ls_$lambda45, 2), head = rep(ls_$head, 2),
  which = rep(c("S2: theta(6.2) >= 0", "S3: theta(7.6) <= 0"),
              each = nrow(ls_)),
  pct = c(ls_$pct_S2_met, ls_$pct_S3_met))
pc <- ggplot(ss, aes(lambda45, pct, colour = head, shape = head)) +
  geom_line(linewidth = 0.5) + geom_point(size = 2) +
  facet_wrap(~which) +
  scale_x_log10(breaks = c(1, 10, 100, 1000)) +
  scale_colour_manual(NULL, values = c(COL[["M1"]], COL[["M4"]]),
                      guide = "none") +
  scale_shape_manual(NULL, values = c(16, 17), guide = "none") +
  coord_cartesian(ylim = c(0, 104)) +
  labs(x = expression(lambda[4] == lambda[5]), y = "% of test curves meeting it",
       subtitle = "(c)  Constraint satisfaction. At the two largest weights the free head meets BOTH in 100% of curves\n      -- by predicting theta == 0, which satisfies them at zero cost.")

f7 <- (pa | pb) / pc + plot_layout(heights = c(1, 1))
save_fig(f7, "f7_lambda_sensitivity", 7.4, 5.4)

# ---------------------------------------------------------------------------
# F8. The S3 residual: its form, its weight, and how much the seed decides
# ---------------------------------------------------------------------------
message("F8 S3 form and weight")
sc <- utils::read.csv(file.path(MOD, "s3_form_control.csv"),
                      stringsAsFactors = FALSE)
g26 <- sc[sc$seed == 2026, ]
g26$form <- factor(g26$s3_form, levels = c("inequality", "equality"),
                   labels = c("as published:  relu(theta(7.6))",
                              "as an equality:  |theta(7.6)|"))

pa <- ggplot(g26, aes(lambda5, mean_abs_theta_76, colour = form, shape = form)) +
  geom_line(linewidth = 0.5) + geom_point(size = 2.2) +
  scale_x_log10(breaks = c(1, 10, 100, 1000)) +
  scale_colour_manual(NULL, values = c(COL[["ineq"]], COL[["eq"]])) +
  scale_shape_manual(NULL, values = c(17, 16)) +
  labs(x = expression(lambda[5]), y = expression(mean~group("|", theta(7.6), "|")),
       subtitle = "(a)  How far the dry end sits from zero") +
  theme(legend.position = c(0.37, 0.84), legend.text = element_text(size = 7))

pb <- ggplot(g26, aes(lambda5, R2_pooled, colour = form, shape = form)) +
  geom_line(linewidth = 0.5) + geom_point(size = 2.2) +
  scale_x_log10(breaks = c(1, 10, 100, 1000)) +
  scale_colour_manual(NULL, values = c(COL[["ineq"]], COL[["eq"]]),
                      guide = "none") +
  scale_shape_manual(NULL, values = c(17, 16), guide = "none") +
  labs(x = expression(lambda[5]), y = expression(pooled~italic(R)^2),
       subtitle = "(b)  Accuracy: the equality collapses\n      at the published weight") +
  annotate("text", x = 1000, y = 0.22, label = "published\nconfiguration",
           size = 2.2, colour = "grey30", hjust = 1)

## Seed replication. Three configurations differ only in the dry-end residual
## (lambda4 = 1000 throughout) and come from p06; the fourth is the competing
## cell from the p03 sweep, lambda4 = lambda5 = 100, refitted at the same three
## seeds by p08. It is included because it looked better than the recommended
## configuration at seed 2026, and a reader is entitled to see whether it still
## does once the seed is resampled.
l100 <- utils::read.csv(file.path(MOD, "lambda100_control.csv"),
                        stringsAsFactors = FALSE)
cfg <- list(list(src = "sc",   f = "inequality", l = 1000,
                 tag = "published\nineq, l4=l5=1000"),
            list(src = "sc",   f = "inequality", l = 1,
                 tag = "control\nineq, l5 = 1"),
            list(src = "sc",   f = "equality",   l = 1,
                 tag = "candidate\neq, l5 = 1"),
            list(src = "l100", f = "inequality", l = 100,
                 tag = "rival weight\nineq, l4=l5=100"))
pick <- function(z) {
  if (identical(z$src, "l100")) l100
  else sc[sc$s3_form == z$f & sc$lambda5 == z$l, ]
}
MET <- c(R2_pooled = "pooled~italic(R)^2",
         pct_S2_met = "S2~met~('%'~of~curves)",
         mean_abs_theta_76 = "mean~group('|',theta(7.6),'|')",
         pct_negative_in_window = "theta<0~inside~window~('%')")
sg <- do.call(rbind, lapply(cfg, function(z) {
  r <- pick(z)
  stopifnot(nrow(r) == 3L)
  do.call(rbind, lapply(names(MET), function(m)
    data.frame(tag = z$tag, metric = MET[[m]], n = nrow(r),
               mid = mean(r[[m]]), lo = min(r[[m]]), hi = max(r[[m]]),
               stringsAsFactors = FALSE)))
}))
sg$tag    <- factor(sg$tag, levels = vapply(cfg, function(z) z$tag, ""))
sg$metric <- factor(sg$metric, levels = unname(MET))

pc <- ggplot(sg, aes(mid, tag, colour = tag)) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.7) +
  geom_point(size = 2.2) +
  facet_wrap(~metric, scales = "free_x", nrow = 1, labeller = label_parsed) +
  scale_colour_manual(values = c("grey45", COL[["M2"]], COL[["eq"]],
                                 COL[["M3"]]),
                      guide = "none") +
  labs(x = NULL, y = NULL,
       subtitle = paste0("(c)  Three random seeds; point is the mean, bar the full range. Only the dry end separates the candidate from the\n",
                         "      published configuration by more than the seed spread -- S2 satisfaction swings 15 percentage points on the seed\n",
                         "      alone. The rival cell from the weight sweep ties the candidate on accuracy and sits nearly five times further\n",
                         "      from zero at pF 7.6."))
f8 <- (pa | pb) / pc + plot_layout(heights = c(1.15, 1))
save_fig(f8, "f8_s3_form_weight", 8.4, 5.8)

message("\nALL DONE: ", length(list.files(FIG, pattern = "\\.pdf$")), " figures in ", FIG)
