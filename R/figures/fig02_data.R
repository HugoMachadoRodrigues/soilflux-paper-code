## Figure 2 -- what the dataset is: where the pedons are, what textures they
## cover, and which suctions were actually measured. The third panel matters
## for everything after it: the model is asked about pF -2 to 7.6, but the
## data only cover about pF 1.8 to 4.2, so both ends of every curve are
## extrapolation.
source("_design.R")
suppressPackageStartupMessages({ library(patchwork); library(ggtext) })

B        <- Sys.getenv("PTF_LDM_DIR", unset = file.path(path.expand("~"), "ptf-ldm-build-v2"))
MONO_TOL <- 0.02

long  <- readRDS(file.path(B, "ldm_long.rds"))
split <- readRDS(file.path(B, "ldm_split.rds"))
long$set <- split$set[match(long$pedon_key, split$pedon_key)]
stopifnot(!anyNA(long$set))
prim  <- long[long$max_rise <= MONO_TOL, , drop = FALSE]
ped   <- prim[!duplicated(prim$pedon_key), ]
hz    <- prim[!duplicated(prim$labsampnum), ]

conus <- ped[ped$region == "CONUS" & !is.na(ped$lat), ]
n_off <- sum(ped$region %in% c("Alaska", "Hawaii"))
n_noc <- sum(ped$region == "no coordinates")
NSET  <- table(factor(ped$set, levels = c("train", "validation", "test")))

## partitions get their own hues, kept apart from the colours that mean a
## physics weight in the later figures
COL <- c(train = "#AEB6BD", validation = "#5E8C3A", test = "#2F6DB5")
SZ  <- c(train = 0.7, validation = 0.95, test = 0.95)

# ------------------------------------------------------------------- (a) map
states <- ggplot2::map_data("state")
pa <- ggplot() +
  geom_polygon(data = states, aes(long, lat, group = group),
               fill = "#FAFBFB", colour = PAL[["rule"]], linewidth = 0.22)
for (s in names(COL)) pa <- pa +
  geom_point(data = conus[conus$set == s, ], aes(lon, lat),
             colour = COL[[s]], size = SZ[[s]], alpha = 0.8, stroke = 0)
pa <- pa +
  coord_map("albers", lat0 = 29.5, lat1 = 45.5,
            xlim = c(-125, -66), ylim = c(24, 50)) +
  labs(title = "a   Pedons across the United States",
       subtitle = sprintf(
         "<span style='color:%s'>**%d training**</span>, <span style='color:%s'>**%d validation**</span> and <span style='color:%s'>**%d test pedons**</span>, split at pedon<br>level, so no horizon of a pedon falls in two partitions",
         COL[["train"]], NSET[["train"]], COL[["validation"]], NSET[["validation"]],
         COL[["test"]], NSET[["test"]])) +
  theme_blank() +
  theme(plot.subtitle = element_markdown(size = 7.9, colour = PAL[["ink2"]],
                                         lineheight = 1.3, margin = margin(b = 1)))

# -------------------------------------------------------------- (b) triangle
usda <- function(cl, si, sa)
  ifelse(si + 1.5*cl < 15, "Sand",
  ifelse(si + 1.5*cl >= 15 & si + 2*cl < 30, "Loamy Sand",
  ifelse((cl >= 7 & cl < 20 & sa > 52 & si + 2*cl >= 30) |
         (cl < 7 & si < 50 & si + 2*cl >= 30), "Sandy Loam",
  ifelse(cl >= 7 & cl < 27 & si >= 28 & si < 50 & sa <= 52, "Loam",
  ifelse((si >= 50 & cl >= 12 & cl < 27) | (si >= 50 & si < 80 & cl < 12), "Silt Loam",
  ifelse(si >= 80 & cl < 12, "Silt",
  ifelse(cl >= 20 & cl < 35 & si < 28 & sa > 45, "Sandy Clay Loam",
  ifelse(cl >= 27 & cl < 40 & sa > 20 & sa <= 45, "Clay Loam",
  ifelse(cl >= 27 & cl < 40 & sa <= 20, "Silty Clay Loam",
  ifelse(cl >= 35 & sa > 45, "Sandy Clay",
  ifelse(cl >= 40 & si >= 40, "Silty Clay", "Clay")))))))))))
bary <- function(cl, si) data.frame(X = (si + 0.5*cl)/100, Y = (sqrt(3)/2)*cl/100)

gr <- expand.grid(cl = seq(0, 100, 0.4), si = seq(0, 100, 0.4))
gr <- gr[gr$cl + gr$si <= 100, ]; gr$sa <- 100 - gr$cl - gr$si
gr$cls <- usda(gr$cl, gr$si, gr$sa); gr <- cbind(gr, bary(gr$cl, gr$si))
hzb <- cbind(hz, bary(hz$clay, hz$silt))
ctr <- aggregate(cbind(X, Y) ~ cls, gr, mean)
SHORT <- c(Clay="C", "Clay Loam"="CL", Loam="L", "Loamy Sand"="LS", Sand="S",
           "Sandy Clay"="SC", "Sandy Clay Loam"="SCL", "Sandy Loam"="SL",
           Silt="Si", "Silt Loam"="SiL", "Silty Clay"="SiC",
           "Silty Clay Loam"="SiCL")
ctr$short <- SHORT[ctr$cls]
tri <- bary(c(0, 0, 100), c(0, 100, 0))
nclass <- as.data.frame(table(hz$Texture), stringsAsFactors = FALSE)
names(nclass) <- c("cls", "n")
ctr$n <- nclass$n[match(ctr$cls, nclass$cls)]; ctr$n[is.na(ctr$n)] <- 0
thin <- ctr[ctr$n > 0 & ctr$n < 60, ]

## class boundaries: grid cells whose neighbour belongs to another class
key <- function(cl, si) paste(round(cl, 1), round(si, 1))
cls_at <- setNames(gr$cls, key(gr$cl, gr$si))
nb1 <- cls_at[key(gr$cl + 0.4, gr$si)]; nb2 <- cls_at[key(gr$cl, gr$si + 0.4)]
edge <- gr[(!is.na(nb1) & nb1 != gr$cls) | (!is.na(nb2) & nb2 != gr$cls), ]
pb <- ggplot() +
  geom_point(data = edge, aes(X, Y), colour = PAL[["ink3"]], size = 0.22, stroke = 0) +
  geom_polygon(data = tri, aes(X, Y), fill = NA, colour = PAL[["ink3"]],
               linewidth = 0.3)
for (s in names(COL)) pb <- pb +
  geom_point(data = hzb[hzb$set == s, ], aes(X, Y),
             colour = COL[[s]], size = SZ[[s]] * 0.65, alpha = 0.7, stroke = 0)
pb <- pb +
  geom_label(data = ctr, aes(X, Y, label = short), size = 2.2, linewidth = 0,
             label.padding = unit(0.08, "lines"), fill = scales::alpha("white", 0.75),
             colour = PAL[["ink"]], family = FONT_M) +
  lab(0.5, -0.07, "←  sand", size = 2.2, colour = PAL[["ink2"]]) +
  lab(0.16, 0.46, "clay  →", size = 2.2, colour = PAL[["ink2"]], angle = 60) +
  lab(0.85, 0.46, "silt  →", size = 2.2, colour = PAL[["ink2"]], angle = -60) +
  coord_equal(xlim = c(-0.03, 1.03), ylim = c(-0.10, 0.93)) +
  labs(title = "b   Most of the texture triangle is covered",
       subtitle = sprintf("One point per horizon, %s horizons in all.",
                          format(nrow(hz), big.mark = ","))) +
  theme_blank() +
  theme(plot.subtitle = element_markdown(size = 7.9, colour = PAL[["ink2"]],
                                         lineheight = 1.3, margin = margin(b = 1)))

# ---------------------------------------------- (c) which suctions exist
pfc <- aggregate(theta ~ round(pF, 2), prim, length); names(pfc) <- c("pF", "n")
MEAS <- range(prim$pF)
pc <- ggplot() +
  annotate("rect", xmin = -2, xmax = 7.6, ymin = 0, ymax = 1,
           fill = NA, colour = PAL[["ink3"]], linewidth = 0.35, linetype = "22") +
  annotate("rect", xmin = MEAS[1], xmax = MEAS[2], ymin = 0, ymax = 1,
           fill = PAL[["ink2"]], alpha = 0.18) +
  geom_segment(data = pfc, aes(x = pF, xend = pF, y = 0, yend = 1),
               colour = PAL[["ink2"]], linewidth = 0.7) +
  lab(mean(MEAS), -0.38, sprintf("measured: %d suctions,\npF %.1f to %.1f", nrow(pfc), MEAS[1], MEAS[2]),
      size = 2.3, colour = PAL[["ink2"]], family = FONT_M, vjust = 1) +
  lab(-0.1, 0.5, "extrapolated", size = 2.2, colour = PAL[["ink3"]]) +
  lab(5.9, 0.5, "extrapolated", size = 2.2, colour = PAL[["ink3"]]) +
  scale_x_continuous(breaks = seq(-2, 7, 1), limits = c(-2.1, 7.7)) +
  scale_y_continuous(limits = c(-1.25, 1.5)) +
  labs(title = "c   The data cover pF 1.8–4.2; the model is asked about pF −2 to 7.6", x = "pF  (log10 of suction in cm)") +
  theme_fig() +
  theme(axis.text.y = element_blank(), axis.title.y = element_blank(), axis.ticks.y = element_blank(),
        panel.grid = element_blank(), panel.grid.major = element_blank(),
        axis.ticks.x = element_line(colour = PAL[["rule"]]))

fig <- (pa + pb + plot_layout(widths = c(1.32, 1))) / pc +
  plot_layout(heights = c(1, 0.34)) +
  plot_annotation(
    caption = sprintf(
      "A further %d US pedons (Alaska and Hawaii) and %d without coordinates are used but cannot be mapped. %s\nhold fewer than 60 horizons each and are shown as coverage only. Only horizons whose measured curve is monotone (rise at most 0.02) are used.",
      n_off, n_noc, paste(thin$cls, collapse = ", ")),
    theme = theme_fig())
save_fig(fig, "fig02_data", 7.2, 4.3)
