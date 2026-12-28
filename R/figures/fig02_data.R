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
COL <- c(train = "#9AA3AA", validation = "#D99000", test = "#2A78D6")
SZ  <- c(train = 1.1, validation = 1.45, test = 1.45)

# ------------------------------------------------------------------- (a) map
## projected first and drawn with equal axes, so the map fills its panel
states <- ggplot2::map_data("state")
prj <- function(lon, lat) { p <- mapproj::mapproject(lon, lat, projection = "albers", parameters = c(29.5, 45.5),
                                                     orientation = c(90, 0, -96)); data.frame(X = p$x, Y = p$y) }
states <- cbind(states, prj(states$long, states$lat))
conus  <- cbind(as.data.frame(conus), prj(conus$lon, conus$lat))
pa <- ggplot() +
  geom_polygon(data = states, aes(X, Y, group = group), fill = "#E8EDF0", colour = "white", linewidth = 0.35)
for (s in names(COL)) pa <- pa +
  geom_point(data = conus[conus$set == s, ], aes(X, Y), shape = 21, fill = COL[[s]], colour = "white",
             size = SZ[[s]], stroke = 0.15)
pa <- pa + coord_equal(expand = FALSE, clip = "off") + labs(title = "(a)") + theme_blank()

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
  coord_equal(xlim = c(-0.03, 1.03), ylim = c(-0.09, 0.88), expand = FALSE) +
  labs(title = "(b)") +
  theme_blank()

# ---------------------------------------------- (c) which suctions exist
prim$k <- round(prim$pF, 2)
pfc <- as.data.frame(table(k = prim$k, set = factor(prim$set, rev(names(COL)))), stringsAsFactors = FALSE)
pfc$k <- as.numeric(pfc$k); pfc$set <- factor(pfc$set, rev(names(COL)))
tot <- aggregate(Freq ~ k, pfc, sum)
MEAS <- range(prim$pF)
bar <- c("0.06" = 0, "0.1" = 0, "1/3" = 0, "1" = 0, "2" = 0, "5" = 0, "15" = 0)
tot$bar <- names(bar)
YM <- 2800
pc <- ggplot() +
  annotate("rect", xmin = c(-2, MEAS[2] + 0.12), xmax = c(MEAS[1] - 0.12, 7.6), ymin = 0, ymax = YM, fill = "#F1F4F6") +
  geom_col(data = pfc, aes(k, Freq, fill = set), width = 0.15, colour = "white", linewidth = 0.2) +
  geom_text(data = tot, aes(k - ifelse(k < 1.9, 0.07, 0), Freq + 130, label = format(Freq, big.mark = ",", trim = TRUE)), size = 2.2, family = FONT_M, colour = PAL[["ink"]]) +
  lab(-0.17, YM / 2, "no measurements\ncurves are extrapolated", size = 2.7, colour = PAL[["ink2"]]) +
  lab(5.95, YM / 2, "no measurements\ncurves are extrapolated", size = 2.7, colour = PAL[["ink2"]]) +
  annotate("segment", x = WP, xend = WP, y = 0, yend = 0, colour = PAL[["ink"]]) +
  scale_fill_manual(values = COL, guide = "none") +
  scale_pf(limits = c(-2, 7.6), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, YM), expand = c(0, 0), breaks = seq(0, 2000, 1000), labels = scales::comma) +
  labs(title = "(c)", x = XPF, y = "Measurements") + theme_fig() +
  theme(panel.grid.major.x = element_blank())
## one key for the three panels
kd <- data.frame(x = c(0, 0.27, 0.565), s = names(COL), t = sprintf("%s (%d pedons)", c("Training", "Validation", "Test"), NSET))
pk <- ggplot(kd) + geom_point(aes(x, 0, fill = I(COL[s])), shape = 21, colour = "white", size = 3.2) +
  geom_text(aes(x + 0.015, 0, label = t), hjust = 0, size = 3, family = FONT_M, colour = PAL[["ink"]]) +
  scale_x_continuous(limits = c(-0.01, 1)) + theme_blank() + theme(plot.margin = margin(0, 4, 0, 4))
fig <- pk / (pa + pb + plot_layout(widths = c(1.62, 1))) / pc + plot_layout(heights = c(0.06, 1, 0.68))
## for the caption in the manuscript
message(sprintf("  unmapped: %d Alaska/Hawaii, %d no coordinates; thin classes: %s",
                n_off, n_noc, paste(thin$cls, collapse = ", ")))
save_fig(fig, "fig02_data", 7.2, 5.0)
