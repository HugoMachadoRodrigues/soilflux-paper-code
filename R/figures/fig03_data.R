## Figure 3 -- what the dataset is: where the pedons are, and what textures
## they cover. Two questions a reader asks before believing any result, so
## they belong in one figure rather than two.
source("_design.R")
suppressPackageStartupMessages({ library(patchwork); library(ggtext) })

B        <- Sys.getenv("PTF_LDM_DIR", unset = file.path(path.expand("~"), "ptf-ldm-build"))
MONO_TOL <- 0.02

long  <- readRDS(file.path(B, "ldm_long.rds"))
split <- readRDS(file.path(B, "ldm_split.rds"))
long$set <- split$set[match(long$pedon_key, split$pedon_key)]
prim  <- long[long$max_rise <= MONO_TOL, , drop = FALSE]
ped   <- prim[!duplicated(prim$pedon_key), ]
hz    <- prim[!duplicated(prim$labsampnum), ]

conus <- ped[ped$region == "CONUS" & !is.na(ped$lat), ]
n_off <- sum(ped$region %in% c("Alaska", "Hawaii"))
n_noc <- sum(ped$region == "no coordinates")
n_tr  <- sum(conus$set == "train"); n_te <- sum(conus$set == "test")

COL_TR <- PAL[["ink3"]]; COL_TE <- PAL[["hard"]]

# ------------------------------------------------------------------- (a) map
states <- ggplot2::map_data("state")
pa <- ggplot() +
  geom_polygon(data = states, aes(long, lat, group = group),
               fill = "#FAFBFB", colour = PAL[["rule"]], linewidth = 0.22) +
  geom_point(data = conus[conus$set == "train", ], aes(lon, lat),
             colour = COL_TR, size = 0.75, alpha = 0.55, stroke = 0) +
  geom_point(data = conus[conus$set == "test", ], aes(lon, lat),
             colour = COL_TE, size = 1.05, alpha = 0.9, stroke = 0) +
  coord_map("albers", lat0 = 29.5, lat1 = 45.5,
            xlim = c(-125, -66), ylim = c(24, 50)) +
  labs(title = "a   Where the soils are",
       subtitle = sprintf(
         "<span style='color:%s'>**%d training pedons**</span> and <span style='color:%s'>**%d held out for test**</span>, split at pedon level<br>so that no horizon of a pedon falls in both partitions",
         COL_TR, n_tr, COL_TE, n_te),
       ) +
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

## how many horizons fall in each class -- the thing a reader needs in order
## to know which panels of the per-class results are worth reading
nclass <- as.data.frame(table(hz$Texture), stringsAsFactors = FALSE)
names(nclass) <- c("cls", "n")
ctr$n <- nclass$n[match(ctr$cls, nclass$cls)]; ctr$n[is.na(ctr$n)] <- 0
thin <- ctr[ctr$n > 0 & ctr$n < 60, ]

pb <- ggplot() +
  ## geom_tile, not geom_raster: the barycentric transform leaves the grid
  ## unevenly spaced in X, which raster warns about and silently shifts
  geom_tile(data = gr, aes(X, Y, fill = cls), alpha = 0.26,
            width = 0.0045, height = 0.0040, show.legend = FALSE) +
  geom_polygon(data = tri, aes(X, Y), fill = NA, colour = PAL[["ink3"]],
               linewidth = 0.3) +
  geom_point(data = hzb[hzb$set == "train", ], aes(X, Y),
             colour = COL_TR, size = 0.45, alpha = 0.4, stroke = 0) +
  geom_point(data = hzb[hzb$set == "test", ], aes(X, Y),
             colour = COL_TE, size = 0.6, alpha = 0.75, stroke = 0) +
  geom_text(data = ctr, aes(X, Y, label = short), size = 2.25,
            colour = PAL[["ink"]], family = FONT_M) +
  scale_fill_viridis_d(option = "mako", begin = 0.45, end = 0.97) +
  lab(0.5, -0.07, "sand  →", size = 2.2, colour = PAL[["ink2"]]) +
  lab(0.16, 0.46, "clay  →", size = 2.2, colour = PAL[["ink2"]], angle = 60) +
  lab(0.85, 0.46, "←  silt", size = 2.2, colour = PAL[["ink2"]], angle = -60) +
  coord_equal(xlim = c(-0.03, 1.03), ylim = c(-0.10, 0.93)) +
  labs(title = "b   What textures they cover",
       subtitle = sprintf("One point per horizon. All twelve USDA classes occur<br>among the %s horizons.",
                          format(nrow(hz), big.mark = ",")),
       ) +
  theme_blank() +
  theme(plot.subtitle = element_markdown(size = 7.9, colour = PAL[["ink2"]],
                                         lineheight = 1.3, margin = margin(b = 1)))

fig <- pa + pb + plot_layout(widths = c(1.32, 1)) +
  plot_annotation(
    caption = sprintf(
      "A further %d US pedons (Alaska and Hawaii) and %d without coordinates are fitted but cannot be mapped.\n%s hold fewer than 60 horizons each, so they are shown as coverage and are not read as\nclass-level results.",
      n_off, n_noc, paste(thin$cls, collapse = ", ")),
    theme = theme_fig())
save_fig(fig, "fig03_data", 7.2, 3.1)
