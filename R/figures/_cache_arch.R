## Extract what Figure 1 needs from the fitted M1 and M3 models, once, and
## cache it. The schematic then draws REAL output: the monotone curve the
## integral produces, its own slope profile, and what the free head does with
## the same horizon.
suppressPackageStartupMessages({ library(soilFlux) })

B   <- Sys.getenv("PTF_LDM_DIR", unset = file.path(path.expand("~"), "ptf-ldm-build"))
MOD <- file.path(B, "models")
MONO_TOL <- 0.02

long  <- readRDS(file.path(B, "ldm_long.rds"))
split <- readRDS(file.path(B, "ldm_split.rds"))
long$depth_label <- sprintf("%g-%g", long$hzn_top, long$hzn_bot)

dat <- prepare_swrc_data(long,
  x_cols = c(PEDON_ID = "pedon_key", sand = "sand", silt = "silt", clay = "clay",
             soc = "oc", bd = "bd", matric_head = "matric_head",
             water_content = "theta", depth = "depth_label"),
  depth_col = "depth_label", fix_bd = FALSE, fix_theta = FALSE)
dat$set        <- split$set[match(dat$PEDON_ID, split$pedon_key)]
dat$max_rise   <- long$max_rise
dat$labsampnum <- long$labsampnum
dat$porosity   <- long$porosity

te <- dat[dat$max_rise <= MONO_TOL & dat$set == "test", , drop = FALSE]

## one Loam horizon with the full set of measured points: a typical curve,
## chosen for completeness rather than for looking good
g    <- te[te$Texture == "Loam", ]
np   <- table(g$labsampnum)
cand <- names(np)[np == max(np)]
g    <- g[g$labsampnum %in% cand, ]
med  <- ave(g$theta_n, g$matric_head, FUN = stats::median)
pick <- names(which.min(tapply(abs(g$theta_n - med), g$labsampnum, mean)))
message("horizonte escolhido: ", pick)

nd <- te[te$labsampnum == pick, ]
obs <- data.frame(pF = nd$pF, theta = nd$theta_n)
nd1 <- nd[1, , drop = FALSE]; nd1$Depth_label <- nd1$depth

dense <- function(name) {
  f  <- load_swrc_model(dir = MOD, name = name)
  cu <- as.data.frame(predict_swrc_dense(f, newdata = nd1, n_points = 400L))
  cu <- cu[order(cu$pF), ]
  data.frame(pF = cu$pF, theta = cu$theta)
}
m1 <- dense("ldm_M1")   # monotone integral + physics  (the proposal)
m3 <- dense("ldm_M3")   # free output head, no physics (what is not forbidden)

## the integrand: -d(theta)/d(pF). Under the monotone head this IS the
## softplus slope output, and it is non-negative by construction.
slope <- function(d) {
  s <- -diff(d$theta) / diff(d$pF)
  data.frame(pF = (d$pF[-1] + d$pF[-length(d$pF)]) / 2, s = s)
}

saveRDS(list(obs = obs, m1 = m1, m3 = m3, s1 = slope(m1), s3 = slope(m3),
             porosity = nd1$porosity, texture = nd1$Texture,
             theta_s = max(m1$theta), labsampnum = pick),
        "cache_arch.rds")
message("cache_arch.rds escrito | theta_s = ", round(max(m1$theta), 3),
        " | porosidade = ", round(nd1$porosity, 3),
        " | min slope M1 = ", signif(min(slope(m1)$s), 3),
        " | min slope M3 = ", signif(min(slope(m3)$s), 3))
