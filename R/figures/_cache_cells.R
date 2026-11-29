## Cache everything the redesigned figures need that costs a TensorFlow load,
## so each fig*.R is fast and runs without Python.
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

## the same horizon as Figure 1, so the reader meets one soil throughout
PICK <- readRDS("cache_arch.rds")$labsampnum
nd   <- te[te$labsampnum == PICK, ]
nd1  <- nd[1, , drop = FALSE]; nd1$Depth_label <- nd1$depth

curves <- do.call(rbind, lapply(c("M1", "M2", "M3", "M4"), function(k) {
  f  <- load_swrc_model(dir = MOD, name = paste0("ldm_", k))
  cu <- as.data.frame(predict_swrc_dense(f, newdata = nd1, n_points = 400L))
  data.frame(model = k, pF = cu$pF, theta = cu$theta)[order(cu$pF), ]
}))

saveRDS(list(curves = curves,
             obs = data.frame(pF = nd$pF, theta = nd$theta_n),
             porosity = nd1$porosity, texture = as.character(nd1$Texture),
             labsampnum = PICK,
             metrics = utils::read.csv(file.path(MOD, "metrics_primary.csv"),
                                       stringsAsFactors = FALSE)),
        "cache_cells.rds")

for (k in c("M1","M2","M3","M4")) {
  z <- curves[curves$model == k, ]
  message(sprintf("%s: theta %.3f .. %.3f | sobe acima da porosidade (%.3f)? %s | cruza zero? %s",
                  k, min(z$theta), max(z$theta), nd1$porosity,
                  if (max(z$theta) > nd1$porosity) "SIM" else "nao",
                  if (min(z$theta) < 0) "SIM" else "nao"))
}
