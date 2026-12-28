## _cache_ext.R -- dense predicted curves for the external samples of
## Hohenbrink et al. (2023), for the figures that draw whole curves there.
## Same fits, same covariates as r06_dry_end.R; the curves are checked against
## the point predictions r06 saved. Needs TensorFlow. Writes cache_ext.rds.
suppressPackageStartupMessages(library(soilFlux))
B   <- Sys.getenv("PTF_LDM_DIR", unset = file.path(path.expand("~"), "ptf-ldm-build-v2"))
MOD <- file.path(B, Sys.getenv("PTF_MODELS", unset = "models_a4"))
X   <- readRDS(file.path(MOD, "dry_end_results.rds")); D <- X$dry
s   <- D[!duplicated(D$Sample_ID), c("Sample_ID", "sand", "silt", "clay", "soc", "bd_gcm3")]
rownames(s) <- NULL
PF  <- seq(-2, 7.6, length.out = 200)
FITS <- c(mono_nophys = "monotone_nophys_l4-1000_l5-1000_in_s2026",
          mono_g0001  = "monotone_phys_l4-1000_l5-1000_in_g0.001_s2026",
          mono_g1     = "monotone_phys_l4-1000_l5-1000_in_s2026")
at <- function(m) vapply(seq_len(nrow(D)), function(i)
  stats::approx(PF, m[D$Sample_ID[i], ], D$pF[i])$y, 1)
curves <- lapply(FITS, function(id) {
  f <- load_swrc_model(dir = MOD, name = id)
  nd <- s[rep(seq_len(nrow(s)), each = length(PF)), ]; nd$pF <- rep(PF, nrow(s))
  m <- matrix(as.numeric(predict_swrc(f, nd, pf = nd$pF)), ncol = length(PF), byrow = TRUE,
              dimnames = list(s$Sample_ID, NULL))
  dif <- max(abs(at(m) - X$pred_dry[[id]]))
  message(sprintf("%s: largest difference from r06 %.2e", id, dif)); stopifnot(dif < 2e-3)
  m })
r <- X$rosetta[match(s$Sample_ID, X$rosetta$Sample_ID), ]
curves$rosetta3 <- t(vapply(seq_len(nrow(r)), function(i) {
  a <- 10^r$alpha[i]; n <- 10^r$npar[i]
  r$theta_r[i] + (r$theta_s[i] - r$theta_r[i]) / (1 + (a * 10^PF)^n)^(1 - 1/n) }, numeric(length(PF))))
rownames(curves$rosetta3) <- s$Sample_ID
stopifnot(max(abs(at(curves$rosetta3) - X$pred_dry$Rosetta3_H3)) < 2e-3)
ret <- utils::read.csv(file.path(B, "external", "hohenbrink2023", "RetMeas.csv"))
ret <- ret[ret$Sample_ID %in% s$Sample_ID, c("Sample_ID", "MeasType", "pF", "theta")]
saveRDS(list(pf = PF, samples = s, curves = curves, obs = ret), "cache_ext.rds")
message("cache_ext.rds written: ", nrow(s), " samples, ", nrow(ret), " measurements")
