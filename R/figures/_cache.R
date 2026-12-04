## _cache.R -- everything the figures need that costs a TensorFlow load, in one
## file, so each fig*.R redraws in seconds without Python.
##
## Reads the reanalysis outputs (PTF_LDM_DIR/models): the validation table,
## the seed summary, the test table, the Rosetta audit and the ablation. Draws
## dense curves (pF -2 to 7.6, 200 points, the audit grid) for every common
## test horizon, for the seed-2026 fit of each configuration. Seed 2026 is the
## stage-1 seed; it is used for every illustrative curve, chosen before the
## curves were drawn, so no seed is picked for looking good.
suppressPackageStartupMessages({ library(soilFlux) })
B   <- Sys.getenv("PTF_LDM_DIR", unset = file.path(path.expand("~"), "ptf-ldm-build-v2"))
## Amendment 4: the article reports the fits with S1 corrected (soilFlux 0.2.1),
## written to models_a4. The 0.2.0 fits in "models" are kept but not drawn.
if (!nzchar(Sys.getenv("PTF_MODELS"))) Sys.setenv(PTF_MODELS = "models_a4")
MOD <- file.path(B, Sys.getenv("PTF_MODELS"))
RE  <- normalizePath("../reanalysis")
e <- new.env(); sys.source(file.path(RE, "_common.R"), envir = e, chdir = TRUE)
stopifnot(identical(normalizePath(e$MOD), normalizePath(MOD)))

S  <- e$load_sets()
tt <- readRDS(file.path(MOD, "test_results.rds"))
te <- S$test[S$test$labsampnum %in% tt$common_labsampnum, ]
va <- S$validation; tr <- S$train; rm(S)
hz <- te[!duplicated(te$labsampnum), ]
hz$Depth_label <- hz$depth
ra <- readRDS(file.path(MOD, "rosetta_audit.rds"))
PF <- ra$pf_grid

FITS <- c(
  mono_nophys = "monotone_nophys_l4-1000_l5-1000_in_s2026",
  mono_g001   = "monotone_phys_l4-1000_l5-1000_in_g0.01_s2026",
  mono_g1     = "monotone_phys_l4-1000_l5-1000_in_s2026",
  mono_eq001  = "monotone_phys_l4-1000_l5-1000_eq_g0.01_s2026",
  mono_g0001  = "monotone_phys_l4-1000_l5-1000_in_g0.001_s2026",   # gamma*, amendment 3a
  mono_eq0001 = "monotone_phys_l4-1000_l5-1000_eq_g0.001_s2026",
  int_nophys  = "integral_nophys_l4-1000_l5-1000_in_s2026",
  int_g001    = "integral_phys_l4-1000_l5-1000_in_g0.01_s2026",
  int_g0001   = "integral_phys_l4-1000_l5-1000_in_g0.001_s2026",
  int_g1      = "integral_phys_l4-1000_l5-1000_in_s2026",
  sig_nophys  = "sigmoid_nophys_l4-1000_l5-1000_in_s2026",
  sig_g1      = "sigmoid_phys_l4-1000_l5-1000_in_s2026")

dense <- function(f) {
  d <- as.data.frame(predict_swrc_dense(f, newdata = hz, n_points = length(PF),
                                        id_cols = "labsampnum"))
  stopifnot(isTRUE(all.equal(sort(unique(d$pF)), PF, tolerance = 1e-6)))
  m <- matrix(d$theta, ncol = length(PF), byrow = TRUE)
  rownames(m) <- d$labsampnum[seq(1, nrow(d), by = length(PF))]
  m[as.character(hz$labsampnum), , drop = FALSE]
}
curves <- list(); slope <- NULL
for (k in names(FITS)) {
  f <- load_swrc_model(dir = MOD, name = FITS[[k]])
  curves[[k]] <- dense(f)
  message(sprintf("%-12s min %.3f  max %.3f", k, min(curves[[k]]), max(curves[[k]])))
}
## Rosetta 3, H3 (texture + bulk density), on the same grid
p <- ra$params$Rosetta3_H3[match(hz$labsampnum, ra$params$Rosetta3_H3$labsampnum), ]
stopifnot(!anyNA(p$theta_s))
vg <- function(h, tr_, ts_, la, ln) { a <- 10^la; n <- 10^ln; m <- 1 - 1/n
                                      tr_ + (ts_ - tr_) / (1 + (a * h)^n)^m }
curves$rosetta3 <- t(vapply(seq_len(nrow(p)), function(i)
  vg(10^PF, p$theta_r[i], p$theta_s[i], p$alpha[i], p$npar[i]), numeric(length(PF))))
rownames(curves$rosetta3) <- hz$labsampnum

## one Loam horizon with the full set of measured points, closest to the
## median curve of its class: chosen for being typical, by rule, as in v2
g    <- te[te$Texture == "Loam", ]
np   <- table(g$labsampnum); g <- g[g$labsampnum %in% names(np)[np == max(np)], ]
med  <- ave(g$theta_n, g$matric_head, FUN = stats::median)
pick <- names(which.min(tapply(abs(g$theta_n - med), g$labsampnum, mean)))
message("example horizon: ", pick)

saveRDS(list(
  pf = PF, curves = curves,
  horizons = hz[, c("labsampnum", "PEDON_ID", "Texture", "sand", "silt", "clay",
                    "soc", "bd_gcm3", "porosity")],
  obs_test = te[, c("labsampnum", "pF", "matric_head", "theta_n")],
  pick = pick,
  validation_table = readRDS(file.path(MOD, "validation_results_g.rds")),
  seed_summary     = readRDS(file.path(MOD, "seed_summary.rds")),
  test = tt[c("table", "boot_R2", "n_obs")],
  rosetta_audit = ra$audit,
  ablation_v2 = readRDS(file.path(MOD, "ablation_v2_summary.rds")),   # r03c, three seeds
  gradients   = readRDS(file.path(MOD, "gradient_norms.rds")),        # r07
  dry_groups  = readRDS(file.path(MOD, "dry_end_groups.rds")),        # r06b
  ncss_checks = readRDS(file.path(MOD, "ncss_checks.rds")),           # r08
  n_sets = c(train = length(unique(tr$PEDON_ID)), validation = length(unique(va$PEDON_ID)),
             test = length(unique(te$PEDON_ID)))),
  "cache.rds")
message("cache.rds written")
