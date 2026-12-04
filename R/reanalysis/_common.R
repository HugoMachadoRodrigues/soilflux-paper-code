## Shared by every reanalysis script: data loading, scoring and the physical
## audit. One definition of each metric, so no two tables can disagree.
suppressPackageStartupMessages({ library(soilFlux); library(tensorflow) })
stopifnot(packageVersion("soilFlux") >= "0.2.1")   # s1_dropout exists from 0.2.1

B   <- Sys.getenv("PTF_LDM_DIR",
                  unset = file.path(path.expand("~"), "ptf-ldm-build-v2"))
## Amendment 4: the fits with S1 corrected live in their own tree, so the
## 0.2.0 results ("models") stay as they were. PTF_MODELS=models_a4 selects it.
MOD <- file.path(B, Sys.getenv("PTF_MODELS", "models")); dir.create(MOD, showWarnings = FALSE)
## S1 with a dropout mask per knot (TRUE, soilFlux 0.2.0 and every fit in
## "models") or one curve per soil (FALSE, 0.2.1, amendment 4)
S1_DROPOUT <- basename(MOD) == "models"

X_INPUTS <- c("sand", "silt", "clay", "soc", "bd_gcm3")   # Norouzi et al. (2025)
MONO_TOL <- 0.02
EPOCHS   <- 300L  # amendment 2 (was 80)
S_COLLOC <- 1500L
PF0_POS  <- 6.2; PF1_NEG <- 7.6

## The validation table, rebuilt from the one-file-per-fit results every time
## it is needed, so no script depends on when another one last wrote it.
val_table <- function() {
  rf <- list.files(file.path(MOD, "results_g"), "\\.rds$", full.names = TRUE)
  v  <- do.call(rbind, lapply(rf, readRDS))
  stopifnot(!anyDuplicated(v$id))
  v
}

load_sets <- function() {
  long  <- readRDS(file.path(B, "ldm_long.rds"))
  split <- readRDS(file.path(B, "ldm_split.rds"))
  long$depth_label <- sprintf("%g-%g", long$hzn_top, long$hzn_bot)
  dat <- suppressMessages(prepare_swrc_data(long,
    x_cols = c(PEDON_ID = "pedon_key", sand = "sand", silt = "silt",
               clay = "clay", soc = "oc", bd = "bd",
               matric_head = "matric_head", water_content = "theta",
               depth = "depth_label"),
    depth_col = "depth_label", fix_bd = FALSE, fix_theta = FALSE))
  dat$set        <- split$set[match(dat$PEDON_ID, split$pedon_key)]
  dat$max_rise   <- long$max_rise
  dat$labsampnum <- long$labsampnum
  dat$porosity   <- long$porosity
  stopifnot(!any(is.na(dat$set)))
  prim <- dat[dat$max_rise <= MONO_TOL, , drop = FALSE]
  s <- lapply(c(train = "train", validation = "validation", test = "test"),
              function(k) prim[prim$set == k, , drop = FALSE])
  ## pedon disjointness, checked rather than assumed
  ids <- lapply(s, function(z) unique(z$PEDON_ID))
  stopifnot(!length(intersect(ids$train, ids$validation)),
            !length(intersect(ids$train, ids$test)),
            !length(intersect(ids$validation, ids$test)))
  s
}

## Suction means estimated on TRAINING data: the within-suction reference is a
## genuine predictor, not one that has seen the data it is scored on.
train_means <- function(tr) tapply(tr$theta_n, tr$matric_head, mean)

score <- function(obs, pred, head_cm, tmeans) {
  ok  <- is.finite(obs) & is.finite(pred)
  obs <- obs[ok]; pred <- pred[ok]; head_cm <- head_cm[ok]
  ref <- as.numeric(tmeans[as.character(head_cm)])
  c(n         = length(obs),
    R2_pooled = 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2),
    R2_within = 1 - sum((obs - pred)^2) / sum((obs - ref)^2),
    RMSE      = sqrt(mean((pred - obs)^2)),
    MAE       = mean(abs(pred - obs)),
    Bias      = mean(pred - obs))
}

## Physical audit over the whole domain, one curve per horizon. Reports the
## share of CURVES with any violation, the share of evaluated POINTS that
## violate, and the largest MAGNITUDE -- a rate alone hides whether a
## violation is 0.001 or 0.3. S2 and S3 are evaluated exactly at pF 6.2 and
## 7.6, not at the nearest grid point.
## Does the fit still tell soils apart? Spread of predictions divided by spread
## of observations, on the same records (pF 2.5). Near 0 = one curve for all.
spread_ratio <- function(fit, d, pf0 = 2.5) {
  d <- d[abs(log10(d$matric_head) - pf0) < 0.05, , drop = FALSE]
  stopifnot(nrow(d) > 30L)
  p <- as.numeric(predict_swrc(fit, d))
  c(sd_pred = sd(p), sd_obs = sd(d$theta_n), spread_ratio = sd(p) / sd(d$theta_n))
}

audit <- function(fit, nd, n_pf = 200L) {
  nd <- nd[!duplicated(nd$labsampnum), , drop = FALSE]
  nd$Depth_label <- nd$depth
  pfg <- seq(fit$pf_left, fit$pf_right, length.out = n_pf)
  th  <- vapply(pfg, function(p) as.numeric(predict_swrc(fit, nd, pf = rep(p, nrow(nd)))),
                numeric(nrow(nd)))
  th  <- matrix(th, nrow = nrow(nd))                 # rows: curves, cols: pF
  por <- nd$porosity
  neg <- th < -1e-3; ovr <- th > por * 1.05
  rise <- apply(th, 1, function(t) max(c(0, diff(t))))
  t62 <- as.numeric(predict_swrc(fit, nd, pf = rep(PF0_POS, nrow(nd))))
  t76 <- as.numeric(predict_swrc(fit, nd, pf = rep(PF1_NEG, nrow(nd))))
  c(n_curves            = nrow(nd),
    curves_negative     = 100 * mean(rowSums(neg) > 0),
    points_negative     = 100 * mean(neg),
    max_negative        = max(0, -min(th)),
    curves_over_por     = 100 * mean(rowSums(ovr) > 0),
    points_over_por     = 100 * mean(ovr),
    max_over_por        = max(0, max(th - por)),
    curves_non_monotone = 100 * mean(rise > 1e-4),
    max_rise            = max(rise),
    curves_flat         = 100 * mean(apply(th, 1, function(t) diff(range(t)) < 1e-4)),
    S2_met              = 100 * mean(t62 >= 0),
    S3_met              = 100 * mean(t76 <= 0),
    mean_abs_theta76    = mean(abs(t76)))
}
