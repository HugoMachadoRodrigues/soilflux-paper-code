## p03_lambda_sensitivity.R
##
## How much of the 2x2 result in p02 is a property of the ARCHITECTURE, and how
## much is a property of one arbitrary number?
##
## THE QUESTION. In p02, cell M4 (free output head + the four physics residuals)
## collapses to theta == 0 everywhere. The reason is visible in the residuals
## themselves: Norouzi et al. (2025) ask for theta(pF 6.2) >= 0 (S2) and
## theta(pF 7.6) <= 0 (S3), and theta == 0 satisfies BOTH exactly, at zero cost.
## With lambda4 = lambda5 = 1000 that is a global optimum of the penalty part of
## the loss, and the data term -- whose own scale is O(1e-2) in squared water
## content -- cannot outbid it. Two explanations fit that observation equally
## well, and they say very different things about the method:
##
##   (a) the soft constraints are only usable BECAUSE the monotone integral
##       makes them cheap to satisfy locally, so they cannot substitute for it;
##   (b) nothing is wrong with soft constraints on a free head -- the published
##       lambda is simply too large for one, and a smaller value works.
##
## Only a sweep separates them, so this script holds everything else fixed --
## same covariates, collocation counts, epochs, seed, analysis set -- and varies
## lambda4 = lambda5 over three orders of magnitude for both heads.
##
## WHAT IS REPORTED, and why it is not only R2. A free head can post a
## respectable test R2 while ignoring the physics completely, because the test
## set lives entirely inside pF 1.787-4.185 and the residuals are evaluated
## outside it. So each fit is also scored on whether it actually SATISFIES the
## constraints it was penalised for -- theta at pF 6.2 and at pF 7.6 -- and on
## whether it stays inside the physically available range.
##
## Output: models/lambda_sensitivity.{rds,csv}
## Depends on p01_build_ldm_dataset.R. Independent of p02; it refits from
## scratch and writes nothing p02 writes.

suppressPackageStartupMessages({
  library(soilFlux); library(tensorflow)
})

IN_DIR  <- Sys.getenv("PTF_LDM_DIR",
           unset = file.path(path.expand("~"), "ptf-ldm-build"))
OUT_DIR <- file.path(IN_DIR, "models")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

SEED     <- 2026L
X_INPUTS <- c("sand", "silt", "clay", "soc", "bd_gcm3")
EPOCHS   <- 80L
MONO_TOL <- 0.02
S_COLLOC <- 1500L                        # all four residual sets, as in M1/M4
LAMBDAS  <- c(1, 10, 100, 1000)          # lambda4 = lambda5
OBS_LO   <- 1.787; OBS_HI <- 4.185       # measured pF window

# ---------------------------------------------------------------------------
# 1. Data -- identical preparation to p02
# ---------------------------------------------------------------------------
long  <- readRDS(file.path(IN_DIR, "ldm_long.rds"))
split <- readRDS(file.path(IN_DIR, "ldm_split.rds"))
long$depth_label <- sprintf("%g-%g", long$hzn_top, long$hzn_bot)

dat <- prepare_swrc_data(
  long,
  x_cols = c(PEDON_ID = "pedon_key", sand = "sand", silt = "silt",
             clay = "clay", soc = "oc", bd = "bd",
             matric_head = "matric_head", water_content = "theta",
             depth = "depth_label"),
  depth_col = "depth_label", fix_bd = FALSE, fix_theta = FALSE)

dat$set        <- split$set[match(dat$PEDON_ID, split$pedon_key)]
dat$max_rise   <- long$max_rise
dat$labsampnum <- long$labsampnum
dat$porosity   <- long$porosity
stopifnot(!any(is.na(dat$set)))

d  <- dat[dat$max_rise <= MONO_TOL, , drop = FALSE]   # primary analysis set
tr <- d[d$set == "train", ]; te <- d[d$set == "test", ]
stopifnot(length(intersect(tr$PEDON_ID, te$PEDON_ID)) == 0L)
message(sprintf("primary set: %d train / %d test obs (%d / %d pedons)",
                nrow(tr), nrow(te),
                length(unique(tr$PEDON_ID)), length(unique(te$PEDON_ID))))

# ---------------------------------------------------------------------------
# 2. Scoring
# ---------------------------------------------------------------------------
score2 <- function(obs, pred, head_cm) {
  ok  <- is.finite(obs) & is.finite(pred)
  obs <- obs[ok]; pred <- pred[ok]; head_cm <- head_cm[ok]
  null_pred <- ave(obs, head_cm, FUN = mean)
  c(n         = length(obs),
    R2_pooled = 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2),
    R2_within = 1 - sum((obs - pred)^2) / sum((obs - null_pred)^2),
    RMSE      = sqrt(mean((pred - obs)^2)))
}

## Does the fitted function obey the constraints it was penalised for, and does
## it stay physically possible? Evaluated per test horizon over the full pF
## domain the model is asked to predict, not only the measured window.
diagnose <- function(fit, newdata, n_pf = 150L) {
  nd <- newdata[!duplicated(newdata$labsampnum), , drop = FALSE]
  ## predict_swrc_dense() groups by its id_cols; without the horizon label,
  ## horizons of the same pedon are silently collapsed into one curve.
  nd$Depth_label <- nd$depth
  cur <- predict_swrc_dense(fit, newdata = nd, n_points = n_pf)

  kc  <- setdiff(names(cur), c("pF", "matric_head", "theta"))
  key <- do.call(paste, c(lapply(kc, function(k) cur[[k]]), sep = "\r"))
  o   <- order(key, cur$pF); cur <- cur[o, ]; key <- key[o]

  th   <- split(cur$theta, key)
  pfs  <- split(cur$pF,    key)
  ndk  <- do.call(paste, c(lapply(kc, function(k) nd[[k]]), sep = "\r"))
  por  <- nd$porosity[match(names(th), ndk)]

  at <- function(i, target) {            # theta at the nearest grid pF
    j <- which.min(abs(pfs[[i]] - target)); th[[i]][j]
  }
  ii <- seq_along(th)
  th_62 <- vapply(ii, at, numeric(1), target = 6.2)
  th_76 <- vapply(ii, at, numeric(1), target = 7.6)
  ins   <- lapply(ii, function(i) pfs[[i]] >= OBS_LO & pfs[[i]] <= OBS_HI)

  c(n_curves = length(th),
    ## the constraints, as Norouzi et al. state them
    pct_S2_met  = 100 * mean(th_62 >= -1e-6),            # theta(6.2) >= 0
    pct_S3_met  = 100 * mean(th_76 <=  1e-6),            # theta(7.6) <= 0
    median_theta_62 = stats::median(th_62),
    median_theta_76 = stats::median(th_76),
    ## physical possibility
    pct_negative_in_window = 100 * mean(vapply(ii, function(i)
      min(th[[i]][ ins[[i]]]) < -1e-3, TRUE)),
    pct_over_porosity = 100 * mean(vapply(ii, function(i)
      max(th[[i]]) > por[i] * 1.05, TRUE), na.rm = TRUE),
    pct_flat_degenerate = 100 * mean(vapply(th, function(t)
      diff(range(t)) < 1e-4, TRUE)),
    min_theta = min(vapply(th, min, 1)),
    max_theta = max(vapply(th, max, 1)),
    median_total_drop = stats::median(vapply(th, function(t)
      t[1] - t[length(t)], 1)))
}

# ---------------------------------------------------------------------------
# 3. The sweep
# ---------------------------------------------------------------------------
res <- NULL
for (lam in LAMBDAS) {
  L <- norouzi_lambdas("norouzi")
  L$lambda4 <- lam; L$lambda5 <- lam
  for (mono in c(TRUE, FALSE)) {
    message(sprintf("\n=== lambda4 = lambda5 = %g | head = %s ===",
                    lam, if (mono) "monotone integral" else "free"))
    set.seed(SEED); tensorflow::set_random_seed(SEED)
    f <- fit_swrc(train_df = tr, x_inputs = X_INPUTS, val_df = te,
                  monotone = mono, lambdas = L,
                  S1 = S_COLLOC, S2 = S_COLLOC, S3 = S_COLLOC, S4 = S_COLLOC,
                  epochs = EPOCHS, batch_size = 256L, seed = SEED, verbose = 0L)

    p <- as.numeric(predict_swrc(f, te))
    row <- as.data.frame(c(
      list(lambda45 = lam, head = if (mono) "monotone" else "free"),
      as.list(score2(te$theta_n, p, te$matric_head)),
      as.list(diagnose(f, te))), stringsAsFactors = FALSE)
    res <- rbind(res, row)

    message(sprintf(
      "  R2_pooled %7.4f | R2_within %7.4f || S2 met %5.1f%% | S3 met %5.1f%% | over porosity %5.1f%% | flat %5.1f%% | theta %.3f..%.3f",
      row$R2_pooled, row$R2_within, row$pct_S2_met, row$pct_S3_met,
      row$pct_over_porosity, row$pct_flat_degenerate,
      row$min_theta, row$max_theta))
  }
}

# ---------------------------------------------------------------------------
# 4. Save
# ---------------------------------------------------------------------------
saveRDS(list(table = res, lambdas = LAMBDAS, S = S_COLLOC, epochs = EPOCHS,
             seed = SEED, mono_tol = MONO_TOL, x_inputs = X_INPUTS,
             n_train_obs = nrow(tr), n_test_obs = nrow(te),
             n_train_pedons = length(unique(tr$PEDON_ID)),
             n_test_pedons  = length(unique(te$PEDON_ID))),
        file.path(OUT_DIR, "lambda_sensitivity.rds"))

num <- vapply(res, is.numeric, TRUE)
out <- res; out[num] <- lapply(out[num], function(x) round(x, 4))
utils::write.csv(out, file.path(OUT_DIR, "lambda_sensitivity.csv"),
                 row.names = FALSE)

message("\n")
print(out[, c("lambda45", "head", "R2_pooled", "R2_within", "pct_S2_met",
              "pct_S3_met", "pct_over_porosity", "pct_flat_degenerate",
              "min_theta", "max_theta")])
message("\nwrote ", file.path(OUT_DIR, "lambda_sensitivity.csv"))
