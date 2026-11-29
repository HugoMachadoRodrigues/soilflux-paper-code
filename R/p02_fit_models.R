## p02_fit_models.R
##
## Fits the model comparison of the study on the NCSS Lab Data Mart retention
## subset built by p01_build_ldm_dataset.R.
##
## WHAT THIS EXPERIMENT ISOLATES. The covariate set is held FIXED at the one
## Norouzi et al. (2025) used -- sand, silt, clay, organic carbon, bulk density,
## plus pF -- so nothing here varies the inputs. What varies is how the physics
## enters the model, and it can enter in two independent ways:
##
##   HARD, through the architecture: theta(pF) = theta_s - int_0^pF softplus(s)
##     makes d theta / d pF <= 0 true for every parameter value, so the
##     constraint cannot be violated, even off the training distribution.
##   SOFT, through the loss: the four residual terms of Norouzi et al. penalise
##     dry-end curvature, negative water content and the wet-end plateau at
##     sampled collocation points, so the constraint holds where it was sampled.
##
## Those two are orthogonal, so the design is a 2x2 rather than a ladder:
##
##                      | no physics residuals | with physics residuals
##   monotone integral  |        M2            |        M1  (the proposal)
##   free output head   |        M3            |        M4
##
## M1 - M2 is the contribution of the soft constraints.
## M2 - M3 is the contribution of the hard constraint.
## M4 asks the question the 2x2 exists for: can the loss terms SUBSTITUTE for
## the architecture? If M4 approaches M1 in accuracy but still produces
## non-monotone curves, the answer is no, and the architecture is doing
## something the penalties cannot.
##
## All four come from soilFlux::fit_swrc(), differing only in `monotone` and in
## the collocation counts, so the backbone, knot grid, scaler, optimiser, seed
## and early stopping are identical by construction. Nothing is hand-built here.
##
## R3 / R2 are Rosetta, the field's reference PTF, through soilDB::ROSETTA().
## CAVEAT, and it belongs in the manuscript: Rosetta was trained partly on NCSS
## characterization data, so some test pedons here may also sit in its training
## set. That biases the comparison IN ROSETTA'S FAVOUR, making it a
## conservative benchmark rather than a flattering one -- but it must be stated.

suppressPackageStartupMessages({
  library(soilFlux); library(soilDB); library(tensorflow)
})

IN_DIR  <- Sys.getenv("PTF_LDM_DIR",
           unset = file.path(path.expand("~"), "ptf-ldm-build"))
OUT_DIR <- file.path(IN_DIR, "models")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

SEED     <- 2026L
X_INPUTS <- c("sand", "silt", "clay", "soc", "bd_gcm3")   # Norouzi et al. (2025)
EPOCHS   <- 80L
MONO_TOL <- 0.02   # horizons whose measured curve rises by more than this are
                   # excluded from the PRIMARY fit; the sensitivity run at the
                   # end repeats everything without this restriction

# ---------------------------------------------------------------------------
# 1. Data
# ---------------------------------------------------------------------------
long  <- readRDS(file.path(IN_DIR, "ldm_long.rds"))
split <- readRDS(file.path(IN_DIR, "ldm_split.rds"))

message(sprintf("loaded %d observations, %d pedons",
                nrow(long), length(unique(long$pedon_key))))

## Map onto the soilFlux column contract. The retention curve here belongs to a
## HORIZON, not to a standard depth interval, so the depth label is the
## horizon's own boundaries and Depth_num becomes its midpoint.
long$depth_label <- sprintf("%g-%g", long$hzn_top, long$hzn_bot)

dat <- prepare_swrc_data(
  long,
  x_cols = c(PEDON_ID = "pedon_key", sand = "sand", silt = "silt",
             clay = "clay", soc = "oc", bd = "bd",
             matric_head = "matric_head", water_content = "theta",
             depth = "depth_label"),
  depth_col = "depth_label",
  fix_bd    = FALSE,    # already g/cm3 from the LDM
  fix_theta = FALSE)    # already volumetric, 0-1, from p01

dat$set        <- split$set[match(dat$PEDON_ID, split$pedon_key)]
dat$max_rise   <- long$max_rise
dat$labsampnum <- long$labsampnum
dat$porosity   <- long$porosity   # ceiling used by plausibility(), below
stopifnot(!any(is.na(dat$set)))

# ---------------------------------------------------------------------------
# 2. Metrics -- pooled AND within-suction
# ---------------------------------------------------------------------------
## A pooled R2 over a continuous PTF rewards reproducing the curve's shape,
## which is nearly the same for every soil, as much as it rewards telling soils
## apart at a given suction. The second is what a PTF is for. Report both.
score <- function(obs, pred, head_cm, label) {
  ok  <- is.finite(obs) & is.finite(pred)
  obs <- obs[ok]; pred <- pred[ok]; head_cm <- head_cm[ok]
  null_pred <- ave(obs, head_cm, FUN = mean)
  data.frame(
    model     = label,
    n         = length(obs),
    R2_pooled = 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2),
    R2_within = 1 - sum((obs - pred)^2) / sum((obs - null_pred)^2),
    RMSE      = sqrt(mean((pred - obs)^2)),
    MAE       = mean(abs(pred - obs)),
    Bias      = mean(pred - obs),
    stringsAsFactors = FALSE)
}

## PHYSICAL PLAUSIBILITY of the fitted function, over the whole prediction
## domain rather than only where there are measurements.
##
## Monotonicity alone turned out to be useless as a diagnostic: every cell of
## the 2x2 scores 0% non-monotone, including a degenerate model that collapsed
## to theta == 0 everywhere, because a constant function is non-increasing.
## What actually separates the models is whether the curve stays inside the
## physically available range, and that is checked here:
##
##   theta < 0                 no such thing as negative water content
##   theta > porosity          more water than there is pore space
##   flat                      degenerate; satisfies every constraint vacuously
##
## It is also reported separately INSIDE and OUTSIDE the measured window, which
## spans only pF 1.787-4.185 out of the pF -2 to 7.6 the model is asked to
## predict. Test-set R2 can only see the inside; roughly three quarters of the
## predicted domain is invisible to it.
OBS_LO <- 1.787; OBS_HI <- 4.185

plausibility <- function(fit, newdata, n_pf = 150L) {
  nd <- newdata[!duplicated(newdata$labsampnum), , drop = FALSE]
  ## predict_swrc_dense() groups curves by its id_cols, so the horizon label
  ## must be present under the name it expects or horizons of the same pedon
  ## are silently collapsed into one curve.
  nd$Depth_label <- nd$depth
  cur <- predict_swrc_dense(fit, newdata = nd, n_points = n_pf)

  kc  <- setdiff(names(cur), c("pF", "matric_head", "theta"))
  stopifnot(length(kc) > 0L)
  key <- do.call(paste, c(lapply(kc, function(k) cur[[k]]), sep = "\r"))
  o   <- order(key, cur$pF); cur <- cur[o, ]; key <- key[o]

  th  <- split(cur$theta, key)
  ins <- split(cur$pF >= OBS_LO & cur$pF <= OBS_HI, key)
  ## Each curve's own porosity ceiling, matched by the same key.
  ndkey <- do.call(paste, c(lapply(kc, function(k) nd[[k]]), sep = "\r"))
  por   <- nd$porosity[match(names(th), ndkey)]

  neg_in  <- vapply(seq_along(th), function(i) min(th[[i]][ ins[[i]]]) < -1e-3, TRUE)
  neg_out <- vapply(seq_along(th), function(i) min(th[[i]][!ins[[i]]]) < -1e-3, TRUE)
  over    <- vapply(seq_along(th), function(i)
                      max(th[[i]]) > por[i] * 1.05, TRUE)
  flat    <- vapply(th, function(t) diff(range(t)) < 1e-4, TRUE)
  rise    <- vapply(th, function(t) max(c(0, diff(t))), numeric(1))

  c(n_curves      = length(th),
    pct_negative_in_window  = 100 * mean(neg_in,  na.rm = TRUE),
    pct_negative_extrap     = 100 * mean(neg_out, na.rm = TRUE),
    pct_over_porosity       = 100 * mean(over,    na.rm = TRUE),
    pct_flat_degenerate     = 100 * mean(flat),
    pct_non_monotone        = 100 * mean(rise > 1e-4),
    min_theta               = min(vapply(th, min, 1)),
    median_total_drop       = median(vapply(th, function(t) t[1] - t[length(t)], 1)))
}

# ---------------------------------------------------------------------------
# 3. The 2x2, plus Rosetta
# ---------------------------------------------------------------------------
fit_cell <- function(label, monotone, S, tr, te) {
  message("\n=== ", label, " ===")
  set.seed(SEED); tensorflow::set_random_seed(SEED)
  fit_swrc(train_df = tr, x_inputs = X_INPUTS, val_df = te,
           monotone = monotone,
           S1 = S, S2 = S, S3 = S, S4 = S,
           epochs = EPOCHS, batch_size = 256L, seed = SEED, verbose = 0L)
}

CELLS <- list(
  list(key = "M1", label = "M1 monotone + physics",    monotone = TRUE,  S = 1500L),
  list(key = "M2", label = "M2 monotone, no physics",  monotone = TRUE,  S = 0L),
  list(key = "M3", label = "M3 free, no physics",      monotone = FALSE, S = 0L),
  list(key = "M4", label = "M4 free + physics",        monotone = FALSE, S = 1500L))

vg_theta <- function(h, tr_, ts_, alpha_log10, n_log10) {
  a <- 10^alpha_log10; n <- 10^n_log10; m <- 1 - 1/n
  tr_ + (ts_ - tr_) / (1 + (a * h)^n)^m
}

rosetta_cells <- function(te) {
  curves <- te[!duplicated(te$labsampnum),
               c("labsampnum", "sand", "silt", "clay", "bd_gcm3")]
  one <- function(vars, label) {
    r <- try(soilDB::ROSETTA(as.data.frame(curves[, c("labsampnum", vars)]),
                             vars = vars), silent = TRUE)
    if (inherits(r, "try-error")) { message("  ", label, ": service error"); return(NULL) }
    r$labsampnum <- curves$labsampnum
    j <- merge(te[, c("labsampnum", "matric_head", "theta_n")], r, by = "labsampnum")
    j$pred <- vg_theta(j$matric_head, j$theta_r, j$theta_s, j$alpha, j$npar)
    score(j$theta_n, j$pred, j$matric_head, label)
  }
  rbind(one(c("sand", "silt", "clay", "bd_gcm3"), "R3 Rosetta (texture + BD)"),
        one(c("sand", "silt", "clay"),            "R2 Rosetta (texture)"))
}

## One full pass over a given analysis set. Called twice: once on the primary
## set and once on everything, so the manuscript can report both.
run_pass <- function(tag, keep) {
  message("\n################ pass: ", tag, " ################")
  d  <- dat[keep, , drop = FALSE]
  tr <- d[d$set == "train", ]; te <- d[d$set == "test", ]
  stopifnot(length(intersect(tr$PEDON_ID, te$PEDON_ID)) == 0L)
  message(sprintf("%s: %d train / %d test obs (%d / %d pedons)", tag,
                  nrow(tr), nrow(te),
                  length(unique(tr$PEDON_ID)), length(unique(te$PEDON_ID))))

  fits <- preds <- mono <- list()
  res  <- NULL
  for (cl in CELLS) {
    f <- fit_cell(cl$label, cl$monotone, cl$S, tr, te)
    p <- as.numeric(predict_swrc(f, te))
    m <- plausibility(f, te)
    fits[[cl$key]]  <- f
    preds[[cl$key]] <- p
    mono[[cl$key]]  <- m
    row <- score(te$theta_n, p, te$matric_head, cl$label)
    for (nm in setdiff(names(m), "n_curves")) row[[nm]] <- m[[nm]]
    res <- rbind(res, row)
    message(sprintf(
      "  R2_pooled %.4f | R2_within %.4f || over porosity %.1f%% | negative (extrap) %.1f%% | flat %.1f%%",
      row$R2_pooled, row$R2_within, row$pct_over_porosity,
      row$pct_negative_extrap, row$pct_flat_degenerate))
  }

  ros <- rosetta_cells(te)
  if (!is.null(ros)) {
    ## A van Genuchten curve is monotone and bounded by theta_s by construction,
    ## so these diagnostics do not apply to it.
    for (nm in c("pct_negative_in_window", "pct_negative_extrap",
                 "pct_over_porosity", "pct_flat_degenerate",
                 "pct_non_monotone", "min_theta", "median_total_drop"))
      ros[[nm]] <- NA_real_
    res <- rbind(res, ros)
  }

  list(tag = tag, metrics = res, fits = fits, preds = preds, plaus = mono,
       test = te, n_train_obs = nrow(tr), n_test_obs = nrow(te),
       n_train_pedons = length(unique(tr$PEDON_ID)),
       n_test_pedons  = length(unique(te$PEDON_ID)))
}

# ---------------------------------------------------------------------------
# 4. Primary pass, then the sensitivity pass
# ---------------------------------------------------------------------------
## PRIMARY: curves a monotone architecture can in principle fit. SENSITIVITY:
## every curve, reversals included. Excluding reversals flatters a monotone
## model, so reporting only the primary pass would be a selection effect in
## favour of the proposal. Both go in the manuscript.
primary <- run_pass("primary (max_rise <= 0.02)", dat$max_rise <= MONO_TOL)
allcurv <- run_pass("sensitivity (all curves)",   rep(TRUE, nrow(dat)))

# ---------------------------------------------------------------------------
# 5. Save / load round-trip, so the published artefact is the fitted model
# ---------------------------------------------------------------------------
## Also a regression test on the package: a free-head fit must survive a
## save/load cycle, which it only does if the metadata carries `monotone`.
for (k in names(primary$fits)) {
  save_swrc_model(primary$fits[[k]], dir = OUT_DIR, name = paste0("ldm_", k))
  back <- load_swrc_model(dir = OUT_DIR, name = paste0("ldm_", k))
  d1 <- as.numeric(predict_swrc(primary$fits[[k]], primary$test))
  d2 <- as.numeric(predict_swrc(back, primary$test))
  stopifnot(max(abs(d1 - d2)) < 1e-5)
  message(sprintf("  %s: save/load round-trip exact (max |diff| %.2e)",
                  k, max(abs(d1 - d2))))
}

# ---------------------------------------------------------------------------
# 6. Report
# ---------------------------------------------------------------------------
fmt <- function(r) { num <- vapply(r, is.numeric, TRUE)
                     r[num] <- lapply(r[num], round, 4); r }
cat("\n==== PRIMARY ====\n");     print(fmt(primary$metrics), row.names = FALSE)
cat("\n==== SENSITIVITY ====\n"); print(fmt(allcurv$metrics), row.names = FALSE)

saveRDS(list(primary = primary[setdiff(names(primary), "fits")],
             sensitivity = allcurv[setdiff(names(allcurv), "fits")],
             x_inputs = X_INPUTS, seed = SEED, mono_tol = MONO_TOL),
        file.path(OUT_DIR, "model_comparison.rds"))
utils::write.csv(fmt(primary$metrics),
                 file.path(OUT_DIR, "metrics_primary.csv"), row.names = FALSE)
utils::write.csv(fmt(allcurv$metrics),
                 file.path(OUT_DIR, "metrics_sensitivity.csv"), row.names = FALSE)
message("\nwrote ", OUT_DIR)
