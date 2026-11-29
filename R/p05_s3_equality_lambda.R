## p05_s3_equality_lambda.R
##
## Is the equality form of S3 unusable, or only unusable at the published
## weight?
##
## WHAT p04 FOUND. With the monotone head and lambda4 = lambda5 = 1000, stating
## S3 as an equality (penalising mean|theta(7.6)| instead of mean
## relu(theta(7.6))) did two things at once:
##
##   it fixed what it was meant to fix -- S2 satisfaction 90.7% -> 100%,
##   negative water content inside the measured window 0.4% -> 0%, and the dry
##   end pinned 18x closer to zero (mean|theta(7.6)| 0.0467 -> 0.0026);
##
##   and it wrecked the fit -- R2_pooled 0.7647 -> 0.1302, and 28.6% of curves
##   above porosity instead of 5.2%.
##
## WHY THAT IS NOT YET A VERDICT ON THE FORM. Two mechanisms are confounded at
## lambda5 = 1000, and they have different implications:
##
##   (a) THE FORM is too strong for this architecture. Under the monotone
##       integral, theta(pF) = theta_s - int_{-2}^{pF} softplus(s(t)) dt, so
##       theta(7.6) = 0 forces the integral of the slope over the whole domain
##       to equal theta_s exactly. theta_s is itself a network output, so the
##       equality is not a local condition on the dry end at all: it is a global
##       budget tying the saturated water content to the entire curve shape. If
##       this is the binding mechanism, no lambda5 rescues it.
##
##   (b) THE WEIGHT is too large for a penalty that never switches off. relu()
##       has zero gradient once theta(7.6) <= 0: the inequality is satisfied and
##       then silent. |theta| has gradient of constant magnitude everywhere
##       except the origin, so at lambda5 = 1000 the dry end keeps pulling on
##       the shared trunk at full strength for all 80 epochs, and the data term
##       (O(1e-2) in squared water content) cannot hold the measured window
##       against it. If this is the binding mechanism, a smaller lambda5 gives
##       the pinned dry end AND the fit.
##
## Only a sweep separates them, and the separation matters for what the paper
## can claim. Under (a) the honest statement is that the published inequality is
## the operational choice despite its conflict with S2. Under (b) the conflict
## has a fix, and the fix is a reweighting the published configuration does not
## use.
##
## DESIGN. Everything is held at p04's values except lambda5. In particular
## lambda4 stays at the published 1000, so the S2 term is untouched and any
## change in S2 satisfaction is attributable to S3 alone -- this is deliberately
## NOT p03, which moved lambda4 and lambda5 together and so could not isolate
## the dry-end term.
##
##   head      : monotone integral (the free head is degenerate under either
##               form at lambda = 1000, p04 cells E3/E4, so it is not swept)
##   s3_form   : equality throughout (the inequality is already swept in p03)
##   lambda5   : 1, 10, 100       (1000 is p04 cell E2, reused as reference)
##   lambda4   : 1000, published, fixed
##
## PREDICTION, stated before the run. If (b) is the mechanism, R2_pooled rises
## towards E1's 0.7647 as lambda5 falls, while mean|theta(7.6)| stays far below
## E1's 0.0467 and S2 satisfaction stays above E1's 90.7% -- i.e. some cell
## dominates E1 on all three. If (a) is the mechanism, the cells trade off: the
## fit only recovers as the dry end drifts back towards the unpinned behaviour,
## and no cell dominates E1.
##
## Output: models/s3_equality_lambda.{rds,csv}
## Depends on p01_build_ldm_dataset.R, and on models/s3_equality.csv (p04) for
## the two reference rows. Writes nothing p02, p03 or p04 writes.
##
## NOTE. score2() and diagnose() are identical to p04's, so the tables are
## directly comparable. They are repeated rather than sourced to keep each
## analysis script runnable on its own.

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
S_COLLOC <- 1500L
OBS_LO   <- 1.787; OBS_HI <- 4.185
L5_GRID  <- c(1, 10, 100)                # lambda5 only; lambda4 stays at 1000

# ---------------------------------------------------------------------------
# 1. Data -- identical preparation to p02, p03 and p04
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

d  <- dat[dat$max_rise <= MONO_TOL, , drop = FALSE]
tr <- d[d$set == "train", ]; te <- d[d$set == "test", ]
stopifnot(length(intersect(tr$PEDON_ID, te$PEDON_ID)) == 0L)
message(sprintf("primary set: %d train / %d test obs (%d / %d pedons)",
                nrow(tr), nrow(te),
                length(unique(tr$PEDON_ID)), length(unique(te$PEDON_ID))))

# ---------------------------------------------------------------------------
# 2. Scoring -- identical to p04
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

diagnose <- function(fit, newdata, n_pf = 150L) {
  nd <- newdata[!duplicated(newdata$labsampnum), , drop = FALSE]
  nd$Depth_label <- nd$depth
  cur <- predict_swrc_dense(fit, newdata = nd, n_points = n_pf)

  kc  <- setdiff(names(cur), c("pF", "matric_head", "theta"))
  key <- do.call(paste, c(lapply(kc, function(k) cur[[k]]), sep = "\r"))
  o   <- order(key, cur$pF); cur <- cur[o, ]; key <- key[o]

  th   <- split(cur$theta, key)
  pfs  <- split(cur$pF,    key)
  ndk  <- do.call(paste, c(lapply(kc, function(k) nd[[k]]), sep = "\r"))
  por  <- nd$porosity[match(names(th), ndk)]

  at <- function(i, target) {
    j <- which.min(abs(pfs[[i]] - target)); th[[i]][j]
  }
  ii <- seq_along(th)
  th_62 <- vapply(ii, at, numeric(1), target = 6.2)
  th_76 <- vapply(ii, at, numeric(1), target = 7.6)
  ins   <- lapply(ii, function(i) pfs[[i]] >= OBS_LO & pfs[[i]] <= OBS_HI)

  c(n_curves = length(th),
    pct_S2_met  = 100 * mean(th_62 >= -1e-6),
    pct_S3_met  = 100 * mean(th_76 <=  1e-6),
    median_theta_62   = stats::median(th_62),
    median_theta_76   = stats::median(th_76),
    mean_abs_theta_76 = mean(abs(th_76)),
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
# 3. The sweep, checkpointed per cell
# ---------------------------------------------------------------------------
PART <- file.path(OUT_DIR, "s3_equality_lambda_partial.rds")
res  <- if (file.exists(PART)) readRDS(PART) else NULL
if (!is.null(res))
  message(sprintf("resuming: lambda5 = %s already done",
                  paste(res$lambda5, collapse = ", ")))

for (lam in L5_GRID) {
  key <- sprintf("Q%g", lam)
  if (!is.null(res) && lam %in% res$lambda5) {
    message("\n=== lambda5 = ", lam, " -- from checkpoint, skipped ===")
    next
  }
  message(sprintf("\n=== monotone, S3 equality, lambda5 = %g (lambda4 = 1000) ===",
                  lam))
  L <- norouzi_lambdas("norouzi")
  L$lambda5 <- lam                       # lambda4 deliberately untouched

  set.seed(SEED); tensorflow::set_random_seed(SEED)
  f <- fit_swrc(train_df = tr, x_inputs = X_INPUTS, val_df = te,
                monotone = TRUE, s3_form = "equality", lambdas = L,
                S1 = S_COLLOC, S2 = S_COLLOC, S3 = S_COLLOC, S4 = S_COLLOC,
                epochs = EPOCHS, batch_size = 256L, seed = SEED, verbose = 0L)
  stopifnot(identical(f$s3_form, "equality"))     # the option took effect
  stopifnot(isTRUE(all.equal(f$lambdas$lambda5, lam)),
            isTRUE(all.equal(f$lambdas$lambda4, 1000)))

  p   <- as.numeric(predict_swrc(f, te))
  row <- as.data.frame(c(
    list(cell = key, head = "monotone", s3_form = "equality",
         lambda4 = 1000, lambda5 = lam),
    as.list(score2(te$theta_n, p, te$matric_head)),
    as.list(diagnose(f, te))), stringsAsFactors = FALSE)
  res <- rbind(res, row)
  saveRDS(res, PART)                     # checkpoint before the next fit
  save_swrc_model(f, dir = OUT_DIR, name = paste0("ldm_", key))

  message(sprintf(
    "  R2_pooled %7.4f | R2_within %7.4f || S2 met %5.1f%% | S3 met %5.1f%% | mean|theta(7.6)| %.4f | theta<0 in window %4.1f%% | over porosity %5.1f%% | flat %5.1f%%",
    row$R2_pooled, row$R2_within, row$pct_S2_met, row$pct_S3_met,
    row$mean_abs_theta_76, row$pct_negative_in_window,
    row$pct_over_porosity, row$pct_flat_degenerate))
}

res <- res[order(res$lambda5), ]

# ---------------------------------------------------------------------------
# 4. The prediction, checked against the two p04 reference cells
# ---------------------------------------------------------------------------
## E1 = monotone + published inequality at lambda5 = 1000 (the incumbent).
## E2 = monotone + equality at lambda5 = 1000 (what p04 showed fails).
ref  <- utils::read.csv(file.path(OUT_DIR, "s3_equality.csv"),
                        stringsAsFactors = FALSE)
E1   <- ref[ref$cell == "E1", ]
E2   <- ref[ref$cell == "E2", ]

## "Dominates E1" is the whole question: better fit AND a dry end still pinned
## AND S2 no worse. Judged with a small tolerance on R2 so that a statistically
## indistinguishable fit still counts as recovered.
dom <- with(res, R2_pooled >= E1$R2_pooled - 0.02 &
                 mean_abs_theta_76 <  E1$mean_abs_theta_76 &
                 pct_S2_met       >= E1$pct_S2_met)

message("\n--- mechanism ---")
message(sprintf("reference E1 (inequality, l5=1000): R2 %.4f | S2 %.1f%% | mean|theta(7.6)| %.4f | over porosity %.1f%%",
                E1$R2_pooled, E1$pct_S2_met, E1$mean_abs_theta_76,
                E1$pct_over_porosity))
message(sprintf("reference E2 (equality,   l5=1000): R2 %.4f | S2 %.1f%% | mean|theta(7.6)| %.4f | over porosity %.1f%%",
                E2$R2_pooled, E2$pct_S2_met, E2$mean_abs_theta_76,
                E2$pct_over_porosity))
for (i in seq_len(nrow(res)))
  message(sprintf("          equality,   l5=%6g : R2 %.4f | S2 %.1f%% | mean|theta(7.6)| %.4f | over porosity %.1f%%  [%s]",
                  res$lambda5[i], res$R2_pooled[i], res$pct_S2_met[i],
                  res$mean_abs_theta_76[i], res$pct_over_porosity[i],
                  if (dom[i]) "DOMINATES E1" else "does not dominate E1"))

message(sprintf(
  "\nverdict: %s",
  if (any(dom))
    sprintf("mechanism (b) -- the WEIGHT, not the form. lambda5 = %g gives the pinned dry end and the fit; the published configuration leaves this on the table.",
            res$lambda5[which(dom)[1]])
  else
    "mechanism (a) -- the FORM. No lambda5 recovers the fit while keeping the dry end pinned, consistent with theta(7.6) = 0 acting as a global budget on theta_s under the monotone integral. The published inequality stands as the operational choice, with its S2 conflict reported rather than fixed."))

# ---------------------------------------------------------------------------
# 5. Save
# ---------------------------------------------------------------------------
saveRDS(list(table = res, reference = ref[ref$cell %in% c("E1", "E2"), ],
             l5_grid = L5_GRID, lambda4 = 1000,
             S = S_COLLOC, epochs = EPOCHS, seed = SEED,
             mono_tol = MONO_TOL, x_inputs = X_INPUTS,
             dominates_E1 = dom,
             n_train_obs = nrow(tr), n_test_obs = nrow(te),
             n_train_pedons = length(unique(tr$PEDON_ID)),
             n_test_pedons  = length(unique(te$PEDON_ID))),
        file.path(OUT_DIR, "s3_equality_lambda.rds"))

num <- vapply(res, is.numeric, TRUE)
out <- res; out[num] <- lapply(out[num], function(x) round(x, 4))
utils::write.csv(out, file.path(OUT_DIR, "s3_equality_lambda.csv"),
                 row.names = FALSE)

message("\n")
print(out[, c("lambda5", "R2_pooled", "R2_within", "pct_S2_met", "pct_S3_met",
              "mean_abs_theta_76", "pct_negative_in_window",
              "pct_over_porosity", "pct_flat_degenerate")])
message("\nwrote ", file.path(OUT_DIR, "s3_equality_lambda.csv"))
unlink(PART)
