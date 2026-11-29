## p04_s3_equality.R
##
## Correcting S3, and testing the correction.
##
## THE DEFECT. Norouzi et al. (2025) state the dry-end constraint S3 as
## theta(pF 7.6) <= 0, penalised through mean relu(theta). Any non-positive
## value satisfies it at zero cost, so the penalty pushes theta(7.6) downwards
## without limit. Under a monotone decreasing curve, pulling the right-hand end
## below zero drags the whole dry end with it, and theta(pF 6.2) follows -- at
## which point S2, which asks for theta(6.2) >= 0, is violated. The two
## residuals therefore pull against each other.
##
## p03 measured exactly that. With the monotone head, S3 is satisfied in 100% of
## test horizons at every lambda, while S2 is satisfied in only 63.9% (lambda =
## 1) rising to 90.7% (lambda = 1000) and never reaching 100%. S2 is the
## constraint that gives way, and it gives way because of S3.
##
## THE CORRECTION. The physical statement is that water content at oven dryness
## IS zero, not that it is at most zero. Expressed as an equality -- penalising
## mean |theta(7.6)| instead of mean relu(theta(7.6)) -- the residual pins the
## dry end at zero rather than pushing it past zero, and the conflict with S2
## disappears. This is a one-line change to the loss, available in the package
## as fit_swrc(s3_form = "equality"); the default remains the published
## inequality so that replication is unaffected.
##
## WHAT THIS SCRIPT TESTS, as a 2x2 over the form of S3 and the output head,
## with lambda4 = lambda5 held at the published 1000:
##
##                      | S3 as published (<= 0) | S3 as equality (== 0)
##   monotone integral  |   E1 (= M1 of p02)     |   E2
##   free output head   |   E3 (= M4 of p02)     |   E4
##
## Two predictions, both falsifiable here:
##
##   (i)  E2 raises the S2 satisfaction rate towards 100% without losing
##        accuracy, and stops producing negative water content. If it does not,
##        the diagnosis above is wrong.
##   (ii) E4 still collapses to theta == 0. The equality form does NOT remove
##        the degenerate optimum, because the null curve satisfies all four
##        residuals exactly under either form -- its derivatives vanish and
##        |theta| = 0 everywhere. Only the data term rules it out. If E4 were
##        to recover, that reasoning would be wrong.
##
## Output: models/s3_equality.{rds,csv}
## Depends on p01_build_ldm_dataset.R. Writes nothing p02 or p03 writes.
##
## NOTE. score2() and diagnose() below are identical to the ones in
## p03_lambda_sensitivity.R, plus one extra field, so the two scripts' tables
## are directly comparable. They are repeated rather than sourced to keep each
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

# ---------------------------------------------------------------------------
# 1. Data -- identical preparation to p02 and p03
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

## mean|theta(7.6)| is the field that separates the two forms by construction:
## the inequality is content with any non-positive value, the equality pins it
## at zero, so this is the direct measure of whether the option did what it
## claims.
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
# 3. The 2x2: form of S3 x output head, at the published lambda
# ---------------------------------------------------------------------------
CELLS <- list(
  list(key = "E1", label = "E1 monotone, S3 as published", mono = TRUE,
       form = "inequality"),
  list(key = "E2", label = "E2 monotone, S3 as equality",  mono = TRUE,
       form = "equality"),
  list(key = "E3", label = "E3 free, S3 as published",     mono = FALSE,
       form = "inequality"),
  list(key = "E4", label = "E4 free, S3 as equality",      mono = FALSE,
       form = "equality"))

## Each cell takes roughly an hour, so the loop checkpoints after every one and
## resumes from the checkpoint if it is interrupted. Two runs of this script
## were lost to the machine restarting, which is reason enough: a completed
## fit should never have to be repeated.
PART <- file.path(OUT_DIR, "s3_equality_partial.rds")
res  <- if (file.exists(PART)) readRDS(PART) else NULL
if (!is.null(res))
  message(sprintf("resuming: %s already done", paste(res$cell, collapse = ", ")))

fits <- list()
for (cl in CELLS) {
  if (!is.null(res) && cl$key %in% res$cell) {
    message("\n=== ", cl$label, " -- from checkpoint, skipped ===")
    next
  }
  message("\n=== ", cl$label, " ===")
  set.seed(SEED); tensorflow::set_random_seed(SEED)
  f <- fit_swrc(train_df = tr, x_inputs = X_INPUTS, val_df = te,
                monotone = cl$mono, s3_form = cl$form,
                lambdas = norouzi_lambdas("norouzi"),
                S1 = S_COLLOC, S2 = S_COLLOC, S3 = S_COLLOC, S4 = S_COLLOC,
                epochs = EPOCHS, batch_size = 256L, seed = SEED, verbose = 0L)
  stopifnot(identical(f$s3_form, cl$form))   # the option actually took effect
  fits[[cl$key]] <- f

  p   <- as.numeric(predict_swrc(f, te))
  row <- as.data.frame(c(
    list(cell = cl$key, head = if (cl$mono) "monotone" else "free",
         s3_form = cl$form),
    as.list(score2(te$theta_n, p, te$matric_head)),
    as.list(diagnose(f, te))), stringsAsFactors = FALSE)
  res <- rbind(res, row)
  saveRDS(res, PART)                       # checkpoint before the next fit
  save_swrc_model(f, dir = OUT_DIR, name = paste0("ldm_", cl$key))

  message(sprintf(
    "  R2_pooled %7.4f | R2_within %7.4f || S2 met %5.1f%% | S3 met %5.1f%% | mean|theta(7.6)| %.4f | theta<0 in window %4.1f%% | over porosity %5.1f%% | flat %5.1f%%",
    row$R2_pooled, row$R2_within, row$pct_S2_met, row$pct_S3_met,
    row$mean_abs_theta_76, row$pct_negative_in_window,
    row$pct_over_porosity, row$pct_flat_degenerate))
}

# ---------------------------------------------------------------------------
# 4. The two predictions, checked explicitly
# ---------------------------------------------------------------------------
E <- split(res, res$cell)
message("\n--- predictions ---")
message(sprintf("(i)  S2 satisfaction, monotone head: %.1f%% published -> %.1f%% equality  [%s]",
                E$E1$pct_S2_met, E$E2$pct_S2_met,
                if (E$E2$pct_S2_met > E$E1$pct_S2_met) "supported" else "NOT supported"))
message(sprintf("     accuracy kept: R2_pooled %.4f -> %.4f  [%s]",
                E$E1$R2_pooled, E$E2$R2_pooled,
                if (E$E2$R2_pooled >= E$E1$R2_pooled - 0.02) "yes" else "NO"))
message(sprintf("     dry end pinned: mean|theta(7.6)| %.4f -> %.4f",
                E$E1$mean_abs_theta_76, E$E2$mean_abs_theta_76))
message(sprintf("(ii) free head still degenerate under equality: %.1f%% flat  [%s]",
                E$E4$pct_flat_degenerate,
                if (E$E4$pct_flat_degenerate > 99) "supported" else "NOT supported"))

# ---------------------------------------------------------------------------
# 5. Save
# ---------------------------------------------------------------------------
## Models are saved per cell above, as part of the checkpoint.

## The run is complete, so the ordering is restored and the checkpoint retired.
res <- res[match(vapply(CELLS, function(z) z$key, ""), res$cell), ]
stopifnot(!any(is.na(res$cell)))

saveRDS(list(table = res, lambdas = norouzi_lambdas("norouzi"),
             S = S_COLLOC, epochs = EPOCHS, seed = SEED,
             mono_tol = MONO_TOL, x_inputs = X_INPUTS,
             n_train_obs = nrow(tr), n_test_obs = nrow(te),
             n_train_pedons = length(unique(tr$PEDON_ID)),
             n_test_pedons  = length(unique(te$PEDON_ID))),
        file.path(OUT_DIR, "s3_equality.rds"))

num <- vapply(res, is.numeric, TRUE)
out <- res; out[num] <- lapply(out[num], function(x) round(x, 4))
utils::write.csv(out, file.path(OUT_DIR, "s3_equality.csv"), row.names = FALSE)

message("\n")
print(out[, c("cell", "head", "s3_form", "R2_pooled", "R2_within",
              "pct_S2_met", "pct_S3_met", "mean_abs_theta_76",
              "pct_negative_in_window", "pct_over_porosity",
              "pct_flat_degenerate")])
message("\nwrote ", file.path(OUT_DIR, "s3_equality.csv"))
unlink(PART)
