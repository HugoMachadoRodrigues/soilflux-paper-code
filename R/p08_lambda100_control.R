## p08_lambda100_control.R
##
## The cell the paper never compared against its own recommendation.
##
## WHY THIS RUN EXISTS. p03 swept lambda4 = lambda5 over {1, 10, 100, 1000} for
## the monotone head. One cell in that sweep -- lambda4 = lambda5 = 100 -- came
## out better than the published configuration (lambda4 = lambda5 = 1000, which
## is cell M1 of p02) on three of the four axes the paper scores:
##
##              R2_pooled   S2 met   over porosity   theta<0 in window
##   l = 100      0.7783     87.9%        1.30%            0.00%
##   l = 1000     0.7647     90.7%        5.19%            0.43%
##
## and it is better on R2_pooled and on porosity than the configuration this
## paper RECOMMENDS -- the candidate from p05/p06, the equality at lambda5 = 1
## with lambda4 = 1000, whose three-seed means are R2_pooled 0.7694 and 6.28%
## above porosity. A paper that diagnoses the published weight as misspecified
## and then recommends a different one cannot leave a better-looking cell of its
## own sweep uncompared. That is the gap this script closes.
##
## WHAT THIS IS AND IS NOT. It is NOT a factor isolation. The l = 100 cell
## differs from the candidate in three things at once: lambda4 (100 vs 1000),
## lambda5 (100 vs 1) and the form of S3 (inequality vs equality). So nothing
## here attributes an effect to a cause. It is a DOMINANCE CHECK: at three
## seeds, does the l = 100 cell beat the recommended candidate by a margin that
## clears seed noise? If it does, the recommendation changes. If it does not,
## the recommendation stands and the paper can say so with numbers instead of
## silence.
##
## Seed 2026 is refitted rather than reused from p03, because p03's diagnose()
## predates mean_abs_theta_76 and did not save model weights, so the dry-end
## axis -- the one on which this comparison is most likely to turn -- does not
## exist for that cell. Three fits, not two.
##
## PREDICTIONS, stated before the run.
##   (A) The l = 100 cell does NOT dominate. It should lose on the dry end by a
##       wide margin: at seed 2026 its median theta(7.6) was -0.0353, against
##       -0.005 to -0.011 for the candidate, so mean|theta(7.6)| should land near
##       0.035 against 0.0091 for the candidate -- a factor of about four the
##       wrong way. The equality form pins the dry end; a symmetric weight
##       reduction does not.
##   (B) Its seed-2026 advantage on porosity (1.30% against the candidate's
##       6.28% mean) should NOT clear seed noise, because the candidate's own
##       porosity rate ranged 1.30-9.31% across three seeds in p06 -- a 8.0
##       point spread on a 5.0 point difference.
##   (C) Its advantage on R2_pooled (0.7783 against 0.7694) is the one most
##       likely to survive, since the candidate's three-seed R2 range was only
##       0.7671-0.7725. If it does survive, the honest report is a trade: more
##       pooled accuracy for a worse dry end, and the choice then depends on
##       whether the curve is wanted beyond pF 4.2 at all.
##
## If (A) and (C) both hold, the paper gains a sentence it currently lacks: the
## recommended configuration is not the most accurate cell available, and is
## recommended because of where it puts the dry end.
##
## Output: models/lambda100_control.{rds,csv}
## Depends on p01_build_ldm_dataset.R and models/s3_form_control.rds (p06).
## Writes nothing p02-p07 writes.
##
## NOTE. score2() and diagnose() are copied verbatim from p04/p05/p06, so every
## row in the series remains directly comparable.

suppressPackageStartupMessages({
  library(soilFlux); library(tensorflow)
})

IN_DIR  <- Sys.getenv("PTF_LDM_DIR",
           unset = file.path(path.expand("~"), "ptf-ldm-build"))
OUT_DIR <- file.path(IN_DIR, "models")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

X_INPUTS <- c("sand", "silt", "clay", "soc", "bd_gcm3")
EPOCHS   <- 80L
MONO_TOL <- 0.02
S_COLLOC <- 1500L
OBS_LO   <- 1.787; OBS_HI <- 4.185
LAM      <- 100                          # lambda4 = lambda5 = 100
SEEDS    <- c(2026L, 2027L, 2028L)

# ---------------------------------------------------------------------------
# 1. Data -- identical preparation to p02-p06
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
# 2. Scoring -- identical to p04, p05 and p06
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

COMMON <- c("n", "R2_pooled", "R2_within", "RMSE", "n_curves",
            "pct_S2_met", "pct_S3_met", "median_theta_62", "median_theta_76",
            "mean_abs_theta_76", "pct_negative_in_window",
            "pct_over_porosity", "pct_flat_degenerate",
            "min_theta", "max_theta", "median_total_drop")

# ---------------------------------------------------------------------------
# 3. The three fits
# ---------------------------------------------------------------------------
PART   <- file.path(OUT_DIR, "lambda100_control_partial.rds")
fitted <- if (file.exists(PART)) readRDS(PART) else NULL
if (!is.null(fitted))
  message(sprintf("resuming: %d of %d fits already done",
                  nrow(fitted), length(SEEDS)))

for (sd in SEEDS) {
  job <- sprintf("l100_s%d", sd)
  if (!is.null(fitted) && job %in% fitted$job) {
    message("\n=== ", job, " -- from checkpoint, skipped ===")
    next
  }
  message(sprintf("\n=== lambda4 = lambda5 = %g | inequality | seed = %d ===",
                  LAM, sd))

  L <- norouzi_lambdas("norouzi")
  L$lambda4 <- LAM
  L$lambda5 <- LAM

  set.seed(sd); tensorflow::set_random_seed(sd)
  f <- fit_swrc(train_df = tr, x_inputs = X_INPUTS, val_df = te,
                monotone = TRUE, s3_form = "inequality", lambdas = L,
                S1 = S_COLLOC, S2 = S_COLLOC, S3 = S_COLLOC, S4 = S_COLLOC,
                epochs = EPOCHS, batch_size = 256L, seed = sd, verbose = 0L)
  ## every factor this script claims to set, verified to have taken effect
  stopifnot(identical(f$s3_form, "inequality"),
            isTRUE(all.equal(f$lambdas$lambda4, LAM)),
            isTRUE(all.equal(f$lambdas$lambda5, LAM)),
            isTRUE(f$monotone))

  p   <- as.numeric(predict_swrc(f, te))
  row <- cbind(
    data.frame(job = job, s3_form = "inequality", lambda4 = LAM,
               lambda5 = LAM, seed = sd, source = "p08",
               stringsAsFactors = FALSE),
    as.data.frame(as.list(c(score2(te$theta_n, p, te$matric_head),
                            diagnose(f, te))))[, COMMON, drop = FALSE])
  fitted <- rbind(fitted, row)
  saveRDS(fitted, PART)                  # checkpoint before the next fit
  save_swrc_model(f, dir = OUT_DIR, name = paste0("ldm_", job))

  message(sprintf(
    "  R2_pooled %7.4f | R2_within %7.4f || S2 met %5.1f%% | S3 met %5.1f%% | mean|theta(7.6)| %.4f | theta<0 in window %4.1f%% | over porosity %5.1f%% | flat %5.1f%%",
    row$R2_pooled, row$R2_within, row$pct_S2_met, row$pct_S3_met,
    row$mean_abs_theta_76, row$pct_negative_in_window,
    row$pct_over_porosity, row$pct_flat_degenerate))
}

res <- fitted[order(fitted$seed), ]

# ---------------------------------------------------------------------------
# 4. Dominance check against the recommended candidate, and the published cell
# ---------------------------------------------------------------------------
s3c <- readRDS(file.path(OUT_DIR, "s3_form_control.rds"))$table

grab <- function(form, l5) s3c[s3c$s3_form == form & s3c$lambda5 == l5 &
                               s3c$lambda4 == 1000, , drop = FALSE]
CAN <- grab("equality",      1)          # the recommended candidate
PUB <- grab("inequality", 1000)          # the published configuration
stopifnot(nrow(CAN) == 3L, nrow(PUB) == 3L, nrow(res) == 3L)

KEY <- c("R2_pooled", "R2_within", "pct_S2_met", "mean_abs_theta_76",
         "pct_negative_in_window", "pct_over_porosity")

summ <- function(tbl, nm) {
  message("\n", nm, "  n_seeds = ", nrow(tbl))
  for (k in KEY)
    message(sprintf("    %-24s %8.4f  [%9.4f, %9.4f]", k,
                    mean(tbl[[k]]), min(tbl[[k]]), max(tbl[[k]])))
}
message("\n--- mean [min, max] over seeds ---")
summ(PUB, "published   ineq l4=l5=1000")
summ(CAN, "candidate   eq   l5=1, l4=1000  (recommended)")
summ(res, "l=100 cell  ineq l4=l5=100")

## Conservative margin: the worst seed of one configuration must still beat the
## best seed of the other. Higher is better for R2 and S2; lower is better for
## the dry end, negative water content and porosity.
better_hi <- function(a, b, col) min(a[[col]]) >  max(b[[col]])
better_lo <- function(a, b, col) max(a[[col]]) <  min(b[[col]])

verdict <- function(a, b, nm_a, nm_b) {
  v <- c(R2_pooled     = better_hi(a, b, "R2_pooled"),
         S2            = better_hi(a, b, "pct_S2_met"),
         dry_end       = better_lo(a, b, "mean_abs_theta_76"),
         neg_in_window = max(a$pct_negative_in_window) <=
                         min(b$pct_negative_in_window) &&
                         max(a$pct_negative_in_window) <
                         max(b$pct_negative_in_window),
         over_porosity = better_lo(a, b, "pct_over_porosity"))
  message(sprintf("\n--- %s vs %s, margins that clear the seed spread ---",
                  nm_a, nm_b))
  for (k in names(v))
    message(sprintf("  %-14s %s", k,
                    if (v[[k]]) "SURVIVES" else "within seed noise"))
  v
}

v_vs_can <- verdict(res, CAN, "l=100 cell", "candidate")
v_vs_pub <- verdict(res, PUB, "l=100 cell", "published")

## The recommendation changes only if the l=100 cell is no worse than the
## candidate on the physical axes AND better on at least one. Being better on
## pooled R2 alone is a trade, not a dominance, and is reported as a trade.
loses_dry <- max(res$mean_abs_theta_76) > min(CAN$mean_abs_theta_76)
message(sprintf("\nl=100 loses the dry end to the candidate: %s  (worst %.4f vs best %.4f)",
                if (loses_dry) "YES" else "no",
                max(res$mean_abs_theta_76), min(CAN$mean_abs_theta_76)))

dominates <- v_vs_can[["R2_pooled"]] && !loses_dry
message(sprintf(
  "\nverdict: %s",
  if (dominates)
    "the l=100 cell dominates the recommended candidate -- the recommendation must change."
  else if (v_vs_can[["R2_pooled"]] && loses_dry)
    "a TRADE, not a dominance: the l=100 cell is more accurate inside the measured window and worse at the dry end. The recommendation stands on dry-end grounds and the paper must say so explicitly."
  else
    "the l=100 cell does not separate from the recommended candidate on pooled R2 at this sample of seeds; the recommendation stands."))

# ---------------------------------------------------------------------------
# 5. Save
# ---------------------------------------------------------------------------
saveRDS(list(table = res, candidate = CAN, published = PUB,
             verdict_vs_candidate = v_vs_can, verdict_vs_published = v_vs_pub,
             loses_dry_end = loses_dry, dominates = dominates,
             lambda = LAM, seeds = SEEDS, S = S_COLLOC, epochs = EPOCHS,
             mono_tol = MONO_TOL, x_inputs = X_INPUTS,
             n_train_obs = nrow(tr), n_test_obs = nrow(te)),
        file.path(OUT_DIR, "lambda100_control.rds"))

num <- vapply(res, is.numeric, TRUE)
out <- res; out[num] <- lapply(out[num], function(x) round(x, 4))
utils::write.csv(out, file.path(OUT_DIR, "lambda100_control.csv"),
                 row.names = FALSE)

message("\n")
print(out[, c("job", "seed", "R2_pooled", "R2_within", "pct_S2_met",
              "mean_abs_theta_76", "pct_negative_in_window",
              "pct_over_porosity")])
message("\nwrote ", file.path(OUT_DIR, "lambda100_control.csv"))

unlink(PART)
