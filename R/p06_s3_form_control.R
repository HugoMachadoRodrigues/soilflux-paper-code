## p06_s3_form_control.R
##
## Two claims, separated. The matched control for the form of S3, and the seed
## replication that says whether any of it survives resampling.
##
## WHERE p05 LEFT THINGS. With the monotone head, S3 stated as an equality at
## lambda5 = 1 (cell Q1) dominated the published configuration (cell E1:
## inequality at lambda5 = 1000) on every axis measured: R2_pooled 0.7671 vs
## 0.7647, R2_within 0.5255 vs 0.5207, S2 satisfaction 96.1% vs 90.7%,
## mean|theta(7.6)| 0.0072 vs 0.0467, negative water content inside the measured
## window 0% vs 0.4%, curves above porosity 1.3% vs 5.2%.
##
## TWO DEFECTS IN THAT COMPARISON, both fixed here.
##
## (1) IT IS CONFOUNDED. E1 and Q1 differ in TWO factors at once -- the form of
##     the residual (relu(theta) vs |theta|) AND its weight (1000 vs 1). So the
##     result licenses "this configuration beats the published one", which is a
##     finding, but NOT "restating S3 as an equality is what helps", which is the
##     methodological contribution the paper wants to claim. p03 cannot fill the
##     gap: there lambda4 and lambda5 moved together, so the S2 term was not held
##     fixed. The missing cells are the inequality at lambda4 = 1000 and
##     lambda5 in {1, 10, 100} -- the matched control. With them, seed 2026
##     carries a complete 2 x 4 grid over form x lambda5, and the form effect is
##     read down each column at equal weight.
##
## (2) IT IS ONE SEED. Q1's margin on R2_pooled is 0.0024, which is not
##     obviously larger than run-to-run variation, and the lambda5 response in
##     p05 was not monotone (lambda5 = 10 gave S2 = 87.9%, WORSE than published;
##     lambda5 = 100 put 65.8% of curves above porosity). A non-monotone response
##     from single fits is exactly what seed noise looks like, so the three
##     head-to-head configurations are refitted at two further seeds and reported
##     as mean and range over three. Margins smaller than the seed range are not
##     claims; they are noise, and the script says so.
##
## DESIGN. Everything is held at p04/p05 values -- same data, covariates,
## collocation counts, 80 epochs, monotone head, lambda4 = 1000 throughout --
## and only the form of S3, lambda5, and the seed move.
##
##   stage A, matched control (seed 2026):
##     inequality, lambda5 = 1, 10, 100
##     -> completes the 2 x 4 form x lambda5 grid with p04/p05
##
##   stage B, seed replication (seeds 2027, 2028) of the three configurations
##   the head-to-head rests on:
##     inequality, lambda5 = 1000   (the published configuration)
##     inequality, lambda5 = 1      (the matched control at the winning weight)
##     equality,   lambda5 = 1      (the candidate)
##
## Stage A runs first, because it is the decisive one: its three fits settle
## whether the form matters at all, and they are on disk roughly two and a half
## hours in, before the six replication fits begin.
##
## Rows already computed at seed 2026 are REUSED from p04 and p05 rather than
## refitted -- same script, same data, same seed, same package version, so a
## refit would only burn an hour per cell to reproduce a number already on disk.
## They are read from the .rds files, not the .csv, to keep full precision.
##
## PREDICTIONS, stated before the run.
##   (A) If the form is what helps, then at matched lambda5 = 1 the equality
##       pins the dry end far closer to zero than the inequality does, without
##       giving up fit. If instead the inequality at lambda5 = 1 already matches
##       Q1 on every axis, then the gain was the weight all along and S3's form
##       is a side issue -- in which case the paper's claim shrinks to "the
##       published lambda5 is badly chosen", which is still a finding, just a
##       smaller one.
##   (B) If Q1's advantage over the published configuration is real, it exceeds
##       the seed range on S2 satisfaction, on mean|theta(7.6)| and on the share
##       of curves above porosity. Its 0.0024 margin on R2_pooled is expected
##       NOT to survive, and the script reports that explicitly rather than
##       quietly keeping it.
##
## Output: models/s3_form_control.{rds,csv}
## Depends on p01_build_ldm_dataset.R, models/s3_equality.rds (p04) and
## models/s3_equality_lambda.rds (p05). Writes nothing p02-p05 writes.
##
## NOTE. score2() and diagnose() are identical to p04's and p05's, so every
## table in the series is directly comparable.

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
LAMBDA4  <- 1000                         # published S2 weight, fixed throughout

# ---------------------------------------------------------------------------
# 1. Data -- identical preparation to p02-p05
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
# 2. Scoring -- identical to p04 and p05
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

## The columns p04, p05 and this script all produce, so reused rows and new
## rows can sit in one table.
COMMON <- c("n", "R2_pooled", "R2_within", "RMSE", "n_curves",
            "pct_S2_met", "pct_S3_met", "median_theta_62", "median_theta_76",
            "mean_abs_theta_76", "pct_negative_in_window",
            "pct_over_porosity", "pct_flat_degenerate",
            "min_theta", "max_theta", "median_total_drop")

job_id <- function(form, l5, seed)
  sprintf("%s_l5-%g_s%d", if (form == "equality") "eq" else "ineq", l5, seed)

# ---------------------------------------------------------------------------
# 3. Rows already on disk at seed 2026 -- reused, not refitted
# ---------------------------------------------------------------------------
p04 <- readRDS(file.path(OUT_DIR, "s3_equality.rds"))$table
p05 <- readRDS(file.path(OUT_DIR, "s3_equality_lambda.rds"))$table

take <- function(tbl, i, form, l5, src) {
  r <- tbl[i, , drop = FALSE]
  stopifnot(nrow(r) == 1L, all(COMMON %in% names(r)))
  cbind(data.frame(job = job_id(form, l5, 2026L), stage = "reused",
                   s3_form = form, lambda4 = LAMBDA4, lambda5 = l5,
                   seed = 2026L, source = src, stringsAsFactors = FALSE),
        r[, COMMON, drop = FALSE], row.names = NULL)
}

reused <- rbind(
  take(p04, which(p04$cell == "E1"), "inequality", 1000, "p04 E1"),
  take(p04, which(p04$cell == "E2"), "equality",   1000, "p04 E2"),
  take(p05, which(p05$lambda5 ==   1), "equality",    1, "p05 Q1"),
  take(p05, which(p05$lambda5 ==  10), "equality",   10, "p05 Q10"),
  take(p05, which(p05$lambda5 == 100), "equality",  100, "p05 Q100"))
message(sprintf("reused %d rows at seed 2026 from p04/p05", nrow(reused)))

# ---------------------------------------------------------------------------
# 4. The jobs, stage A before stage B
# ---------------------------------------------------------------------------
JOBS <- rbind(
  ## stage A -- the matched control that de-confounds form from weight
  data.frame(stage = "A", s3_form = "inequality", lambda5 =    1, seed = 2026L),
  data.frame(stage = "A", s3_form = "inequality", lambda5 =   10, seed = 2026L),
  data.frame(stage = "A", s3_form = "inequality", lambda5 =  100, seed = 2026L),
  ## stage B -- seed replication of the three head-to-head configurations
  data.frame(stage = "B", s3_form = "inequality", lambda5 = 1000, seed = 2027L),
  data.frame(stage = "B", s3_form = "inequality", lambda5 = 1000, seed = 2028L),
  data.frame(stage = "B", s3_form = "inequality", lambda5 =    1, seed = 2027L),
  data.frame(stage = "B", s3_form = "inequality", lambda5 =    1, seed = 2028L),
  data.frame(stage = "B", s3_form = "equality",   lambda5 =    1, seed = 2027L),
  data.frame(stage = "B", s3_form = "equality",   lambda5 =    1, seed = 2028L),
  stringsAsFactors = FALSE)
JOBS$job <- mapply(job_id, JOBS$s3_form, JOBS$lambda5, JOBS$seed)

PART <- file.path(OUT_DIR, "s3_form_control_partial.rds")
fitted <- if (file.exists(PART)) readRDS(PART) else NULL
if (!is.null(fitted))
  message(sprintf("resuming: %d of %d fits already done",
                  nrow(fitted), nrow(JOBS)))

for (k in seq_len(nrow(JOBS))) {
  j <- JOBS[k, ]
  if (!is.null(fitted) && j$job %in% fitted$job) {
    message("\n=== ", j$job, " -- from checkpoint, skipped ===")
    next
  }
  message(sprintf("\n=== stage %s | %s | lambda5 = %g | seed = %d  (%d of %d) ===",
                  j$stage, j$s3_form, j$lambda5, j$seed, k, nrow(JOBS)))
  L <- norouzi_lambdas("norouzi")
  L$lambda5 <- j$lambda5                 # lambda4 deliberately untouched

  set.seed(j$seed); tensorflow::set_random_seed(j$seed)
  f <- fit_swrc(train_df = tr, x_inputs = X_INPUTS, val_df = te,
                monotone = TRUE, s3_form = j$s3_form, lambdas = L,
                S1 = S_COLLOC, S2 = S_COLLOC, S3 = S_COLLOC, S4 = S_COLLOC,
                epochs = EPOCHS, batch_size = 256L, seed = j$seed, verbose = 0L)
  ## every factor this script claims to vary, verified to have taken effect
  stopifnot(identical(f$s3_form, j$s3_form),
            isTRUE(all.equal(f$lambdas$lambda5, j$lambda5)),
            isTRUE(all.equal(f$lambdas$lambda4, LAMBDA4)))

  p   <- as.numeric(predict_swrc(f, te))
  row <- cbind(
    data.frame(job = j$job, stage = j$stage, s3_form = j$s3_form,
               lambda4 = LAMBDA4, lambda5 = j$lambda5, seed = j$seed,
               source = "p06", stringsAsFactors = FALSE),
    as.data.frame(as.list(c(score2(te$theta_n, p, te$matric_head),
                            diagnose(f, te))))[, COMMON, drop = FALSE])
  fitted <- rbind(fitted, row)
  saveRDS(fitted, PART)                  # checkpoint before the next fit
  save_swrc_model(f, dir = OUT_DIR, name = paste0("ldm_", j$job))

  message(sprintf(
    "  R2_pooled %7.4f | R2_within %7.4f || S2 met %5.1f%% | S3 met %5.1f%% | mean|theta(7.6)| %.4f | theta<0 in window %4.1f%% | over porosity %5.1f%% | flat %5.1f%%",
    row$R2_pooled, row$R2_within, row$pct_S2_met, row$pct_S3_met,
    row$mean_abs_theta_76, row$pct_negative_in_window,
    row$pct_over_porosity, row$pct_flat_degenerate))
}

res <- rbind(reused, fitted)
res <- res[order(res$seed, res$s3_form, res$lambda5), ]

# ---------------------------------------------------------------------------
# 5. Prediction (A): does the FORM matter at matched lambda5?
# ---------------------------------------------------------------------------
g26 <- res[res$seed == 2026L, ]
KEY  <- c("R2_pooled", "R2_within", "pct_S2_met", "mean_abs_theta_76",
          "pct_negative_in_window", "pct_over_porosity")

message("\n--- (A) form x lambda5 at seed 2026, lambda4 = 1000 ---")
for (l5 in c(1, 10, 100, 1000)) {
  a <- g26[g26$lambda5 == l5 & g26$s3_form == "inequality", ]
  b <- g26[g26$lambda5 == l5 & g26$s3_form == "equality",   ]
  if (nrow(a) != 1L || nrow(b) != 1L) next
  message(sprintf("lambda5 = %6g  ineq: R2 %7.4f S2 %5.1f%% |th(7.6)| %.4f por %5.1f%%   ||   eq: R2 %7.4f S2 %5.1f%% |th(7.6)| %.4f por %5.1f%%",
                  l5, a$R2_pooled, a$pct_S2_met, a$mean_abs_theta_76,
                  a$pct_over_porosity,
                  b$R2_pooled, b$pct_S2_met, b$mean_abs_theta_76,
                  b$pct_over_porosity))
}

a1 <- g26[g26$lambda5 == 1 & g26$s3_form == "inequality", ]
b1 <- g26[g26$lambda5 == 1 & g26$s3_form == "equality",   ]
form_helps <- nrow(a1) == 1L && nrow(b1) == 1L &&
  b1$mean_abs_theta_76 < a1$mean_abs_theta_76 &&
  b1$R2_pooled >= a1$R2_pooled - 0.02
message(sprintf("\nat matched lambda5 = 1, the equality pins the dry end closer without losing fit: %s",
                if (isTRUE(form_helps)) "YES -- the form is doing work"
                else "NO -- the gain over the published setup was the WEIGHT, not the form"))

# ---------------------------------------------------------------------------
# 6. Prediction (B): does any of it survive the seed?
# ---------------------------------------------------------------------------
HEAD2HEAD <- list(
  list(tag = "published  ineq l5=1000", form = "inequality", l5 = 1000),
  list(tag = "control    ineq l5=1   ", form = "inequality", l5 = 1),
  list(tag = "candidate  eq   l5=1   ", form = "equality",   l5 = 1))

message("\n--- (B) seed replication, mean [min, max] over seeds ---")
agg <- NULL
for (h in HEAD2HEAD) {
  s <- res[res$s3_form == h$form & res$lambda5 == h$l5, ]
  if (!nrow(s)) next
  message(sprintf("%s  n_seeds = %d", h$tag, nrow(s)))
  for (m in KEY)
    message(sprintf("    %-22s %9.4f  [%9.4f, %9.4f]", m,
                    mean(s[[m]]), min(s[[m]]), max(s[[m]])))
  agg <- rbind(agg, cbind(
    data.frame(tag = trimws(h$tag), s3_form = h$form, lambda5 = h$l5,
               n_seeds = nrow(s), stringsAsFactors = FALSE),
    as.data.frame(c(
      setNames(lapply(KEY, function(m) mean(s[[m]])), paste0(KEY, "_mean")),
      setNames(lapply(KEY, function(m) min(s[[m]])),  paste0(KEY, "_min")),
      setNames(lapply(KEY, function(m) max(s[[m]])),  paste0(KEY, "_max"))))))
}

## A margin counts only if it clears the seed spread of BOTH configurations:
## the worst candidate seed must still beat the best published seed.
P <- agg[agg$lambda5 == 1000 & agg$s3_form == "inequality", ]
Q <- agg[agg$lambda5 ==    1 & agg$s3_form == "equality",   ]
verdict <- NULL
if (nrow(P) == 1L && nrow(Q) == 1L) {
  verdict <- c(
    S2            = Q$pct_S2_met_min            >  P$pct_S2_met_max,
    dry_end       = Q$mean_abs_theta_76_max      <  P$mean_abs_theta_76_min,
    over_porosity = Q$pct_over_porosity_max      <  P$pct_over_porosity_min,
    neg_in_window = Q$pct_negative_in_window_max <= P$pct_negative_in_window_min,
    R2_pooled     = Q$R2_pooled_min              >  P$R2_pooled_max)
  message("\n--- candidate vs published, margins that clear the seed spread ---")
  for (nm in names(verdict))
    message(sprintf("  %-14s %s", nm,
                    if (isTRUE(verdict[[nm]])) "SURVIVES" else "within seed noise"))
  message(sprintf(
    "\nverdict: %s",
    if (isTRUE(verdict[["dry_end"]]) && isTRUE(verdict[["S2"]]))
      "the physical-plausibility advantage of the equality form is real at the seed level; report R2 as indistinguishable unless it also survived above."
    else
      "the advantage does NOT clear seed noise on the physical axes. Report the comparison as inconclusive at this sample of seeds, and say how many were run."))
}

# ---------------------------------------------------------------------------
# 7. Save
# ---------------------------------------------------------------------------
saveRDS(list(table = res, jobs = JOBS, aggregate = agg,
             form_helps_at_matched_lambda = form_helps, verdict = verdict,
             lambda4 = LAMBDA4, S = S_COLLOC, epochs = EPOCHS,
             mono_tol = MONO_TOL, x_inputs = X_INPUTS,
             seeds = sort(unique(res$seed)),
             n_train_obs = nrow(tr), n_test_obs = nrow(te),
             n_train_pedons = length(unique(tr$PEDON_ID)),
             n_test_pedons  = length(unique(te$PEDON_ID))),
        file.path(OUT_DIR, "s3_form_control.rds"))

num <- vapply(res, is.numeric, TRUE)
out <- res; out[num] <- lapply(out[num], function(x) round(x, 4))
utils::write.csv(out, file.path(OUT_DIR, "s3_form_control.csv"),
                 row.names = FALSE)

message("\n")
print(out[, c("job", "s3_form", "lambda5", "seed", "R2_pooled", "R2_within",
              "pct_S2_met", "pct_S3_met", "mean_abs_theta_76",
              "pct_negative_in_window", "pct_over_porosity")])
message("\nwrote ", file.path(OUT_DIR, "s3_form_control.csv"))
unlink(PART)
