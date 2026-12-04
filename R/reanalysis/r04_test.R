## r04_test.R -- the ONLY script that reads the test partition. It scores, once,
## the configurations PROTOCOL.md says to score, and nothing is chosen here.
source("_common.R")
suppressPackageStartupMessages(library(soilDB))
S  <- load_sets(); tr <- S$train; te <- S$test; rm(S)
tm <- train_means(tr)
v  <- val_table()
sel <- readRDS(file.path(MOD, "selection.rds"))

## what is scored: every factorial cell, every selected cell, every seed
fact <- v$gamma == 1 & v$form == "inequality"
## amendment 4: gamma = 0.01 and 0.001 of both integral heads are scored
## whatever r03 selects (fixed before the corrected fits were run)
fact <- fact | v$physics & v$form == "inequality" & v$gamma %in% c(0.01, 0.001) &
               v$head %in% c("monotone", "integral")
chosen_cfg <- do.call(rbind, c(lapply(Filter(Negate(is.null), sel$lambda), `[`, c("head","physics","l4","l5","form","gamma")),
                               lapply(Filter(Negate(is.null), sel$s3),     `[`, c("head","physics","l4","l5","form","gamma"))))
## amendment 3a: the cells selected before the gamma grid was extended are
## scored as before, beside any newly selected cell (second reading of test)
pre_a3 <- file.path(MOD, "pre_a3", "selection.rds")
if (file.exists(pre_a3)) { s0 <- readRDS(pre_a3)
  chosen_cfg <- unique(rbind(chosen_cfg, do.call(rbind, c(
    lapply(Filter(Negate(is.null), s0$lambda), `[`, c("head","physics","l4","l5","form","gamma")),
    lapply(Filter(Negate(is.null), s0$s3),     `[`, c("head","physics","l4","l5","form","gamma")))))) }
key <- function(d) paste(d$head, d$physics, d$l4, d$l5, d$form, d$gamma)
score_ids <- v$id[fact | key(v) %in% key(chosen_cfg)]
message(length(score_ids), " fitted models to score on test")

## ---- Rosetta first, because the comparison uses ITS records ----------------
curves <- te[!duplicated(te$labsampnum), c("labsampnum", "sand", "silt", "clay", "bd_gcm3", "porosity")]
vg <- function(h, tr_, ts_, la, ln) { a <- 10^la; n <- 10^ln; m <- 1 - 1/n
                                      tr_ + (ts_ - tr_) / (1 + (a * h)^n)^m }
ros <- list()
for (ver in c("3", "1")) for (lev in c("H2", "H3")) {
  vars <- if (lev == "H2") c("sand", "silt", "clay") else c("sand", "silt", "clay", "bd_gcm3")
  r <- ROSETTA(as.data.frame(curves[, c("labsampnum", vars)]), vars = vars,
               v = ver, est.type = "log")
  r$labsampnum <- curves$labsampnum
  ok <- is.finite(r$theta_s) & is.finite(r$alpha) & is.finite(r$npar)
  ros[[paste0("Rosetta", ver, "_", lev)]] <- r[ok, ]
  message(sprintf("Rosetta v%s %s: parameters for %d of %d test horizons",
                  ver, lev, sum(ok), nrow(r)))
}
## common records: every Rosetta variant returned parameters
common <- Reduce(intersect, lapply(ros, `[[`, "labsampnum"))
te_c   <- te[te$labsampnum %in% common, ]
message(sprintf("common test set: %d obs on %d horizons (of %d obs / %d horizons)",
                nrow(te_c), length(common), nrow(te), length(unique(te$labsampnum))))

## rows differ in columns (Rosetta has no dense-curve audit), so they are
## collected as a list and filled to a common set of columns at the end
rbind_fill <- function(l) { cols <- unique(unlist(lapply(l, names)))
  do.call(rbind, lapply(l, function(d) { d[setdiff(cols, names(d))] <- NA; d[cols] })) }
pred <- list(); rows <- list()
for (nm in names(ros)) {
  r <- ros[[nm]]; j <- match(te_c$labsampnum, r$labsampnum)
  p <- vg(te_c$matric_head, r$theta_r[j], r$theta_s[j], r$alpha[j], r$npar[j])
  pred[[nm]] <- p
  ## Rosetta's own physical audit: bounded by theta_s is not bounded by porosity
  rr <- r[r$labsampnum %in% common, ]
  por <- curves$porosity[match(rr$labsampnum, curves$labsampnum)]
  rows[[nm]] <- data.frame(model = nm, seed = NA,
    t(score(te_c$theta_n, p, te_c$matric_head, tm)),
    curves_over_por = 100 * mean(rr$theta_s > por * 1.05),
    max_over_por = max(0, max(rr$theta_s - por)),
    curves_negative = 100 * mean(rr$theta_r < -1e-3), check.names = FALSE)
}

## ---- the fitted models, on the SAME records -------------------------------
for (id in score_ids) {
  f <- load_swrc_model(dir = MOD, name = id)
  p <- as.numeric(predict_swrc(f, te_c))
  pred[[id]] <- p
  vv <- v[v$id == id, ]
  rows[[id]] <- data.frame(model = id, seed = vv$seed,
    t(score(te_c$theta_n, p, te_c$matric_head, tm)),
    t(audit(f, te_c)), check.names = FALSE)
}
rows <- rbind_fill(rows); rownames(rows) <- NULL

## ---- pedon bootstrap, horizons and suctions kept together ------------------
set.seed(2026)
ped <- unique(te_c$PEDON_ID); B <- 1000L
by_ped <- split(seq_len(nrow(te_c)), te_c$PEDON_ID)
boot <- replicate(B, {
  ix <- unlist(by_ped[sample(as.character(ped), length(ped), replace = TRUE)], use.names = FALSE)
  vapply(pred, function(p) {
    o <- te_c$theta_n[ix]; q <- p[ix]
    1 - sum((o - q)^2) / sum((o - mean(o))^2)
  }, numeric(1))
})
ci <- t(apply(boot, 1, stats::quantile, c(0.025, 0.975)))
rows$R2_lo <- ci[rows$model, 1]; rows$R2_hi <- ci[rows$model, 2]

saveRDS(list(table = rows, boot_R2 = boot, predictions = pred,
             common_labsampnum = common, n_obs = nrow(te_c)),
        file.path(MOD, "test_results.rds"))
utils::write.csv(rows, file.path(MOD, "test_results.csv"), row.names = FALSE)
message("\nwrote test_results.{rds,csv}: ", nrow(rows), " rows")
