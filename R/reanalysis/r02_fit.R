## r02_fit.R -- fit every configuration on TRAIN, stop and score on VALIDATION.
##
## The test partition is never loaded here. Selection happens in r03 from the
## validation table this script writes; test is scored once, in r04, for the
## configurations already selected. See PROTOCOL.md.
##
## STAGE 1 (seed 2026): the factorial, the weight sweep and the S3 sweep.
## STAGE 2: the seed replication of the cells r03 marks as central.
##   PTF_STAGE=1 Rscript r02_fit.R     (default)
##   PTF_STAGE=2 Rscript r02_fit.R     (after r03)
source("_common.R")
STAGE <- as.integer(Sys.getenv("PTF_STAGE", "1"))
S <- load_sets(); tr <- S$train; va <- S$validation; rm(S)
tm <- train_means(tr)
message(sprintf("train %d obs / %d pedons | validation %d obs / %d pedons",
                nrow(tr), length(unique(tr$PEDON_ID)),
                nrow(va), length(unique(va$PEDON_ID))))

job <- function(head, physics, gamma = 1, form = "inequality", l4 = 1000,
                l5 = 1000, seed = 2026L)
  data.frame(head = head, physics = physics, l4 = l4, l5 = l5, form = form,
             gamma = gamma, seed = as.integer(seed), stringsAsFactors = FALSE)

## AMENDMENT 1 (PROTOCOL.md): gamma scales lambda3..lambda6 together, keeping
## the published ratios. gamma = 1 inequality and the no-physics cells were
## fitted before the amendment; their saved models are re-scored, not refitted.
jobs <- if (STAGE == 1L) rbind(
  do.call(rbind, lapply(c("monotone", "integral", "sigmoid"), function(h)
    rbind(job(h, FALSE), job(h, TRUE, 1), job(h, TRUE, 0.1), job(h, TRUE, 0.01),
          job(h, TRUE, 0.001)))),                     # 0.001: amendment 3
  do.call(rbind, lapply(c(1, 0.1, 0.01, 0.001), function(g)
    job("monotone", TRUE, g, "equality")))
) else readRDS(file.path(MOD, "stage2_jobs.rds"))

jobs$id <- with(jobs, sprintf("%s_%s_l4-%g_l5-%g_%s%s_s%d", head,
                              ifelse(physics, "phys", "nophys"), l4, l5,
                              substr(form, 1, 2),
                              ifelse(gamma == 1, "", sprintf("_g%g", gamma)), seed))
stopifnot(!any(duplicated(jobs$id)))
message(sprintf("stage %d: %d jobs", STAGE, nrow(jobs)))

## one result file per job, so several workers can share the list
RES <- file.path(MOD, "results_g"); dir.create(RES, showWarnings = FALSE)
WORKER  <- as.integer(Sys.getenv("PTF_WORKER", "1"))
WORKERS <- as.integer(Sys.getenv("PTF_WORKERS", "1"))

for (k in seq_len(nrow(jobs))) {
  if ((k - 1L) %% WORKERS != WORKER - 1L) next
  j <- jobs[k, ]
  fout <- file.path(RES, paste0(j$id, ".rds"))
  if (file.exists(fout)) { message("skip (done): ", j$id); next }
  message(sprintf("\n=== [%d/%d] %s ===", k, nrow(jobs), j$id))
  L <- norouzi_lambdas("norouzi")
  L$lambda4 <- j$l4; L$lambda5 <- j$l5
  for (nm in paste0("lambda", 3:6)) L[[nm]] <- j$gamma * L[[nm]]
  Sn <- if (j$physics) S_COLLOC else 0L
  mins <- NA_real_
  if (swrc_model_exists(MOD, j$id)) {
    f <- load_swrc_model(MOD, j$id)                  # fitted before amendment 1
  } else {
    t0 <- Sys.time()
    set.seed(j$seed); tensorflow::set_random_seed(j$seed)
    f <- fit_swrc(train_df = tr, x_inputs = X_INPUTS, val_df = va,
                  monotone  = j$head == "monotone",
                  free_head = if (j$head == "integral") "integral" else "sigmoid",
                  lambdas = L, s3_form = j$form,
                  S1 = Sn, S2 = Sn, S3 = Sn, S4 = Sn, s1_dropout = S1_DROPOUT,
                  epochs = EPOCHS, batch_size = 256L, seed = j$seed, verbose = FALSE)
    mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    stopifnot(is.null(f$wet_split_cm))
    save_swrc_model(f, dir = MOD, name = j$id)
    saveRDS(f$history, file.path(RES, paste0("history_", j$id, ".rds_hist")))
  }
  ## every factor this job claims to set, verified on the fit
  stopifnot(is.null(f$s1_dropout) || identical(f$s1_dropout, S1_DROPOUT))
  stopifnot(identical(f$monotone, j$head == "monotone"),
            identical(f$s3_form, j$form))
  for (nm in paste0("lambda", 3:6)) stopifnot(isTRUE(all.equal(f$lambdas[[nm]], L[[nm]])))

  p   <- as.numeric(predict_swrc(f, va))
  row <- cbind(j, as.data.frame(as.list(c(
    score(va$theta_n, p, va$matric_head, tm), audit(f, va), spread_ratio(f, va)))),
    best_epoch = f$best_epoch, minutes = mins)
  saveRDS(row, fout)
  message(sprintf("  %.0f min | val R2 %.4f | within %.4f | spread %.2f | neg %.1f%% | over por %.1f%%",
                  mins, row$R2_pooled, row$R2_within, row$spread_ratio,
                  row$curves_negative, row$curves_over_por))
}
