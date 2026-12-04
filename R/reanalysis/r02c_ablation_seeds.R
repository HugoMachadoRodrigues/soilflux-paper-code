## r02c_ablation_seeds.R -- the ablation of r02b, repeated under the training
## regime of every other fit (PROTOCOL.md, amendment 3b).
##
## r02b ran each cell once (seed 2026) for 30 epochs. Here every cell is fitted
## at seeds 2026, 2027 and 2028 with the cap and early stopping of r02 (EPOCHS
## from _common.R, validation every 5 epochs, patience 5 checks, best weights
## restored). TRAIN only, scored on VALIDATION; the test partition is never
## read. A diagnostic of the training method, not a selection step.
##
## One result file per (cell, seed), so several workers can share the list:
##   PTF_WORKER=1 PTF_WORKERS=2 Rscript r02c_ablation_seeds.R
source("_common.R")
S <- load_sets(); tr <- S$train; va <- S$validation; rm(S)
tm  <- train_means(tr)
ABL <- file.path(MOD, "ablation_v2"); dir.create(ABL, showWarnings = FALSE)

cells <- list(                       # identical to r02b
  all_on   = list(l3 = 1, l6 = 1, data10 = FALSE),
  no_S1    = list(l3 = 0, l6 = 1, data10 = FALSE),
  no_S4    = list(l3 = 1, l6 = 0, data10 = FALSE),
  S2S3     = list(l3 = 0, l6 = 0, data10 = FALSE),
  data10x  = list(l3 = 1, l6 = 1, data10 = TRUE))
SEEDS <- c(2026L, 2027L, 2028L)
jobs  <- expand.grid(cell = names(cells), seed = SEEDS, stringsAsFactors = FALSE)
jobs  <- jobs[order(jobs$seed, match(jobs$cell, names(cells))), ]

## spread of predictions across validation soils at pF 2.5 (0 = collapsed)
u  <- va[!duplicated(paste(va$PEDON_ID, va$depth)), ]
nd <- u; nd$matric_head <- 10^2.5

WORKER  <- as.integer(Sys.getenv("PTF_WORKER", "1"))
WORKERS <- as.integer(Sys.getenv("PTF_WORKERS", "1"))
for (k in seq_len(nrow(jobs))) {
  if ((k - 1L) %% WORKERS != WORKER - 1L) next
  nm <- jobs$cell[k]; sd0 <- jobs$seed[k]; id <- sprintf("%s_s%d", nm, sd0)
  fout <- file.path(ABL, paste0(id, ".rds"))
  if (file.exists(fout)) { message("skip (done): ", id); next }
  c0 <- cells[[nm]]; message(sprintf("\n=== [%d/%d] %s ===", k, nrow(jobs), id))
  L <- norouzi_lambdas("norouzi"); L$lambda3 <- c0$l3; L$lambda6 <- c0$l6
  if (c0$data10) L$lambda_wet <- 10              # all points wet -> 10 x MSE
  t0 <- Sys.time(); set.seed(sd0); tensorflow::set_random_seed(sd0)
  f <- fit_swrc(train_df = tr, x_inputs = X_INPUTS, val_df = va,
                monotone = TRUE, lambdas = L,
                wet_split_cm = if (c0$data10) 1e9 else NULL,
                S1 = S_COLLOC, S2 = S_COLLOC, S3 = S_COLLOC, S4 = S_COLLOC,
                s1_dropout = S1_DROPOUT,
                epochs = EPOCHS, batch_size = 256L, seed = sd0, verbose = FALSE)
  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  save_swrc_model(f, dir = ABL, name = id)
  saveRDS(f$history, file.path(ABL, paste0("history_", id, ".rds_hist")))
  p   <- as.numeric(predict_swrc(f, va))
  row <- data.frame(cell = nm, seed = sd0, l3 = c0$l3, l6 = c0$l6, data10 = c0$data10,
                    as.list(c(score(va$theta_n, p, va$matric_head, tm), audit(f, va),
                              spread_ratio(f, va))),
                    sd_soils = sd(as.numeric(predict_swrc(f, nd))),
                    best_epoch = f$best_epoch, minutes = mins)
  saveRDS(row, fout)
  message(sprintf("  %.0f min | R2 %.3f | within %.3f | sd across soils %.3f | best ep %d",
                  mins, row$R2_pooled, row$R2_within, row$sd_soils, row$best_epoch))
}
