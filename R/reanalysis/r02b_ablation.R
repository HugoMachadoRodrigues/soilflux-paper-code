## r02b_ablation.R -- why do the physics fits collapse? (diagnostic, 30/11)
##
## Stage 1 showed every physics fit predicting one curve for all soils (spread
## across soils ~0, 85-90% dead units in conv2), whatever lambda4/lambda5.
## This ablation switches terms off one at a time, monotone head, 30 epochs,
## TRAIN only, scored on VALIDATION. Test is never read. It is a diagnostic of
## the training method, not a model-selection step.
source("_common.R")
S <- load_sets(); tr <- S$train; va <- S$validation; rm(S)
tm  <- train_means(tr)
ABL <- file.path(MOD, "ablation"); dir.create(ABL, showWarnings = FALSE)
CELL <- Sys.getenv("PTF_CELL", "")                  # run one cell per process
OUT <- file.path(ABL, if (nzchar(CELL)) paste0("ablation_", CELL, ".rds")
                      else "ablation_results.rds")

cells <- list(
  all_on   = list(l3 = 1, l6 = 1, data10 = FALSE),
  no_S1    = list(l3 = 0, l6 = 1, data10 = FALSE),
  no_S4    = list(l3 = 1, l6 = 0, data10 = FALSE),
  S2S3     = list(l3 = 0, l6 = 0, data10 = FALSE),
  data10x  = list(l3 = 1, l6 = 1, data10 = TRUE))

## spread of predictions across validation soils at pF 2.5 (0 = collapsed)
u  <- va[!duplicated(paste(va$PEDON_ID, va$depth)), ]
nd <- u; nd$matric_head <- 10^2.5

if (nzchar(CELL)) cells <- cells[CELL]
stopifnot(length(cells) > 0, !anyNA(names(cells)))
done <- if (file.exists(OUT)) readRDS(OUT) else NULL
for (nm in names(cells)) {
  if (!is.null(done) && nm %in% done$cell) next
  c0 <- cells[[nm]]; message("\n=== ", nm, " ===")
  L <- norouzi_lambdas("norouzi"); L$lambda3 <- c0$l3; L$lambda6 <- c0$l6
  if (c0$data10) L$lambda_wet <- 10              # all points wet -> 10 x MSE
  t0 <- Sys.time(); set.seed(2026); tensorflow::set_random_seed(2026)
  f <- fit_swrc(train_df = tr, x_inputs = X_INPUTS, val_df = va,
                monotone = TRUE, lambdas = L,
                wet_split_cm = if (c0$data10) 1e9 else NULL,
                S1 = S_COLLOC, S2 = S_COLLOC, S3 = S_COLLOC, S4 = S_COLLOC,
                epochs = 30L, batch_size = 256L, seed = 2026L, verbose = FALSE)
  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  save_swrc_model(f, dir = ABL, name = nm)
  p   <- as.numeric(predict_swrc(f, va))
  row <- data.frame(cell = nm, l3 = c0$l3, l6 = c0$l6, data10 = c0$data10,
                    as.list(c(score(va$theta_n, p, va$matric_head, tm), audit(f, va))),
                    sd_soils = sd(as.numeric(predict_swrc(f, nd))),
                    best_epoch = f$best_epoch, minutes = mins)
  done <- rbind(done, row); saveRDS(done, OUT)
  message(sprintf("  %.0f min | R2 %.3f | within %.3f | sd across soils %.3f | best ep %d",
                  mins, row$R2_pooled, row$R2_within, row$sd_soils, row$best_epoch))
}
