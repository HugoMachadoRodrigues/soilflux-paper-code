## r03c_ablation_summary.R -- the ablation of amendment 3b, summarised over
## seeds 2026-2028 (validation only; reads no test data). Run after
## r02c_ablation_seeds.R has finished every (cell, seed).
##
## A fit is called collapsed when its predictions at pF 2.5 barely vary between
## validation soils (SD < 0.01 m3 m-3), the threshold drawn in Figure 4a since
## the first ablation, and, as in r03, degenerate when its spread ratio is
## below 0.5. Both are reported; neither selects anything.
source("_common.R")
ABL <- file.path(MOD, "ablation_v2")
CELLS <- c("all_on", "no_S1", "no_S4", "S2S3", "data10x")
SEEDS <- c(2026L, 2027L, 2028L)
want  <- sprintf("%s_s%d.rds", rep(CELLS, each = 3), SEEDS)
miss  <- want[!file.exists(file.path(ABL, want))]
if (length(miss)) stop(length(miss), " ablation fit(s) not finished, e.g. ", miss[1], call. = FALSE)

per <- do.call(rbind, lapply(file.path(ABL, want), readRDS))
per$collapsed  <- per$sd_soils < 0.01
per$degenerate <- per$curves_flat >= 1 | !(per$spread_ratio >= 0.5)

m <- c("R2_pooled", "R2_within", "sd_soils", "spread_ratio", "curves_over_por", "best_epoch")
sm <- do.call(rbind, lapply(split(per, factor(per$cell, CELLS)), function(z) {
  o <- data.frame(cell = z$cell[1], l3 = z$l3[1], l6 = z$l6[1], data10 = z$data10[1],
                  n_seeds = nrow(z), n_collapsed = sum(z$collapsed),
                  n_degenerate = sum(z$degenerate))
  for (k in m) { o[[paste0(k, "_mean")]] <- mean(z[[k]]); o[[paste0(k, "_sd")]] <- sd(z[[k]]) }
  o }))
rownames(sm) <- NULL

saveRDS(list(per_fit = per, summary = sm), file.path(MOD, "ablation_v2_summary.rds"))
options(width = 200)
print(per[order(match(per$cell, CELLS), per$seed),
          c("cell", "seed", "R2_within", "sd_soils", "spread_ratio", "best_epoch", "collapsed")],
      digits = 3, row.names = FALSE)
cat("\n"); print(sm[, c("cell", "n_collapsed", "n_degenerate", "R2_within_mean", "R2_within_sd",
                        "sd_soils_mean", "spread_ratio_mean", "best_epoch_mean")],
                 digits = 3, row.names = FALSE)
