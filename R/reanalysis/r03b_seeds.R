## r03b_seeds.R -- summarise the stage-2 configurations over seeds 2026-2028,
## on VALIDATION only. Reads no test data. Run after r03_select.R.
source("_common.R")
v <- val_table()      # every finished fit, stage 2 included
jobs <- readRDS(file.path(MOD, "stage2_jobs.rds"))
## amendment 3a: cells selected before the gamma grid was extended stay in the
## summary beside any newly selected cell
pre_a3 <- file.path(MOD, "pre_a3", "stage2_jobs.rds")
if (file.exists(pre_a3)) jobs <- unique(rbind(jobs, readRDS(pre_a3)))
key <- function(d) paste(d$head, d$physics, d$l4, d$l5, d$form, d$gamma)
v <- v[key(v) %in% key(jobs), ]
v$degenerate <- v$curves_flat >= 1 | !(v$spread_ratio >= 0.5)
v$cfg <- with(v, sprintf("%s %s%s", head,
  ifelse(physics, sprintf("gamma=%g", gamma), "no physics"),
  ifelse(form == "equality", " (S3 equality)", "")))

m <- c("R2_pooled", "R2_within", "spread_ratio", "curves_negative",
       "max_negative", "curves_over_por", "best_epoch")
s <- do.call(rbind, lapply(split(v, v$cfg), function(z) {
  out <- data.frame(cfg = z$cfg[1], n_seeds = nrow(z),
                    seeds = paste(sort(z$seed), collapse = ","),
                    n_degenerate = sum(z$degenerate))
  for (k in m) { out[[paste0(k, "_mean")]] <- mean(z[[k]])
                 out[[paste0(k, "_sd")]]   <- if (nrow(z) > 1) sd(z[[k]]) else NA }
  out
}))

## paired difference in within-suction R2 against the same head without
## physics, seed by seed
ref <- v[!v$physics, c("head", "seed", "R2_within", "max_negative")]
names(ref)[3:4] <- c("ref_within", "ref_maxneg")
p <- merge(v[v$physics, ], ref, by = c("head", "seed"))
p$d_within <- p$R2_within - p$ref_within
p$d_maxneg <- p$max_negative - p$ref_maxneg
d <- do.call(rbind, lapply(split(p, p$cfg), function(z) data.frame(
  cfg = z$cfg[1], n = nrow(z),
  d_within = paste(sprintf("%+.3f", z$d_within[order(z$seed)]), collapse = " "),
  d_within_mean = mean(z$d_within),
  d_maxneg_mean = mean(z$d_maxneg))))

saveRDS(list(per_fit = v, summary = s, paired = d), file.path(MOD, "seed_summary.rds"))
options(width = 200)
print(s[, c("cfg", "n_seeds", "n_degenerate", "R2_pooled_mean", "R2_within_mean",
            "R2_within_sd", "spread_ratio_mean", "max_negative_mean",
            "curves_over_por_mean", "best_epoch_mean")], digits = 3, row.names = FALSE)
cat("\nPaired difference vs same head without physics (validation, within-suction R2)\n")
print(d, digits = 3, row.names = FALSE)
