## tables.R -- the manuscript tables, as CSV, from the same cache as the
## figures. Numbers in the text should be read from these files.
C <- readRDS("cache.rds")
dir.create("tables", showWarnings = FALSE)
f3 <- function(x) round(x, 3)

cfg <- function(head, physics, gamma, form)
  ifelse(!physics, sprintf("%s, no physics", head),
         sprintf("%s, gamma = %g%s", head, gamma, ifelse(form == "equality", ", S3 equality", "")))

## Table 1 -- stage 1, validation, seed 2026: every configuration as run
v <- C$validation_table; v <- v[v$seed == 2026, ]
v$degenerate <- v$curves_flat >= 1 | !(v$spread_ratio >= 0.5)
t1 <- data.frame(configuration = cfg(v$head, v$physics, v$gamma, v$form),
  R2_pooled = f3(v$R2_pooled), R2_within = f3(v$R2_within), spread_ratio = f3(v$spread_ratio),
  degenerate = v$degenerate, curves_negative_pct = round(v$curves_negative, 1),
  max_negative = f3(v$max_negative), curves_over_porosity_pct = round(v$curves_over_por, 1),
  best_epoch = v$best_epoch)
t1 <- t1[order(sub(",.*", "", t1$configuration), -t1$R2_within), ]
write.csv(t1, "tables/table1_stage1_validation.csv", row.names = FALSE)

## Table 1b -- the five fits repeated with the 300-epoch cap (amendment 2)
o <- C$validation_ep80; o <- o[o$seed == 2026, ]
re <- v[v$id %in% o$id & v$best_epoch + 25 > 0, ]
re <- re[match(o$id, re$id), ]; keep <- o$best_epoch + 25 > 80
t1b <- data.frame(configuration = cfg(o$head, o$physics, o$gamma, o$form)[keep],
  R2_within_80 = f3(o$R2_within[keep]), R2_within_300 = f3(re$R2_within[keep]),
  best_epoch_80 = o$best_epoch[keep], best_epoch_300 = re$best_epoch[keep])
write.csv(t1b, "tables/table1b_epoch_cap.csv", row.names = FALSE)

## Table 2 -- validation over seeds (stage 2 configurations)
s <- C$seed_summary$summary; p <- C$seed_summary$paired
t2 <- data.frame(configuration = s$cfg, seeds = s$n_seeds, degenerate = s$n_degenerate,
  R2_within_mean = f3(s$R2_within_mean), R2_within_sd = f3(s$R2_within_sd),
  max_negative_mean = f3(s$max_negative_mean),
  curves_over_porosity_mean = round(s$curves_over_por_mean, 1))
t2$paired_diff_vs_no_physics <- p$d_within[match(t2$configuration, p$cfg)]
write.csv(t2, "tables/table2_validation_seeds.csv", row.names = FALSE)

## Table 3 -- test, mean and SD over seeds, with the dense-curve audit
tt <- C$test$table
tt$cfg <- sub("_s20[0-9]{2}$", "", tt$model)
num <- c("R2_pooled", "R2_within", "RMSE", "Bias", "curves_negative", "max_negative",
         "curves_over_por", "max_over_por")
ag <- do.call(rbind, lapply(split(tt, tt$cfg), function(z) {
  out <- data.frame(configuration = z$cfg[1], seeds = sum(!is.na(z$seed)))
  for (k in num) { out[[k]] <- mean(z[[k]]); out[[paste0(k, "_sd")]] <- if (nrow(z) > 1) sd(z[[k]]) else NA }
  out$R2_lo <- if (nrow(z) == 1) z$R2_lo else NA; out$R2_hi <- if (nrow(z) == 1) z$R2_hi else NA
  out }))
ra <- C$rosetta_audit                                    # same audit as the networks (r05)
i <- match(ra$model, ag$configuration)
ag[i, c("curves_negative", "max_negative", "curves_over_por", "max_over_por")] <-
  ra[, c("curves_negative", "max_negative", "curves_over_por", "max_over_por")]
ag[, -1] <- lapply(ag[, -1], function(x) if (is.numeric(x)) round(x, 3) else x)
lbl <- function(x) { x <- sub("_l4-1000_l5-1000", "", x)
  x <- sub("^(\\w+?)_nophys_in$", "\\1, no physics", x)
  x <- sub("^(\\w+?)_phys_in$", "\\1, gamma = 1 (published)", x)
  x <- sub("^(\\w+?)_phys_in_g(.+)$", "\\1, gamma = \\2", x)
  x <- sub("^(\\w+?)_phys_eq_g(.+)$", "\\1, gamma = \\2, S3 equality", x)
  sub("^Rosetta(\\d)_H(\\d)$", "Rosetta \\1 (H\\2)", x) }
ag$configuration <- lbl(ag$configuration)
ag <- ag[order(-ag$R2_pooled), ]
write.csv(ag, "tables/table3_test.csv", row.names = FALSE)

## Table 4 -- ablation (validation). Amendment 3b: seeds 2026-2028, cap 300
## epochs, early stopping as in r02; beside it the first, one-seed 30-epoch run.
a  <- C$ablation_v2$summary
a0 <- C$ablation[match(a$cell, C$ablation$cell), ]
stopifnot(identical(a0$cell, a$cell), all(a$n_seeds == 3L))
write.csv(data.frame(cell = a$cell, lambda3 = a$l3, lambda6 = a$l6, data_x10 = a$data10,
                     n_seeds = a$n_seeds, n_collapsed = a$n_collapsed,
                     n_degenerate = a$n_degenerate,
                     R2_within_mean = round(a$R2_within_mean, 4),
                     R2_within_sd = round(a$R2_within_sd, 4),
                     R2_pooled_mean = round(a$R2_pooled_mean, 4),
                     sd_between_soils_mean = round(a$sd_soils_mean, 4),
                     sd_between_soils_min = round(tapply(C$ablation_v2$per_fit$sd_soils,
                       C$ablation_v2$per_fit$cell, min)[a$cell], 4),
                     sd_between_soils_max = round(tapply(C$ablation_v2$per_fit$sd_soils,
                       C$ablation_v2$per_fit$cell, max)[a$cell], 4),
                     spread_ratio_mean = round(a$spread_ratio_mean, 3),
                     best_epoch_mean = round(a$best_epoch_mean, 1),
                     R2_within_30ep = round(a0$R2_within, 4),
                     sd_between_soils_30ep = round(a0$sd_soils, 4)),
          "tables/table4_ablation.csv", row.names = FALSE)

for (f in list.files("tables", full.names = TRUE)) { cat("\n==", f, "\n"); print(read.csv(f)) }
