## r08_ncss_checks.R -- checks on the NCSS data and on the scored test fits
## asked for by the pre-submission review. Nothing is fitted or selected.
##
## Part A (data only): which source supplied organic carbon and bulk density in
## the 2,347 primary horizons; how many retention values the porosity ceiling
## blanked, per suction, and how that count moves with the tolerance (x1.00,
## x1.05, x1.10) and with a fixed particle density of 2.65 g cm-3.
## Part B (fits r04 scored, test partition, the same common records):
##  * the share of curves with AT LEAST ONE violation (theta < -0.001 or
##    theta > 1.05 x porosity) on the 200-point grid pF -2..7.6, per seed, and
##    the share restricted to the measured range (pF <= 4.2);
##  * the largest negative value and the largest excess over porosity, as
##    global extremes over seeds (r04 reports per-fit maxima, Table 5 their mean);
##  * RMSE, bias, observations and pedons per suction;
##  * the test horizons excluded for moderate reversals (0.02 < max rise <=
##    0.10, pedons already in test), scored with the fits frozen.
source("_common.R")

## ---------------------------------------------------------------- part A
w <- readRDS(file.path(B, "ldm_wide.rds"))
p <- w[w$max_rise <= MONO_TOL, ]
gcols <- c("water_retention_6_hundredths", "water_retention_10th_bar",
           "water_retention_third_bar", "water_retention_1_bar",
           "water_retention_2_bar", "water_retention_5_bar_sieve",
           "water_retention_15_bar")
blank <- function(d, por, tol) vapply(gcols, function(g) {
  th <- d[[g]] / 100 * d$rho_b; sum(!is.na(th) & (th <= 0 | th > por * tol)) }, 1)
## The blanking sensitivity is counted on the population r01 blanks: the
## horizons that passed every filter before the porosity ceiling (quality
## control and the United States scope), i.e. before horizons left with fewer
## than five suctions are dropped. ldm_wide.rds is saved after that drop, so
## counting on it would mix two populations. The filters of r01 are re-applied
## to ldm_raw.rds; the scope is applied through the coordinates (the nine
## non-US pedons are the Ghana and Mexico ones), and the result is checked
## against the horizon count and the blanked count r01 logged.
r0 <- readRDS(file.path(B, "ldm_raw.rds"))
r0$rho_b <- ifelse(!is.na(r0$bulk_density_third_bar), r0$bulk_density_third_bar,
                   r0$bulk_density_oven_dry)
r0$oc <- ifelse(!is.na(r0$estimated_organic_carbon), r0$estimated_organic_carbon,
         ifelse(!is.na(r0$organic_carbon_walkley_black), r0$organic_carbon_walkley_black,
                r0$total_carbon_ncs))
r0 <- r0[!is.na(r0$rho_b) & r0$rho_b > 0.1 & r0$rho_b < 2.4 &
         !is.na(r0$clay_total) & !is.na(r0$silt_total) & !is.na(r0$sand_total) &
         abs(r0$clay_total + r0$silt_total + r0$sand_total - 100) < 2 &
         !is.na(r0$oc) & r0$oc >= 0 &
         !is.na(r0$hzn_top) & !is.na(r0$hzn_bot) & r0$hzn_bot > r0$hzn_top, ]
r0 <- r0[!(sub(":.*", "", maps::map.where("world", r0$lon, r0$lat)) %in% c("Ghana", "Mexico")), ]
om0 <- pmin(100, 1.724 * r0$oc)
r0$porosity <- 1 - r0$rho_b / (100 / (om0 / 1.40 + (100 - om0) / 2.65))
rep_txt <- readLines(file.path(B, "ldm_report.txt"))
n_logged <- as.integer(sub(".*blanked ([0-9]+) measurements.*", "\\1",
                           grep("blanked [0-9]+ measurements", rep_txt, value = TRUE)))
n_hz_logged <- as.integer(sub(".*-> +([0-9]+) horizons.*", "\\1",
                              grep("NASIS country is the United States", rep_txt, value = TRUE)))
stopifnot(nrow(r0) == n_hz_logged, sum(blank(r0, r0$porosity, 1.05)) == n_logged)
A <- list(
  horizons = nrow(p), pedons = length(unique(p$pedon_key)),
  oc_source = table(factor(p$oc_source, c("estimated", "walkley_black", "total_carbon_ncs"))),
  bd_third_bar = sum(!is.na(p$bulk_density_third_bar)),
  bd_oven_dry_fallback = sum(is.na(p$bulk_density_third_bar)),
  blank_population = c(horizons = nrow(r0), pedons = length(unique(r0$pedon_key)),
                       measurements = sum(vapply(gcols, function(g) sum(!is.na(r0[[g]])), 1))),
  blanked = rbind(`x1.00` = blank(r0, r0$porosity, 1), `x1.05` = blank(r0, r0$porosity, 1.05),
                  `x1.10` = blank(r0, r0$porosity, 1.10),
                  `rho_s 2.65, x1.05` = blank(r0, 1 - r0$rho_b / 2.65, 1.05)))

## ---------------------------------------------------------------- part B
S  <- load_sets(); tr <- S$train; te <- S$test; rm(S)
tt <- readRDS(file.path(MOD, "test_results.rds"))
te_c <- te[te$labsampnum %in% tt$common_labsampnum, ]
stopifnot(nrow(te_c) == tt$n_obs)
ids <- names(tt$predictions)[!grepl("^Rosetta", names(tt$predictions))]
cfg <- function(id) sub("_s20[0-9]{2}$", "", id)

curves <- te_c[!duplicated(te_c$labsampnum), ]; curves$Depth_label <- curves$depth
pfg <- seq(-2, 7.6, length.out = 200L)
viol <- do.call(rbind, lapply(ids, function(id) {
  f  <- load_swrc_model(dir = MOD, name = id)
  th <- vapply(pfg, function(q) as.numeric(predict_swrc(f, curves, pf = rep(q, nrow(curves)))),
               numeric(nrow(curves)))
  neg <- th < -1e-3; ovr <- th > curves$porosity * 1.05; meas <- pfg <= 4.2
  data.frame(model = id, cfg = cfg(id),
             any_violation = 100 * mean(rowSums(neg | ovr) > 0),
             any_violation_measured = 100 * mean(rowSums((neg | ovr)[, meas, drop = FALSE]) > 0),
             negative = 100 * mean(rowSums(neg) > 0),
             over_por = 100 * mean(rowSums(ovr) > 0),
             most_negative = min(th), largest_excess = max(th - curves$porosity))
}))
glob <- do.call(rbind, lapply(split(viol, viol$cfg), function(z) data.frame(
  cfg = z$cfg[1], n_seeds = nrow(z),
  any_violation_mean = mean(z$any_violation), any_violation_range = paste(sprintf("%.1f", range(z$any_violation)), collapse = "-"),
  any_violation_measured_mean = mean(z$any_violation_measured),
  most_negative_global = min(z$most_negative), largest_excess_global = max(z$largest_excess))))

## per suction
per_suction <- do.call(rbind, lapply(names(tt$predictions), function(id) {
  q <- tt$predictions[[id]]
  do.call(rbind, lapply(split(seq_len(nrow(te_c)), te_c$matric_head), function(i) data.frame(
    model = id, cfg = cfg(id), head_cm = te_c$matric_head[i[1]], pF = log10(te_c$matric_head[i[1]]),
    n = length(i), pedons = length(unique(te_c$PEDON_ID[i])),
    RMSE = sqrt(mean((q[i] - te_c$theta_n[i])^2)), bias = mean(q[i] - te_c$theta_n[i]))))
}))

## excluded test horizons (moderate reversals), frozen fits
long  <- readRDS(file.path(B, "ldm_long.rds")); split <- readRDS(file.path(B, "ldm_split.rds"))
long$depth_label <- sprintf("%g-%g", long$hzn_top, long$hzn_bot)
dat <- suppressMessages(prepare_swrc_data(long,
  x_cols = c(PEDON_ID = "pedon_key", sand = "sand", silt = "silt", clay = "clay", soc = "oc",
             bd = "bd", matric_head = "matric_head", water_content = "theta", depth = "depth_label"),
  depth_col = "depth_label", fix_bd = FALSE, fix_theta = FALSE))
dat$set <- split$set[match(dat$PEDON_ID, split$pedon_key)]; dat$max_rise <- long$max_rise
ex <- dat[dat$set == "test" & dat$max_rise > MONO_TOL & dat$max_rise <= 0.10, ]
excluded <- do.call(rbind, lapply(ids, function(id) {
  f <- load_swrc_model(dir = MOD, name = id); q <- as.numeric(predict_swrc(f, ex))
  data.frame(model = id, cfg = cfg(id), n_obs = nrow(ex),
             horizons = length(unique(paste(ex$PEDON_ID, ex$depth))),
             t(score(ex$theta_n, q, ex$matric_head, train_means(tr))))
}))

out <- list(data = A, violations = viol, violations_global = glob,
            per_suction = per_suction, excluded = excluded)
saveRDS(out, file.path(MOD, "ncss_checks.rds"))
options(width = 220)
print(A)
print(glob, digits = 3, row.names = FALSE)
ps <- aggregate(cbind(RMSE, bias) ~ cfg + pF + n + pedons, per_suction, mean)
print(ps[order(ps$cfg, ps$pF), ], digits = 3, row.names = FALSE)
ea <- aggregate(cbind(R2_pooled, RMSE, Bias) ~ cfg + n_obs + horizons, excluded, mean)
print(ea, digits = 3, row.names = FALSE)
