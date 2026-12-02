## r05_rosetta_audit.R -- the physical audit of Rosetta on the SAME terms as
## the fitted models: the same test horizons (r04's common set), the same pF
## grid (-2 to 7.6, 200 points) and the same thresholds as audit() in
## _common.R. r04 audited Rosetta by its parameters (theta_s > 1.05 porosity,
## theta_r < 0), which is not the same quantity as the dense-curve audit of the
## networks, so the two could not be put side by side.
##
## Run after r04. Reads the test partition for texture, bulk density and
## porosity only; scores nothing new and chooses nothing. Rosetta parameters
## come from the USDA ROSETTA web API (soilDB::ROSETTA) and are saved, so the
## figures do not call the API again.
source("_common.R")
suppressPackageStartupMessages(library(soilDB))
S  <- load_sets(); te <- S$test; rm(S)
tr <- readRDS(file.path(MOD, "test_results.rds"))
te <- te[te$labsampnum %in% tr$common_labsampnum, ]
cu <- te[!duplicated(te$labsampnum), c("labsampnum", "sand", "silt", "clay", "bd_gcm3", "porosity")]
stopifnot(nrow(cu) == length(tr$common_labsampnum))

PF_GRID <- seq(-2, 7.6, length.out = 200L)        # = fit$pf_left .. fit$pf_right
vg <- function(h, tr_, ts_, la, ln) { a <- 10^la; n <- 10^ln; m <- 1 - 1/n
                                      tr_ + (ts_ - tr_) / (1 + (a * h)^n)^m }
pars <- list(); rows <- list()
for (ver in c("3", "1")) for (lev in c("H2", "H3")) {
  nm   <- paste0("Rosetta", ver, "_", lev)
  vars <- if (lev == "H2") c("sand", "silt", "clay") else c("sand", "silt", "clay", "bd_gcm3")
  r <- ROSETTA(as.data.frame(cu[, c("labsampnum", vars)]), vars = vars, v = ver, est.type = "log")
  r$labsampnum <- cu$labsampnum
  stopifnot(all(is.finite(r$theta_s) & is.finite(r$alpha) & is.finite(r$npar)))
  pars[[nm]] <- r[, c("labsampnum", "theta_r", "theta_s", "alpha", "npar")]
  th <- t(vapply(seq_len(nrow(r)), function(i)
          vg(10^PF_GRID, r$theta_r[i], r$theta_s[i], r$alpha[i], r$npar[i]),
          numeric(length(PF_GRID))))                 # rows: curves, cols: pF
  por  <- cu$porosity
  neg  <- th < -1e-3; ovr <- th > por * 1.05
  rise <- apply(th, 1, function(t) max(c(0, diff(t))))
  rows[[nm]] <- data.frame(model = nm, n_curves = nrow(th),
    curves_negative = 100 * mean(rowSums(neg) > 0), points_negative = 100 * mean(neg),
    max_negative = max(0, -min(th)),
    curves_over_por = 100 * mean(rowSums(ovr) > 0), points_over_por = 100 * mean(ovr),
    max_over_por = max(0, max(th - por)),
    curves_non_monotone = 100 * mean(rise > 1e-4), max_rise = max(rise),
    curves_flat = 100 * mean(apply(th, 1, function(t) diff(range(t)) < 1e-4)))
}
rows <- do.call(rbind, rows); rownames(rows) <- NULL
saveRDS(list(audit = rows, params = pars, pf_grid = PF_GRID),
        file.path(MOD, "rosetta_audit.rds"))
print(rows, digits = 3)
