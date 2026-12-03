## r06_dry_end.R -- external check of the dry end (PROTOCOL.md, amendment 3c).
##
## The Lab Data Mart has no measurement drier than pF 4.18, so nothing in r01-
## r05 compares a predicted dry end with data. This script evaluates the fitted
## models, as fitted, on an independent dataset with dewpoint (WP4C)
## measurements up to pF 6.3:
##
##   Hohenbrink, T. L., et al. (2023): Soil hydraulic characteristics in a wide
##   range of saturation and soil properties. GFZ Data Services.
##   https://doi.org/10.5880/fidgeo.2023.012  -- licence CC BY 4.0.
##
## The archive is retrieved at run time from GFZ and checked against the
## SHA-256 fixed in the protocol; it is never redistributed. No model is refit,
## recalibrated or selected here. Run after r04 (and after any amendment-3a
## fits). Reads no NCSS test data.
source("_common.R")
suppressPackageStartupMessages(library(soilDB))

## ---- retrieve -----------------------------------------------------------------
URL <- "https://datapub.gfz.de/download/10.5880.FIDGEO.2023.012-Necwzbu/2023-012_Hohenbrink-et-al_DataFiles.7z"
SHA <- "8aa1630dbad70c135f5940ac16b545b805ee2bc7b5f56ed9ca2f5ab64141e68e"
EXT <- file.path(B, "external", "hohenbrink2023"); dir.create(EXT, recursive = TRUE, showWarnings = FALSE)
arc <- file.path(EXT, "DataFiles.7z")
if (!file.exists(arc)) utils::download.file(URL, arc, mode = "wb", quiet = TRUE)
stopifnot(identical(digest::digest(file = arc, algo = "sha256"), SHA))
if (!file.exists(file.path(EXT, "RetMeas.csv")))
  stopifnot(system2("7z", c("e", "-y", shQuote(paste0("-o", EXT)), shQuote(arc)),
                    stdout = FALSE) == 0L)
ret <- utils::read.csv(file.path(EXT, "RetMeas.csv"))
bas <- utils::read.csv(file.path(EXT, "BasicProp.csv"))

## ---- samples and points, exactly as fixed in the protocol ----------------------
need <- c("BD", "Sand_USDA", "Silt_USDA", "Clay_USDA", "Corg")
ok   <- bas$Sample_ID[stats::complete.cases(bas[, need])]
dry  <- ret[ret$MeasType == "WP4" & ret$pF > 4.2 & ret$Sample_ID %in% ok, ]
ids  <- unique(dry$Sample_ID)
smp  <- bas[match(ids, bas$Sample_ID), ]
stopifnot(length(ids) == 429L, nrow(dry) == 1177L)

## predictors in the units of the training data (% mass, g cm-3)
cov_of <- function(sid) {
  b <- smp[match(sid, smp$Sample_ID), ]
  data.frame(sand = b$Sand_USDA, silt = b$Silt_USDA, clay = b$Clay_USDA,
             soc = b$Corg, bd_gcm3 = b$BD)
}
tr <- load_sets()$train
rng <- sapply(X_INPUTS, function(k) range(tr[[k]]))
cv  <- cov_of(ids)
inside <- vapply(X_INPUTS, function(k) all(cv[[k]] >= rng[1, k] & cv[[k]] <= rng[2, k]), TRUE)
message("predictors inside the training range: ", paste(names(inside), inside, collapse = ", "))

## dry-end evaluation points
D <- cbind(data.frame(Sample_ID = dry$Sample_ID, pF = dry$pF, theta = dry$theta), cov_of(dry$Sample_ID))
D$band  <- cut(D$pF, c(4.2, 5, 5.5, 6.3), include.lowest = FALSE)
D$stone <- smp$Stone[match(D$Sample_ID, smp$Sample_ID)]

## transfer reference: HYPROP drying curve at the NCSS suctions up to pF 3.8,
## interpolated linearly in pF inside each sample's measured range only
PF_REF <- log10(sort(unique(tr$matric_head)))            # the NCSS suctions
PF_REF <- PF_REF[PF_REF <= 3.8]
hyp <- ret[ret$MeasType == "HyProp" & ret$Sample_ID %in% ids, ]
W <- do.call(rbind, lapply(split(hyp, hyp$Sample_ID), function(z) {
  z <- z[order(z$pF), ]; z <- z[!duplicated(z$pF), ]
  p <- PF_REF[PF_REF >= min(z$pF) & PF_REF <= max(z$pF)]
  if (!length(p)) return(NULL)
  data.frame(Sample_ID = z$Sample_ID[1], pF = p, theta = stats::approx(z$pF, z$theta, p)$y)
}))
W <- cbind(W, cov_of(W$Sample_ID))
W$stone <- smp$Stone[match(W$Sample_ID, smp$Sample_ID)]
message(sprintf("dry end: %d points on %d samples | wet reference: %d points on %d samples",
                nrow(D), length(unique(D$Sample_ID)), nrow(W), length(unique(W$Sample_ID))))

## ---- predictions ----------------------------------------------------------------
vg <- function(h, tr_, ts_, la, ln) { a <- 10^la; n <- 10^ln; m <- 1 - 1/n
                                      tr_ + (ts_ - tr_) / (1 + (a * h)^n)^m }
ros <- ROSETTA(data.frame(Sample_ID = ids, sand = cv$sand, silt = cv$silt, clay = cv$clay,
                          bd_gcm3 = cv$bd_gcm3),
               vars = c("sand", "silt", "clay", "bd_gcm3"), v = "3", est.type = "log")
ros$Sample_ID <- ids
stopifnot(all(is.finite(ros$theta_s)))
ros_pred <- function(d) { j <- match(d$Sample_ID, ros$Sample_ID)
  vg(10^d$pF, ros$theta_r[j], ros$theta_s[j], ros$alpha[j], ros$npar[j]) }

## every fit r04 scored, plus the cells amendment 3a adds once r03 has selected
## them (they are scored if they exist; nothing is chosen here)
tt  <- readRDS(file.path(MOD, "test_results.rds"))$table
ids_fit <- tt$model[!grepl("^Rosetta", tt$model)]
extra <- list.files(file.path(MOD, "results_g"), pattern = "_g0\\.001_s20[0-9]{2}\\.rds$")
extra <- sub("\\.rds$", "", extra)
extra <- extra[vapply(extra, function(e) swrc_model_exists(MOD, e), TRUE)]
ids_fit <- unique(c(ids_fit, extra))
message(length(ids_fit), " fitted models + Rosetta 3 (H3)")

PD <- list(Rosetta3_H3 = ros_pred(D)); PW <- list(Rosetta3_H3 = ros_pred(W))
for (id in ids_fit) {
  f <- load_swrc_model(dir = MOD, name = id)
  PD[[id]] <- as.numeric(predict_swrc(f, D, pf = D$pF))
  PW[[id]] <- as.numeric(predict_swrc(f, W, pf = W$pF))
}

## ---- metrics -------------------------------------------------------------------
met <- function(o, p) c(n = length(o), bias = mean(p - o), RMSE = sqrt(mean((p - o)^2)),
                        MAE = mean(abs(p - o)),
                        R2 = 1 - sum((o - p)^2) / sum((o - mean(o))^2),
                        pct_below0 = 100 * mean(p < 0))
tab <- function(d, P, set) do.call(rbind, lapply(names(P), function(m) {
  rbind(data.frame(model = m, set = set, band = "all", t(met(d$theta, P[[m]]))),
        if (!is.null(d$band)) do.call(rbind, lapply(levels(d$band), function(b) {
          k <- d$band == b; data.frame(model = m, set = set, band = b, t(met(d$theta[k], P[[m]][k])))
        })))
}))
sub_set <- function(d, P, k) list(d = d[k, , drop = FALSE], P = lapply(P, `[`, k))
kD <- !is.na(D$stone) & D$stone <= 5; kW <- !is.na(W$stone) & W$stone <= 5
s1 <- sub_set(D, PD, kD); s2 <- sub_set(W, PW, kW)
in_rng <- function(d) Reduce(`&`, lapply(X_INPUTS, function(k) d[[k]] >= rng[1, k] & d[[k]] <= rng[2, k]))
s3 <- sub_set(D, PD, in_rng(D))
message(sprintf("samples outside the training range: %d",
                length(unique(D$Sample_ID[!in_rng(D)]))))
res <- rbind(tab(D, PD, "dry_primary"), tab(s1$d, s1$P, "dry_stone<=5"),
             tab(s3$d, s3$P, "dry_inside_range"),
             tab(W, PW, "wet_reference"), tab(s2$d, s2$P, "wet_reference_stone<=5"))

## paired bootstrap over samples: RMSE and bias differences, every pair of models
set.seed(2026)
by_s <- split(seq_len(nrow(D)), D$Sample_ID); NB <- 1000L
boot <- replicate(NB, {
  ix <- unlist(by_s[sample(names(by_s), length(by_s), replace = TRUE)], use.names = FALSE)
  o <- D$theta[ix]
  rbind(RMSE = vapply(PD, function(p) sqrt(mean((p[ix] - o)^2)), 1),
        bias = vapply(PD, function(p) mean(p[ix] - o), 1))
}, simplify = "array")                                   # metric x model x B

saveRDS(list(table = res, boot = boot, dry = D, wet = W, pred_dry = PD, pred_wet = PW,
             rosetta = ros, inside_range = inside,
             outside_ids = unique(D$Sample_ID[!in_rng(D)]), sha256 = SHA, url = URL),
        file.path(MOD, "dry_end_results.rds"))
utils::write.csv(res, file.path(MOD, "dry_end_results.csv"), row.names = FALSE)
message("wrote dry_end_results.{rds,csv}: ", nrow(res), " rows")
