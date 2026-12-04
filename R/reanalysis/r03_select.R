## r03_select.R -- apply the selection rules of PROTOCOL.md to the VALIDATION
## table, and write the stage-2 job list. Reads no test data.
source("_common.R")
v  <- val_table()
saveRDS(v, file.path(MOD, "validation_results_g.rds"))   # a record; no script reads it back
v  <- v[v$seed == 2026L, ]
stopifnot(nrow(v) == 19L, !anyDuplicated(v$id))      # amended stage 1 + the 4 gamma = 0.001 cells (amendment 3a)
v$degenerate <- v$curves_flat >= 1 | !(v$spread_ratio >= 0.5)
pick <- function(z) { z <- z[!z$degenerate, ]; if (!nrow(z)) NULL else z[which.max(z$R2_within), ] }

## amendment 1: gamma per head, inequality form
heads <- c("monotone", "integral", "sigmoid")
lam <- lapply(heads, function(h)
  pick(v[v$head == h & v$physics & v$form == "inequality", ]))
names(lam) <- heads

## S3 form, monotone head, each form at its own gamma
s3 <- lapply(c("inequality", "equality"), function(fm)
  pick(v[v$head == "monotone" & v$physics & v$form == fm, ]))
names(s3) <- c("inequality", "equality")
rec <- if (is.null(s3$equality) && is.null(s3$inequality)) "none" else
  if (is.null(s3$equality)) "inequality" else if (is.null(s3$inequality)) "equality" else {
  a <- s3$inequality; b <- s3$equality
  lo <- if (b$mean_abs_theta76 < a$mean_abs_theta76) "equality" else "inequality"
  hi <- if (b$R2_pooled > a$R2_pooled) "equality" else "inequality"
  if (abs(a$R2_pooled - b$R2_pooled) > 0.01 && lo != hi) hi else lo
}

sel <- list(lambda = lam, s3 = s3, s3_recommended = rec)
saveRDS(sel, file.path(MOD, "selection.rds"))
for (h in names(lam)) message(sprintf("gamma* %-9s %s", h,
  if (is.null(lam[[h]])) "none (all degenerate)" else sprintf("%g%s (val within %.4f, pooled %.4f)", lam[[h]]$gamma,
    if (lam[[h]]$gamma == min(v$gamma)) " [EDGE OF GRID]" else "", lam[[h]]$R2_within, lam[[h]]$R2_pooled)))
for (fm in names(s3)) message(sprintf("S3 %-10s gamma* %s", fm,
  if (is.null(s3[[fm]])) "none" else sprintf("%g  (val within %.4f, mean|theta(7.6)| %.4f)",
     s3[[fm]]$gamma, s3[[fm]]$R2_within, s3[[fm]]$mean_abs_theta76)))
message("S3 recommended form: ", rec)

## rule 4: stage-2 jobs
## amendment 4: gamma = 0.01 and 0.001 are replicated whatever is selected,
## so the cells scored on test are fixed before any fit is seen
core <- v[v$gamma %in% c(1, 0.01, 0.001) & v$form == "inequality" &
          v$head %in% c("monotone", "integral"), c("head","physics","l4","l5","form","gamma")]
chosen <- do.call(rbind, c(lapply(Filter(Negate(is.null), lam[c("monotone", "integral")]), `[`, c("head","physics","l4","l5","form","gamma")),
                           lapply(Filter(Negate(is.null), s3),  `[`, c("head","physics","l4","l5","form","gamma"))))
base <- unique(rbind(core, chosen))
jobs <- do.call(rbind, lapply(c(2027L, 2028L), function(s) transform(base, seed = s)))
rownames(jobs) <- NULL
saveRDS(jobs, file.path(MOD, "stage2_jobs.rds"))
message(sprintf("stage 2: %d configurations x 2 seeds = %d fits", nrow(base), nrow(jobs)))
