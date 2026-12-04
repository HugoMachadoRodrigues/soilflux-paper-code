## r06b_dry_end_groups.R -- who the 429 external samples are, and whether the
## dry-end comparison of r06 survives grouping by site (pre-submission review).
##
## Reads the predictions r06 saved (dry_end_results.rds) and the metadata of
## Hohenbrink et al. (2023), GFZ Data Services, doi:10.5880/fidgeo.2023.012,
## CC BY 4.0 (MetaData.csv in the archive r06 retrieves and checks). Nothing is
## refit, recalibrated or selected. Adds:
##  * the provenance of the 429 samples: country from the coordinates, sites
##    (distinct coordinates), missing coordinates, ring volume, source;
##  * shared material: samples the archive notes as sharing texture (and C)
##    values, i.e. one composite analysed for several rings, and WP4 pairs
##    (pF, theta) repeated between samples;
##  * clusters = sites joined with shared-material groups (union-find); a
##    paired bootstrap over clusters and an RMSE with equal weight per cluster,
##    beside r06's bootstrap over samples;
##  * the no-physics fits with negative predictions set to zero (a truncated
##    control), so the gain from removing impossible values is separated
##    from the gain in the positive values;
##  * the extremes of the negative predictions over every seed, not means.
source("_common.R")
X   <- readRDS(file.path(MOD, "dry_end_results.rds"))
EXT <- file.path(B, "external", "hohenbrink2023")
meta <- utils::read.csv(file.path(EXT, "MetaData.csv"))
D   <- X$dry; PD <- X$pred_dry
ids <- unique(D$Sample_ID)
m   <- meta[match(ids, meta$Sample_ID), ]
stopifnot(length(ids) == 429L, !anyNA(m$Sample_ID))

## ---- provenance -----------------------------------------------------------------
## Country from the national boundaries of the coordinates (maps "world"), not
## a latitude/longitude box: a box around Germany also takes in Luxembourg.
country <- sub(":.*", "", maps::map.where("world", m$Lon, m$Lat))
country[is.na(m$Lat) | is.na(m$Lon)] <- "no coordinates"
stopifnot(!anyNA(country))
site <- ifelse(is.na(m$Lat) | is.na(m$Lon), paste0("id:", m$Sample_ID),
               sprintf("%.3f,%.3f", m$Lat, m$Lon))
prov <- list(country = table(country), source = table(m$Source),
             volume = table(m$Sample_volume, useNA = "ifany"),
             n_sites = length(unique(site[!grepl("^id:", site)])),
             no_coords = sum(grepl("^id:", site)))

## ---- shared material and clusters -----------------------------------------------
note <- ifelse(is.na(m$Note) | m$Note == "", NA, m$Note)
grp_note <- ifelse(is.na(note), NA, paste0("note:", note))
par <- setNames(ids, ids)
find <- function(x) { while (par[[x]] != x) x <- par[[x]]; x }
join <- function(a, b) { ra <- find(a); rb <- find(b); if (ra != rb) par[[rb]] <<- ra }
for (key in list(site, grp_note)) for (g in split(ids, key)) if (length(g) > 1)
  for (k in g[-1]) join(g[1], k)
cluster <- vapply(ids, find, "")
dup_pairs <- D[duplicated(D[, c("pF", "theta")]) | duplicated(D[, c("pF", "theta")], fromLast = TRUE), ]
shared <- list(samples_with_note = sum(!is.na(note)),
               note_groups = length(unique(na.omit(note))),
               n_clusters = length(unique(cluster)),
               largest_cluster = max(table(cluster)),
               wp4_points_in_repeated_pairs = nrow(dup_pairs),
               wp4_distinct_repeated_pairs = nrow(unique(dup_pairs[, c("pF", "theta")])))
D$cluster <- cluster[D$Sample_ID]

## ---- truncated controls and extremes ----------------------------------------------
nophys <- grep("nophys", names(PD), value = TRUE)
for (k in nophys) PD[[paste0(k, "_trunc0")]] <- pmax(PD[[k]], 0)
rmse <- function(p, o, w = NULL) if (is.null(w)) sqrt(mean((p - o)^2)) else sqrt(sum(w * (p - o)^2) / sum(w))
bands <- c(list(all = rep(TRUE, nrow(D))), split(rep(TRUE, nrow(D)), D$band) |> lapply(function(x) NULL))
bands <- c(list(all = rep(TRUE, nrow(D))),
           setNames(lapply(levels(D$band), function(b) D$band == b), levels(D$band)))
w_cl <- 1 / as.numeric(table(D$cluster)[D$cluster])        # each cluster weighs 1
tab <- do.call(rbind, lapply(names(PD), function(k) do.call(rbind, lapply(names(bands), function(b) {
  i <- bands[[b]]; p <- PD[[k]][i]; o <- D$theta[i]
  data.frame(model = k, band = b, n = sum(i), RMSE = rmse(p, o), bias = mean(p - o),
             RMSE_equal_cluster = rmse(p, o, w_cl[i]), pct_below0 = 100 * mean(p < 0),
             min_pred = min(p))
}))))

## ---- paired bootstrap over clusters (and over samples, as r06) -------------------
boot_over <- function(unit, NB = 1000L, seed = 2026L) {
  set.seed(seed); by <- split(seq_len(nrow(D)), unit)
  replicate(NB, { ix <- unlist(by[sample(names(by), length(by), replace = TRUE)], use.names = FALSE)
    vapply(PD, function(p) rmse(p[ix], D$theta[ix]), 1) })
}
bc <- boot_over(D$cluster); bs <- boot_over(D$Sample_ID)
pair <- function(b, a, ref) { d <- b[a, ] - b[ref, ]
  c(mean = mean(d), lo = unname(stats::quantile(d, 0.025)), hi = unname(stats::quantile(d, 0.975))) }
refs <- nophys[grepl("^monotone", nophys)]
cmp <- do.call(rbind, lapply(setdiff(names(PD), nophys), function(a) {
  s <- regmatches(a, regexpr("s20[0-9]{2}", a))
  ref <- if (length(s)) grep(s, refs, value = TRUE) else refs[grepl("s2026", refs)]
  if (!length(ref) || grepl("^integral|^sigmoid", a)) return(NULL)
  rbind(data.frame(model = a, ref = ref, unit = "sample", t(pair(bs, a, ref))),
        data.frame(model = a, ref = ref, unit = "cluster", t(pair(bc, a, ref))))
}))

out <- list(provenance = prov, shared = shared, cluster = cluster, table = tab,
            paired = cmp, boot_cluster = bc, boot_sample = bs)
saveRDS(out, file.path(MOD, "dry_end_groups.rds"))
options(width = 200)
print(prov); print(unlist(shared))
print(tab[grepl("^monotone", tab$model) & grepl("s2026", tab$model), ], digits = 3, row.names = FALSE)
print(cmp[grepl("_s2026", cmp$model), ], digits = 3, row.names = FALSE)
