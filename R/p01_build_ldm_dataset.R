## p01_build_ldm_dataset.R
##
## Builds the modelling dataset for the continuous-PTF study from the USDA-NRCS
## National Cooperative Soil Survey Characterization Database (the "Lab Data
## Mart"), served through Soil Data Access.
##
## PROVENANCE AND RIGHTS. The source is a work of the United States federal
## government and is in the public domain. It is retrieved at run time through
## soilDB::SDA_query(), the official accessor, from
## sdmdataaccess.sc.egov.usda.gov. Nothing is bundled with this project: the
## script downloads what it needs and writes its outputs outside any package
## directory. A reader with an internet connection reproduces the dataset from
## this file alone.
##
## UNITS -- the one thing that must not be got wrong. NCSS reports water
## retention GRAVIMETRICALLY, as percent water by weight of the <2 mm fraction.
## The retention columns are NOT volumetric. Evidence: the 0.06 bar column
## reaches 770.7, which is impossible for a volumetric water content and is
## ordinary for an organic soil by weight. Converting with bulk density gives a
## median theta_v of 0.321 and a maximum of 0.852; reading the column as
## volumetric gives a maximum of 5.328. The conversion is therefore
##
##     theta_v = w_g / 100 * rho_b
##
## and it REQUIRES bulk density, which is present for 70.4% of the horizons
## that have >= 5 retention points. That is the binding constraint on sample
## size, and it is applied here rather than hidden.
##
## Output (written to OUT_DIR, which is NOT inside the R package):
##   ldm_raw.rds        what SDA returned, unmodified
##   ldm_wide.rds       one row per horizon, volumetric, quality-filtered
##   ldm_long.rds       one row per (horizon x suction) -- the modelling matrix
##   ldm_split.rds      pedon-level stratified train/test assignment
##   ldm_report.txt     what every filter removed, and why

suppressPackageStartupMessages(library(soilDB))

OUT_DIR  <- Sys.getenv("PTF_LDM_DIR",
            unset = file.path(path.expand("~"), "ptf-ldm-build"))
MIN_PTS  <- 5L        # minimum measured suctions per horizon
TEST_FRAC <- 0.20
SEED     <- 2026L

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
log_lines <- character(0)
say <- function(...) {
  msg <- sprintf(...)
  log_lines <<- c(log_lines, msg)
  message(msg)
}

## Measured suctions, in bar, and the matric head they correspond to.
## h [cm] = bar * 1019.716
SUCTIONS <- data.frame(
  col  = c("water_retention_6_hundredths", "water_retention_10th_bar",
           "water_retention_third_bar",    "water_retention_1_bar",
           "water_retention_2_bar",        "water_retention_5_bar_sieve",
           "water_retention_15_bar"),
  bar  = c(0.06, 0.1, 1/3, 1, 2, 5, 15),
  stringsAsFactors = FALSE
)
SUCTIONS$head_cm <- SUCTIONS$bar * 1019.716
SUCTIONS$pF      <- log10(SUCTIONS$head_cm)

# ---------------------------------------------------------------------------
# 1. Retrieve
# ---------------------------------------------------------------------------
npts_expr <- paste(sprintf("CASE WHEN p.%s IS NOT NULL THEN 1 ELSE 0 END",
                           SUCTIONS$col), collapse = " + ")
sql <- sprintf("
SELECT l.pedon_key, l.labsampnum, l.hzn_top, l.hzn_bot, l.hzn_desgn,
       s.latitude_std_decimal_degrees  AS lat,
       s.longitude_std_decimal_degrees AS lon,
       p.clay_total, p.silt_total, p.sand_total,
       p.sand_very_fine, p.sand_fine, p.sand_medium, p.sand_coarse,
       p.sand_very_coarse,
       p.bulk_density_third_bar, p.bulk_density_oven_dry, p.texture_lab,
       c.organic_carbon_walkley_black, c.total_carbon_ncs,
       c.estimated_organic_carbon,
       %s,
       (%s) AS npts
FROM lab_layer AS l
INNER JOIN lab_physical_properties AS p ON p.labsampnum = l.labsampnum
LEFT  JOIN lab_site AS s               ON s.site_key    = l.site_key
LEFT  JOIN lab_chemical_properties AS c ON c.labsampnum = l.labsampnum
WHERE (%s) >= %d",
  paste("p.", SUCTIONS$col, sep = "", collapse = ", "),
  npts_expr, npts_expr, MIN_PTS)

say("Querying Soil Data Access (NCSS Lab Data Mart) ...")
raw <- SDA_query(sql)
if (is.null(raw) || !nrow(raw)) stop("SDA returned nothing", call. = FALSE)
saveRDS(raw, file.path(OUT_DIR, "ldm_raw.rds"))
say("  retrieved %d horizons from %d pedons",
    nrow(raw), length(unique(raw$pedon_key)))

d <- raw
drop <- function(keep, reason) {
  n0 <- nrow(d); np0 <- length(unique(d$pedon_key))
  d <<- d[keep, , drop = FALSE]
  say("  - %-46s %5d -> %5d horizons (%d -> %d pedons)",
      reason, n0, nrow(d), np0, length(unique(d$pedon_key)))
}

# ---------------------------------------------------------------------------
# 2. Filter
# ---------------------------------------------------------------------------
say("\nFilters:")

# Bulk density is required for the gravimetric -> volumetric conversion.
# bulk_density_third_bar is the water state closest to the wet end of the
# measured range; oven-dry is kept only as a fallback for horizons that have
# it and not the third-bar value.
d$rho_b <- ifelse(!is.na(d$bulk_density_third_bar),
                  d$bulk_density_third_bar, d$bulk_density_oven_dry)
drop(!is.na(d$rho_b), "bulk density present (volumetric conversion)")
drop(d$rho_b > 0.1 & d$rho_b < 2.4, "bulk density physically plausible")

drop(!is.na(d$clay_total) & !is.na(d$silt_total) & !is.na(d$sand_total),
     "particle size complete")
drop(abs(d$clay_total + d$silt_total + d$sand_total - 100) < 2,
     "particle size sums to 100 (+/- 2)")

# Organic carbon: Walkley-Black covers only ~12% of these horizons, so the
# model uses estimated_organic_carbon, falling back to total carbon. Which
# source supplied each value is recorded rather than silently merged.
d$oc        <- ifelse(!is.na(d$estimated_organic_carbon), d$estimated_organic_carbon,
                ifelse(!is.na(d$organic_carbon_walkley_black), d$organic_carbon_walkley_black,
                       d$total_carbon_ncs))
d$oc_source <- ifelse(!is.na(d$estimated_organic_carbon), "estimated",
                ifelse(!is.na(d$organic_carbon_walkley_black), "walkley_black",
                ifelse(!is.na(d$total_carbon_ncs), "total_carbon_ncs", NA)))
drop(!is.na(d$oc), "organic carbon present (any source)")
# estimated_organic_carbon is total carbon less carbonate carbon and can come
# out slightly negative in carbonate-rich horizons. Negative carbon is not a
# covariate; it is an artefact of the estimate.
drop(d$oc >= 0, "organic carbon non-negative")

drop(!is.na(d$hzn_top) & !is.na(d$hzn_bot) & d$hzn_bot > d$hzn_top,
     "horizon depths present and ordered")

# ---------------------------------------------------------------------------
# 2b. Geographic scope
# ---------------------------------------------------------------------------
# The Lab Data Mart is the NCSS *characterization* database, and it is not
# confined to the United States: it carries pedons sampled on cooperative and
# international projects. Ghana, Mexico and Mongolia are all present. They are
# public-domain federal records like the rest, so this is a SCOPE question, not
# a rights question -- but a study that says "United States" cannot train on
# them, so they are removed and the removal is reported.
#
# The US pedons are kept whole, Alaska and Hawaii included, and the region
# label is carried through to the modelling tables. The spatial application
# needs it: SOLUS100 covers the conterminous US only, so only CONUS pedons can
# be matched to those covariates, while the PTF itself is a function of soil
# properties and is fitted on every US pedon.
d$region <- with(d, ifelse(
  is.na(lat) | is.na(lon),                                "no coordinates",
  ifelse(lat >  24 & lat <  50 & lon > -125 & lon <  -66, "CONUS",
  ifelse(lat >  51 & lon < -129,                          "Alaska",
  ifelse(lat >  18 & lat <  23 & lon < -154,              "Hawaii",
                                                          "outside US")))))

say("\nGeographic scope (pedons):")
gp <- d[!duplicated(d$pedon_key), c("pedon_key", "region", "lat", "lon")]
for (rg in names(sort(table(gp$region), decreasing = TRUE)))
  say("  %-16s %4d", rg, sum(gp$region == rg))
out <- gp$pedon_key[gp$region == "outside US"]
if (length(out))
  say("  removing %d non-US pedons (lat/lon: %s)", length(out),
      paste(sprintf("%.1f/%.1f", gp$lat[gp$region == "outside US"],
                    gp$lon[gp$region == "outside US"]), collapse = ", "))
# Pedons with no coordinates cannot be placed, and so cannot be shown to be
# outside the US either. They stay, and the count above says how many they are.
drop(d$region != "outside US", "inside the United States")

# ---------------------------------------------------------------------------
# 3. Gravimetric -> volumetric
# ---------------------------------------------------------------------------
say("\nConverting gravimetric water content to volumetric (theta = w/100 * rho_b):")
for (i in seq_len(nrow(SUCTIONS))) {
  src <- SUCTIONS$col[i]
  d[[paste0("theta_", i)]] <- d[[src]] / 100 * d$rho_b
}
tcols <- paste0("theta_", seq_len(nrow(SUCTIONS)))

# The ceiling on volumetric water content is porosity, not 1. Particle density
# is lowered by organic matter, so it is estimated from the organic carbon
# rather than fixed at 2.65: OM ~ 1.724 * OC, and the two phases are combined
# as a harmonic mean of 1.40 (organic) and 2.65 (mineral) g/cm3. A 5% tolerance
# absorbs the uncertainty in that estimate; anything beyond it implies either a
# wrong density or a wrong retention value, and the MEASUREMENT is blanked
# rather than the horizon discarded.
om      <- pmin(100, 1.724 * d$oc)
d$rho_s <- 100 / (om / 1.40 + (100 - om) / 2.65)
d$porosity <- 1 - d$rho_b / d$rho_s
n_bad <- 0L
for (cc in tcols) {
  bad <- !is.na(d[[cc]]) & (d[[cc]] <= 0 | d[[cc]] > d$porosity * 1.05)
  n_bad <- n_bad + sum(bad)
  d[[cc]][bad] <- NA
}
say("  blanked %d measurements outside 0 < theta <= porosity (x1.05)", n_bad)
say("  porosity: median %.3f, range %.3f-%.3f",
    median(d$porosity), min(d$porosity), max(d$porosity))

d$npts_v <- rowSums(!is.na(d[, tcols, drop = FALSE]))
drop(d$npts_v >= MIN_PTS, sprintf("still >= %d usable suctions", MIN_PTS))

# A retention curve must not rise with suction. 77.8% of these horizons are
# exactly monotone; the remainder run from measurement noise up to one record
# that rises by 1.55 m3/m3, which is impossible and corrupt.
#
# These horizons are FLAGGED, NOT DROPPED, and the reason is a selection effect
# that would otherwise be hidden. The model here is monotone BY CONSTRUCTION,
# so it cannot reproduce a reversal no matter how well it is trained. Removing
# the reversals before scoring would therefore flatter this architecture
# against any baseline that is free to fit them. The honest procedure is to
# report both, so the modelling script chooses the threshold and the manuscript
# states what that choice is worth. 0.02 m3/m3 is offered as the default
# because it is roughly one standard uncertainty of a pressure-plate
# determination, but max_rise is kept so any threshold can be applied later.
d$max_rise <- apply(d[, tcols, drop = FALSE], 1, function(v) {
  v <- v[!is.na(v)]
  if (length(v) < 2) return(0)
  max(c(0, diff(v)))                      # positive = theta rose with suction
})
d$monotone_strict <- d$max_rise <= 0
d$monotone_tol02  <- d$max_rise <= 0.02
say("  monotonicity FLAGGED, not filtered:")
say("      exactly monotone            %5d (%4.1f%%)",
    sum(d$monotone_strict), 100 * mean(d$monotone_strict))
say("      within 0.02 tolerance       %5d (%4.1f%%)",
    sum(d$monotone_tol02), 100 * mean(d$monotone_tol02))
say("      max rise over 0.10 (corrupt)%5d (%4.1f%%)",
    sum(d$max_rise > 0.10), 100 * mean(d$max_rise > 0.10))
# Only the physically impossible records are actually removed.
drop(d$max_rise <= 0.10, "max rise <= 0.10 (removes corrupt records only)")

# ---------------------------------------------------------------------------
# 4. USDA texture class
# ---------------------------------------------------------------------------
usda_class <- function(cl, si, sa) {
  ifelse(si + 1.5 * cl < 15, "Sand",
  ifelse(si + 1.5 * cl >= 15 & si + 2 * cl < 30, "Loamy Sand",
  ifelse((cl >= 7 & cl < 20 & sa > 52 & si + 2 * cl >= 30) |
         (cl < 7 & si < 50 & si + 2 * cl >= 30), "Sandy Loam",
  ifelse(cl >= 7 & cl < 27 & si >= 28 & si < 50 & sa <= 52, "Loam",
  ifelse((si >= 50 & cl >= 12 & cl < 27) | (si >= 50 & si < 80 & cl < 12), "Silt Loam",
  ifelse(si >= 80 & cl < 12, "Silt",
  ifelse(cl >= 20 & cl < 35 & si < 28 & sa > 45, "Sandy Clay Loam",
  ifelse(cl >= 27 & cl < 40 & sa > 20 & sa <= 45, "Clay Loam",
  ifelse(cl >= 27 & cl < 40 & sa <= 20, "Silty Clay Loam",
  ifelse(cl >= 35 & sa > 45, "Sandy Clay",
  ifelse(cl >= 40 & si >= 40, "Silty Clay", "Clay")))))))))))
}
d$Texture <- usda_class(d$clay_total, d$silt_total, d$sand_total)

saveRDS(d, file.path(OUT_DIR, "ldm_wide.rds"))
say("\nWide table: %d horizons, %d pedons", nrow(d), length(unique(d$pedon_key)))

# ---------------------------------------------------------------------------
# 5. Long format -- the modelling matrix
# ---------------------------------------------------------------------------
long <- do.call(rbind, lapply(seq_len(nrow(SUCTIONS)), function(i) {
  keep <- !is.na(d[[tcols[i]]])
  data.frame(
    pedon_key = d$pedon_key[keep], labsampnum = d$labsampnum[keep],
    hzn_top = d$hzn_top[keep], hzn_bot = d$hzn_bot[keep],
    depth_mid = (d$hzn_top[keep] + d$hzn_bot[keep]) / 2,
    lat = d$lat[keep], lon = d$lon[keep], region = d$region[keep],
    clay = d$clay_total[keep], silt = d$silt_total[keep], sand = d$sand_total[keep],
    sand_vf = d$sand_very_fine[keep], sand_f = d$sand_fine[keep],
    sand_m = d$sand_medium[keep], sand_c = d$sand_coarse[keep],
    sand_vc = d$sand_very_coarse[keep],
    bd = d$rho_b[keep], oc = d$oc[keep], oc_source = d$oc_source[keep],
    porosity = d$porosity[keep],
    Texture = d$Texture[keep],
    monotone_strict = d$monotone_strict[keep],
    monotone_tol02  = d$monotone_tol02[keep],
    max_rise        = d$max_rise[keep],
    matric_head = SUCTIONS$head_cm[i], pF = SUCTIONS$pF[i],
    theta = d[[tcols[i]]][keep],
    stringsAsFactors = FALSE)
}))
long <- long[order(long$pedon_key, long$hzn_top, long$matric_head), ]
rownames(long) <- NULL
saveRDS(long, file.path(OUT_DIR, "ldm_long.rds"))
say("Long table: %d (horizon x suction) observations", nrow(long))

# ---------------------------------------------------------------------------
# 6. Split -- at the PEDON level, stratified by texture
# ---------------------------------------------------------------------------
# Horizons of one pedon share a parent material, a site and a laboratory run.
# Splitting by horizon would leak; the split is therefore on pedon_key, and the
# stratum is the pedon's surface-horizon texture class.
set.seed(SEED)
surf <- d[order(d$pedon_key, d$hzn_top), ]
surf <- surf[!duplicated(surf$pedon_key), c("pedon_key", "Texture")]

test_ids <- unlist(lapply(split(surf$pedon_key, surf$Texture), function(ids) {
  k <- max(1L, round(TEST_FRAC * length(ids)))
  if (length(ids) < 2L) return(character(0))     # singleton class stays in train
  sample(ids, k)
}), use.names = FALSE)

split_tbl <- data.frame(
  pedon_key = surf$pedon_key,
  Texture   = surf$Texture,
  set       = ifelse(surf$pedon_key %in% test_ids, "test", "train"),
  stringsAsFactors = FALSE)
saveRDS(split_tbl, file.path(OUT_DIR, "ldm_split.rds"))

stopifnot(!any(duplicated(split_tbl$pedon_key)))
stopifnot(length(intersect(split_tbl$pedon_key[split_tbl$set == "train"],
                           split_tbl$pedon_key[split_tbl$set == "test"])) == 0L)

say("\nSplit (pedon level, stratified by surface texture):")
say("  train %d pedons | test %d pedons (%.1f%% test)",
    sum(split_tbl$set == "train"), sum(split_tbl$set == "test"),
    100 * mean(split_tbl$set == "test"))
no <- long$pedon_key %in% split_tbl$pedon_key[split_tbl$set == "test"]
say("  train %d obs | test %d obs", sum(!no), sum(no))

say("\nTexture distribution (pedons):")
tb <- table(split_tbl$Texture, split_tbl$set)
for (k in rownames(tb)[order(-rowSums(tb))])
  say("  %-18s train %4d | test %3d", k, tb[k, "train"], tb[k, "test"])

writeLines(log_lines, file.path(OUT_DIR, "ldm_report.txt"))
say("\nWrote outputs to %s", OUT_DIR)
