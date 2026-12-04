## Draw every figure and write every table of the manuscript, in order.
##
## Run from THIS directory, with PTF_LDM_DIR set to the directory the
## reanalysis scripts (../reanalysis, r01-r05) wrote to:
##
##   PTF_LDM_DIR=/path/to/ptf-ldm-build-v2 Rscript run_all.R
##
## _cache.R loads the fitted models and therefore needs TensorFlow; it is
## skipped if cache.rds exists. Everything after it is pure R.
if (file.exists("cache.rds")) message("cache present, skipping _cache.R") else
  source("_cache.R", local = new.env())
figs <- sort(list.files(".", pattern = "^fig[0-9]+_.*\\.R$"))
stopifnot(length(figs) == 7L)
for (f in figs) { message("drawing ", f); source(f, local = new.env()) }
source("tables.R", local = new.env())
message("drawing graphical_abstract.R"); source("graphical_abstract.R", local = new.env())
message("\n", length(figs), " figures, the graphical abstract and the tables written to ", normalizePath("."))
