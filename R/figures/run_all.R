## Draw every figure in the manuscript, in order.
##
## Run from THIS directory, because each script sources _design.R and reads
## the two cache files beside it:
##
##   cd R/figures
##   Rscript run_all.R
##
## The two cache steps load the fitted models and therefore need TensorFlow;
## they are skipped if their cache file already exists. Everything after them
## is pure R and redraws in seconds, so a figure can be reworked without
## touching the network.
##
## Set PTF_LDM_DIR to the directory p01-p06 and p08 wrote to.

for (f in c("_cache_arch.R", "_cache_cells.R")) {
  out <- sub("^_cache_", "cache_", sub("\\.R$", ".rds", f))
  if (file.exists(out)) {
    message("cache present, skipping: ", f)
  } else {
    message("running ", f, " (needs TensorFlow)")
    source(f, local = new.env())
  }
}

figs <- sort(list.files(".", pattern = "^fig[0-9]+_.*\\.R$"))
stopifnot(length(figs) == 6L)
for (f in figs) { message("drawing ", f); source(f, local = new.env()) }
message("\n", length(figs), " figures written to ", normalizePath("."))
