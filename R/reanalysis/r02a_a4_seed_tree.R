## r02a_a4_seed_tree.R -- start the amendment-4 tree (PROTOCOL.md, amendment 4).
##
## Copies into models_a4/ the fits whose loss contains no S1, so the S1
## correction of soilFlux 0.2.1 cannot change them: the six no-physics fits
## (stage 1 and stage 2) and the no_S1 and S2S3 ablation fits, with their
## result files and training histories. Nothing is refitted. Run it once,
## after the 0.2.0 tree models/ is complete and before any PTF_MODELS=models_a4
## fit; files already present in models_a4/ are left as they are.
B   <- Sys.getenv("PTF_LDM_DIR",
                  unset = file.path(path.expand("~"), "ptf-ldm-build-v2"))
OLD <- file.path(B, "models"); NEW <- file.path(B, "models_a4")
stopifnot(dir.exists(OLD))
for (d in c("", "results_g", "ablation_v2"))
  dir.create(file.path(NEW, d), recursive = TRUE, showWarnings = FALSE)

cp <- function(from_dir, pattern, to_dir) {
  f <- list.files(from_dir, pattern, full.names = TRUE)
  f <- f[!dir.exists(f)]
  ok <- file.copy(f, to_dir, overwrite = FALSE, copy.date = TRUE)
  cat(sprintf("%-28s %3d file(s), %d copied\n", pattern, length(f), sum(ok)))
  invisible(f)
}
stopifnot(length(cp(OLD, "nophys", NEW)) > 0)
cp(file.path(OLD, "results_g"), "nophys", file.path(NEW, "results_g"))
for (cell in c("no_S1", "S2S3")) {
  stopifnot(length(cp(file.path(OLD, "ablation_v2"), paste0("^", cell, "_s20"),
                      file.path(NEW, "ablation_v2"))) > 0)
  cp(file.path(OLD, "ablation_v2"), paste0("^history_", cell, "_"),
     file.path(NEW, "ablation_v2"))
}
