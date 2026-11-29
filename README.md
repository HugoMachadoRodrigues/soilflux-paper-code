# Analysis code for the continuous CNN1D-PINN pedotransfer function

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24659443.svg)](https://doi.org/10.5281/zenodo.24659443)

This repository holds the analysis scripts behind the manuscript on a
continuous physics-informed pedotransfer function for the soil water retention
curve (SWRC), fitted on the USDA-NRCS National Cooperative Soil Survey
Characterization Database (the "Lab Data Mart").

The model itself is **not** here. It lives in the R package
[**soilFlux**](https://github.com/HugoMachadoRodrigues/soilFlux); these scripts
only call it. Every fit reported in the manuscript was produced with soilFlux
**0.1.6**, archived at <https://doi.org/10.5281/zenodo.24636469>.

## What this repository contains, and what it does not

It contains **only the scripts**. There are no data files, no fitted model
weights, no intermediate `.rds` files and no figure files.

That is deliberate, and not only for size. Everything the analysis consumes is
retrieved at run time from the authoritative source, so the archive cannot
drift from it and nothing here redistributes a dataset that is not ours to
redistribute. Running `R/p01_build_ldm_dataset.R` with an internet connection
rebuilds the dataset from scratch; `R/p02`–`R/p08` then rebuild everything
else.

## Data provenance and rights

The soil data come from the **NCSS Characterization Database**, served through
**Soil Data Access** at `sdmdataaccess.sc.egov.usda.gov` and retrieved with
`soilDB::SDA_query()`, the official accessor. It is a work of the United States
federal government and is in the public domain; it is neither bundled nor
mirrored here.

The Rosetta benchmark predictions are obtained from the USDA-ARS Rosetta
service through `soilDB::ROSETTA()`, at run time, for the same reason.

The MIT licence below covers **this code only**. It makes no claim over the
soil data, which carry their own public-domain status, nor over the soilFlux
package, which is separately licensed.

## Running the scripts

```r
install.packages(c("soilDB", "ggplot2", "patchwork", "maps", "mapproj",
                   "ragg", "systemfonts", "ggtext", "ggrepel"))
# maps and mapproj are only Suggests of ggplot2; the figures need both
# soilFlux 0.1.6 is the version the manuscript used:
remotes::install_github("HugoMachadoRodrigues/soilFlux@v0.1.6")
```

soilFlux needs Python with TensorFlow; see the package's own installation
notes. Then, in order:

| script | what it does | needs |
|---|---|---|
| `p01_build_ldm_dataset.R` | downloads and filters the dataset, writes the train/test split | internet |
| `p02_fit_models.R` | the 2×2 of architecture × physics residuals, plus Rosetta | p01, internet |
| `p03_lambda_sensitivity.R` | sweeps λ₄ = λ₅ over four orders of magnitude | p01 |
| `p04_s3_equality.R` | the S3 inequality-versus-equality 2×2 | p01 |
| `p05_s3_equality_lambda.R` | sweeps λ₅ alone, holding λ₄ fixed | p01, p04 |
| `p06_s3_form_control.R` | matched control for the form of S3, and three-seed replication | p01, p04, p05 |
| `p08_lambda100_control.R` | dominance check against the rival λ = 100 cell | p01, p06 |
| `figures/run_all.R` | every figure in the manuscript | p01, p02, p03, p06, p08 |

Each script states its own inputs, outputs, assumptions and — where it tests a
prediction — what was predicted **before** it was run, so the record shows
which expectations the data refused. `p04`, `p05`, `p06` and `p08` checkpoint
after every fit and resume from the checkpoint if interrupted.

## The figures

`R/figures/` draws the six figures of the manuscript. Run it from inside that
directory, because each script sources the shared design file beside it:

```sh
cd R/figures && Rscript run_all.R
```

| file | |
|---|---|
| `_design.R` | the shared visual system: type, colour, theme. Edit here and every figure follows |
| `_cache_arch.R`, `_cache_cells.R` | load the fitted models once and cache what the figures need, so a figure can be redrawn without TensorFlow |
| `fig01_architecture.R` | the monotone-integral architecture, drawn from real model output |
| `fig02_constraints.R` | the 2 × 2 of hard and soft constraints |
| `fig03_data.R` | geographic and textural coverage |
| `fig04_skill.R` | where the pooled accuracy comes from, and which texture classes can be read |
| `fig05_weight.R` | what the penalty weight does under each output head |
| `fig06_residual.R` | the form of the dry-end residual, its weight, and the seed replication |

Only the two cache steps need TensorFlow, and `run_all.R` skips them once their
`.rds` files exist; everything after redraws in seconds.

The figures are set in Avenir Next, which ships with macOS. On a machine
without it, `_design.R` falls back to Helvetica Neue and otherwise behaves
identically; any other family can be substituted by changing `BASE_FONT` in
that one file.

**Where the outputs go.** All eight read and write one directory, taken from
the `PTF_LDM_DIR` environment variable and defaulting to `~/ptf-ldm-build`:

```sh
export PTF_LDM_DIR=/somewhere/with/a/few/GB
```

**How long it takes.** The series performs 35 network fits. On the machine used
for the manuscript each took roughly 50 minutes, so a run from nothing is on
the order of 30 hours of compute, dominated by `p02`, `p03` and `p06`. The
checkpointing exists because of that.

## Relationship to the manuscript's working copies

These scripts are the ones that produced the published results, with **one
documented difference**: the two lines that define the input/output directory.
The author's copies hard-code a personal cloud-storage path; here that single
definition reads `PTF_LDM_DIR` instead: `OUT_DIR` in `p01`, `IN_DIR` in
`p02`–`p06` and `p08`, `B` in the figure scripts. It changes where files are
read and written, nothing that is computed. No other line differs.

## Software versions

The manuscript's results were produced with:

```
R 4.6.2 (2026-10-29)
soilFlux    0.1.6
soilDB      2.9.2
tensorflow  2.20.0
keras3      1.5.1
ggplot2     4.0.3
patchwork   1.3.2
maps        3.4.4
mapproj     1.2.12
reticulate  1.47.0
```

Results are seed-fixed (2026, with 2027 and 2028 used for the replication in
`p06` and `p08`), but neural-network training is not bit-reproducible across
TensorFlow builds or hardware. `p06` and `p08` exist precisely to report which
margins survive reseeding and which do not.

## Citation

Cite the manuscript for the analysis, and the package for the software:

> Rodrigues, H. *soilFlux: Physics-Informed Neural Networks for Soil Water
> Retention Curves*. R package. <https://doi.org/10.5281/zenodo.18990855>

To cite this code archive itself, use the all-versions DOI
<https://doi.org/10.5281/zenodo.24659443>, which resolves to whichever release
is most recent. Every release also receives its own version DOI, pinning one
exact source tree; the Zenodo record lists them, and the manuscript names the
one it was submitted with.

This file deliberately does not repeat a version DOI. A version DOI written
into the archive it describes is correct for exactly one release and wrong for
every release after it.

## Licence

MIT — see [LICENSE](LICENSE).
