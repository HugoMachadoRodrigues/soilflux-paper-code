# Analysis code for the continuous CNN1D-PINN pedotransfer function

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24659443.svg)](https://doi.org/10.5281/zenodo.24659443)

This repository holds the analysis scripts behind the manuscript on physics
penalties in a continuous pedotransfer function (PTF) for the soil water
retention curve (SWRC). The PTF is fitted on the USDA-NRCS National
Cooperative Soil Survey Characterization Database (the "Lab Data Mart").

The model itself is **not** here. It lives in the R package
[**soilFlux**](https://github.com/HugoMachadoRodrigues/soilFlux), and these
scripts only call it. The results reported in the manuscript use soilFlux
**0.2.1**, archived at <https://doi.org/10.5281/zenodo.24831037> (see
[Software versions](#software-versions)).

## Version 2: the reanalysis

Releases 1.x held the scripts of the first submission (`p01`–`p08`). That
analysis ran on soilFlux 0.1.6, which had two defects that changed the fitted
models:

1. The data term was ten times the MSE. A wet/dry split meant to sit at
   pF 4.2 was read as 4.2 cm.
2. The S1 residual could not see a change of slope.

Both are fixed in soilFlux 0.2.0; its `NEWS.md` lists every change. The
manuscript was redone from scratch on the corrected package, with:

* a train / validation / test split, and
* selection rules written down before the fits they govern, in
  [`R/reanalysis/PROTOCOL.md`](R/reanalysis/PROTOCOL.md).

Version 2 holds those scripts. The old ones stay available, unchanged, at
the 1.x tags and their Zenodo version DOIs.

## Version 3: amendment 4 (S1 on one curve per soil)

A pre-submission review found a third defect, in soilFlux 0.2.0. S1 took its
second difference across knots that were separate rows of the batch, and in
training each row drew its own dropout mask. The three values of one
difference therefore came from three different thinned networks, and S1
measured mask noise as well as curvature. soilFlux 0.2.1 evaluates S1 with
dropout off (`s1_dropout = FALSE`); `s1_dropout = TRUE` reproduces 0.2.0.

Amendment 4 in `PROTOCOL.md` re-runs every fit whose loss contains S1 in a
new tree, `models_a4/`, under the rules of amendments 1–3 unchanged. The fits
without S1 are copied from `models/`, not refitted. The 0.2.0 fits in
`models/` are kept, and the manuscript reports both. Version 3 adds:

* `r02a_a4_seed_tree.R`, which starts `models_a4/` with the copied fits;
* `r06b_dry_end_groups.R`, `r07_gradients.R` and `r08_ncss_checks.R`, the
  checks the review asked for;
* the switch `PTF_MODELS`, which chooses the tree every script reads and
  writes (`models` by default, `models_a4` for amendment 4).

Version 3.0.1 corrects two of those checks; no model, score or selection
changes:

* `r06b_dry_end_groups.R` assigns each external sample to a country by its
  coordinates and national borders (`maps::map.where`), not by a bounding
  box, which had counted the Luxembourg samples as German;
* `r08_ncss_checks.R` counts the measurements blanked by the porosity screen
  on the same population as `r01` (the horizons left at the blanking step)
  and stops if it does not reproduce the count in the `r01` report.

Version 3.0.2 rewords the two panel titles of Figure 4
(`R/figures/fig04_mechanism.R`) so that they claim only what the ablation
and the gradient norms show; nothing else changes.

Version 3.0.3 redraws every figure for the submission: one colour per
physics weight across all figures (`_design.R`), direct labels in place of
legends, a panel showing where each penalty acts (Figure 2d), and the
clipped-at-zero control in the dry-end figure (Figure 7c). It adds
`R/figures/graphical_abstract.R`. Every number is read from the same
results; no model, score or selection changes.

Version 3.0.4 corrects four figures after a review of the submission draft;
no model, score or selection changes:

* Figure 1b (`fig02_data.R`): the sand and silt arrows of the texture
  triangle were swapped;
* Figure 2a (`fig01_architecture.R`): the network reads the covariates on K
  fixed knots, and the pF asked for enters only as the upper limit of the
  integral, as in soilFlux 0.2.1 (`R/model.R`);
* Figure 3c (`fig03_collapse.R`) and Figure 4a (`fig04_mechanism.R`): the
  titles claim no collapse only for the fits shown; the sigmoid head with
  physics did collapse;
* Figure 6b (`fig06_physics.R`): the title says that the S3 equality reduced
  the negative predictions at the dry end, not that it removed them.

Version 3.0.5 redraws the seven figures in the layout journals expect: each
panel carries only its letter, its axes and short labels of the series; the
titles, subtitles and notes formerly drawn inside the figures now live in
the figure captions of the manuscript. No data, model, score or selection
changes.

Version 3.0.6 replaces the seven figures by thirteen, one colour per model in
every result figure. New are the measured curves that set the question
(Figure 1), the soil properties (Figure 3), what each penalty charges
(Figure 5), predicted against measured water content (Figure 8), whole curves
on test soils (Figure 10) and on external soils (Figure 13), and the test
error by suction and by texture group, added to Figure 9 as description only.
The soils drawn as examples in Figures 1, 10 and 13 are chosen by a rule
stated in each script. `_cache_ext.R` is new: it computes whole curves on the external
samples from the same fits and stops if they do not match the predictions
`r06_dry_end.R` saved. No data, model, score or selection changes. The figure
numbers and file names in the notes on versions 3.0.2 to 3.0.5 above are
those of the releases they describe.

## What this repository contains, and what it does not

It contains **only the scripts** and the protocol. There are no data files,
no fitted model weights, no intermediate `.rds` files, no tables and no figure
files.

That is deliberate, and not only for size:

* Everything the analysis consumes is retrieved at run time from the
  authoritative source, so the archive cannot drift from it.
* Nothing here redistributes a dataset that is not ours to redistribute.

Run `R/reanalysis/r01_build_ldm_dataset.R` with an internet connection to
rebuild the dataset from scratch. The scripts listed after it then rebuild
everything else.

## Data provenance and rights

The soil data come from the **NCSS Characterization Database**. They are
served through **Soil Data Access** at `sdmdataaccess.sc.egov.usda.gov` and
retrieved with `soilDB::SDA_query()`, the official accessor. The database is
a work of the United States federal government and is in the public domain.
It is neither bundled nor mirrored here. Because the live database can change,
`r01` writes a report (`ldm_report.txt`) recording:

* the retrieval date,
* the row counts after every filter,
* a SHA-256 hash of the snapshot.

A rebuild can therefore be compared with the one the manuscript used.

The Rosetta benchmark parameters come from the USDA-ARS Rosetta service,
through `soilDB::ROSETTA()`, at run time, for the same reason.

The external check of the dry end (`r06`) uses the dewpoint and evaporation
measurements of Hohenbrink et al. (2023), *Soil hydraulic characteristics in
a wide range of saturation and soil properties*, GFZ Data Services,
<https://doi.org/10.5880/fidgeo.2023.012>, licensed **CC BY 4.0**. `r06`
downloads the archive from GFZ at run time and stops unless its SHA-256
matches the value fixed in `PROTOCOL.md`; the data are not redistributed
here. Unpacking it needs the `7z` command-line tool.

The MIT licence below covers **this code only**. It makes no claim over the
soil data, which are in the public domain, nor over the soilFlux package,
which has its own licence.

## Running the scripts

```r
install.packages(c("soilDB", "digest", "tensorflow", "keras3", "ggplot2", "patchwork",
                   "ggtext", "maps", "mapproj", "ragg", "systemfonts"))
remotes::install_github("HugoMachadoRodrigues/soilFlux@v0.2.1")
```

soilFlux needs Python with TensorFlow; see the package's own installation
notes.

All scripts read and write one directory, given by the `PTF_LDM_DIR`
environment variable. It defaults to `~/ptf-ldm-build-v2`. Fits go to the
tree named by `PTF_MODELS` inside it: `models/` (the default; S1 as in
soilFlux 0.2.0) or `models_a4/` (amendment 4; S1 as in 0.2.1). One soilFlux
installation, 0.2.1, serves both trees: `_common.R` sets `s1_dropout` from the
tree. Run the scripts from inside `R/reanalysis/`, because each
one sources `_common.R` beside it:

```sh
export PTF_LDM_DIR=/somewhere/with/a/few/GB
cd R/reanalysis
```

Run them in this order. Steps 1–9 build the 0.2.0 tree, `models/`; steps
10–16 build the amendment-4 tree, `models_a4/`, from which the manuscript's
figures and tables are drawn.

| step | script | what it does | needs |
|---|---|---|---|
| 1 | `r01_build_ldm_dataset.R` | downloads and filters the dataset and writes the pedon-level train/validation/test split | internet |
| 2 | `PTF_STAGE=1 Rscript r02_fit.R` | stage 1, seed 2026: the factorial of output head × physics, the penalty scale γ, and the S3 form; fits on train, scores on validation | 1 |
| 3 | `r02b_ablation.R` | diagnostic: switches the physics terms off one at a time, seed 2026, 30 epochs (validation only) | 1 |
| 3b | `r02c_ablation_seeds.R`, then `r03c_ablation_summary.R` | the same ablation at seeds 2026–2028 under the full training regime (amendment 3), and its summary | 1 |
| 4 | `r03_select.R` | applies the selection rules of `PROTOCOL.md` to the validation table and writes the stage-2 job list | 2 |
| 5 | `PTF_STAGE=2 Rscript r02_fit.R` | stage 2: the selected configurations with seeds 2027 and 2028 | 4 |
| 6 | `r03b_seeds.R` | summarises stage 2 over the three seeds, still on validation | 5 |
| 7 | `r04_test.R` | **the only script that reads the test partition.** Scores the configurations already selected, with Rosetta 3 as reference. Run once before amendment 3 and once after; the second run reproduces every row of the first and adds the newly selected cells | 6, internet |
| 8 | `r05_rosetta_audit.R` | audits Rosetta on the same dense-curve terms as the networks | 7, internet |
| 9 | `r06_dry_end.R` | scores every fitted model, unchanged, and Rosetta 3 on the external dewpoint data above pF 4.2 | 7, internet, `7z` |
| 10 | `r02a_a4_seed_tree.R` | starts `models_a4/` with the fits whose loss has no S1 (no physics; ablation cells no_S1 and S2S3), copied, not refitted | 1–9 |
| 11 | `PTF_MODELS=models_a4 PTF_STAGE=1 Rscript r02_fit.R` | stage 1 again for the 16 physics cells, S1 on one curve per soil | 10 |
| 12 | `PTF_MODELS=models_a4 Rscript r02c_ablation_seeds.R`, then `r03c_ablation_summary.R` | the ablation cells that contain S1, seeds 2026–2028, and the summary | 10 |
| 13 | `PTF_MODELS=models_a4` with `r03_select.R`, `PTF_STAGE=2 Rscript r02_fit.R`, `r03b_seeds.R` | selection on validation, stage 2, and the three-seed summary, as in steps 4–6 | 11 |
| 14 | `PTF_MODELS=models_a4` with `r04_test.R`, `r05_rosetta_audit.R`, `r06_dry_end.R` | the third and last reading of the test partition, the Rosetta audit and the external dry end | 13, internet, `7z` |
| 15 | `PTF_MODELS=models_a4 Rscript r06b_dry_end_groups.R` | who the 429 external samples are; bootstrap over site clusters; the no-physics fits clipped at zero as a control | 14 |
| 16 | `r07_gradients.R`, then `PTF_MODELS=models_a4 Rscript r08_ncss_checks.R` | `r07`: the gradient norm of each loss term at initialisation and at the γ = 1 fits of both trees (training data only). `r08`: the data source of carbon and bulk density, the measurements the porosity ceiling blanked, violation extremes and the excluded test horizons | 9, 13, 14 |

`r02_fit.R` and `r02b_ablation.R` write one result file per fit and skip fits
whose result already exists, so they resume where they stopped if
interrupted.

**The protocol.** `PROTOCOL.md` holds the selection rules and four
amendments. The rules were written before the fits they govern, and each
amendment is dated and says what had and had not been seen when it was
written. No amendment was pre-registered; amendment 3 was written after the
test partition had been scored once, and amendment 4 after it had been
scored twice. Amendment 4 fixed the list of fits to score on test before any
corrected fit existed. The protocol is part
of the record: read it before the results.

## The figures and tables

`R/figures/` draws the thirteen figures and writes the tables of the manuscript,
from `models_a4/` unless `PTF_MODELS` says otherwise. Run it from inside that
directory, with the same `PTF_LDM_DIR`:

```sh
cd R/figures && PTF_LDM_DIR=/path/to/it Rscript run_all.R
```

| file | |
|---|---|
| `_design.R` | the shared visual system: type, colour, theme |
| `_cache.R` | loads the fitted models once and caches what the figures need (`cache.rds`), so the figures redraw without TensorFlow |
| `_cache_ext.R` | whole curves of the same fits on the external samples (`cache_ext.rds`), for Figures 1 and 13; needs the output of `r06_dry_end.R` |
| `fig01_concept.R` | the question: three measured curves, and the part of them the national archive holds |
| `fig02_data.R` | the data: where the pedons are, their texture, and which suctions were measured |
| `fig03_properties.R` | the five predictors by partition, and measured water content by texture group |
| `fig04_architecture.R` | how the network builds a curve, on one real horizon |
| `fig05_penalties.R` | what each of the four penalties charges (schematic) |
| `fig06_collapse.R` | the effect of the physics weight on whole curves and on accuracy |
| `fig07_mechanism.R` | the ablation, and the gradient norm of each loss term |
| `fig08_scatter.R` | predicted against measured water content on the test pedons |
| `fig09_errors.R` | test error by suction and by texture group, and the paired differences between models |
| `fig10_gallery.R` | whole predicted curves, one test horizon per texture group |
| `fig11_physics.R` | physically impossible values outside the measured range |
| `fig12_dry_end.R` | the dry end against the external dewpoint measurements |
| `fig13_dry_gallery.R` | whole curves on six external soils |
| `graphical_abstract.R` | the graphical abstract |
| `tables.R` | the manuscript tables, as CSV |

Only `_cache.R` and `_cache_ext.R` need TensorFlow, and `run_all.R` skips each
one once its cache file exists.

The figures are set in Avenir Next, which ships with macOS. On a machine
without it, `_design.R` falls back to Helvetica Neue. Any other family can be
substituted by changing `BASE_FONT` in that one file.

## Relationship to the manuscript's working copies

These are the scripts that produced the reported results. No line differs
from the author's working copies.

## Software versions

The manuscript's results were produced with:

```
R 4.6.2 (2026-10-29)
soilFlux    0.2.1  (see below)
soilDB      2.9.2
tensorflow  2.20.0 (R package 2.20.0)
keras3      1.5.1
reticulate  1.47.0
ggplot2     4.0.3
patchwork   1.3.2
ggtext      0.2.0
maps        3.4.4
mapproj     1.2.12
ragg        1.5.2
systemfonts 1.3.2
```

**About the soilFlux version.** The fits in `models/` were run with the
development build numbered 0.1.10.9000, whose code was released unchanged as
0.2.0; before that release every function in the installed build was compared
with the 0.2.0 source and found identical. The fits in `models_a4/` were run
with 0.2.1, released with the code they used. 0.2.1 differs from 0.2.0 only
in S1 (and in saving that switch with a model), and `s1_dropout = TRUE` restores the 0.2.0 behaviour, so `_common.R`
asks for `>= 0.2.1` and that one version rebuilds both trees.

During the reanalysis the training step moved from eager to compiled
execution. `PROTOCOL.md` records which fits ran each way.

**Reproducibility.** Results are seed-fixed: 2026 for stage 1, and 2027 and
2028 for the replication, in both trees. But neural-network training is not
bit-reproducible across TensorFlow builds or hardware. On the author's machine
a fit with the physics residuals did not reproduce exactly, even when
repeated with the same seed. `PROTOCOL.md` records the size of that
difference, and the manuscript reports it.

## Citation

Cite the manuscript for the analysis, and the package for the software:

> Rodrigues, H. *soilFlux: Physics-Informed Neural Networks for Soil Water
> Retention Curves*. R package. <https://doi.org/10.5281/zenodo.18990855>

To cite this code archive itself, use the all-versions DOI
<https://doi.org/10.5281/zenodo.24659443>, which resolves to the most recent
release. Every release also receives its own version DOI, which pins one
exact source tree. The Zenodo record lists them, and the manuscript names the
one it was submitted with.

This file deliberately does not repeat a version DOI. A version DOI written
into the archive it describes is correct for exactly one release and wrong for
every release after it.

## Licence

MIT — see [LICENSE](LICENSE).
