# Reanalysis protocol (after external review, 2026-11-29)

Fixed BEFORE any model is refitted. Changing it after seeing test results
would reintroduce the defect it exists to remove.

## Partitions
Pedon-level, stratified by surface-horizon texture, seed 2026:
**train 60% / validation 20% / test 20%**. No horizon of a pedon appears in
two partitions.

* **validation** decides everything that is decided: the early-stopping epoch,
  the penalty weights, the form of S3, which configuration is "selected".
* **test** is scored once, at the end, for configurations already fixed on
  validation. It is never used to stop, select, tune or compare-then-choose.

The test set of the previous analysis was used for early stopping and for
choosing configurations; those results are treated as exploratory and are
not reported as held-out performance.

## Package
soilFlux 0.2.0 (dev), which corrects: the 4.2 cm wet/dry split (now one MSE
term), S1 (now a discrete second difference that sees changes of slope at
knots), collocation (redrawn every epoch from real training rows), and adds
the signed-integral control head.

## Factors
* **Output head**: monotone integral | signed integral (same construction,
  sign constraint removed: the clean ablation) | sigmoid (previous control,
  reported for continuity, not used for causal attribution).
* **Physics residuals**: off | on.
* **Penalty weights**: lambda4 = lambda5 in {1, 10, 100, 1000}, chosen on
  validation; S3 form x lambda5 with lambda4 fixed.

## Metrics, on test, for selected configurations only
* pooled R2, RMSE, MAE, bias; within-suction R2 with suction means estimated
  on TRAINING data, so the reference is a genuine predictor.
* Physical audit over the full domain: share of curves with any violation
  AND share of evaluated points AND largest magnitude, for theta < 0 and
  theta > porosity; S2 and S3 evaluated exactly at pF 6.2 and 7.6.
* Rosetta: version fixed explicitly, labelled H2 (texture) / H3 (texture +
  bulk density), scored on exactly the same records as the CNNs.

## Uncertainty
* Three paired seeds for the central cells; differences reported per seed.
* Pedon bootstrap on test (1000 resamples, horizons and suctions kept
  together) for metric intervals and for paired differences between models.
* Seed variation is described as sensitivity to the stochastic procedure,
  not as a calibrated test.

## Claims this design can and cannot support
* It can compare heads and penalties on held-out pedons inside the measured
  suction range (pF 1.79-4.19).
* It cannot validate behaviour beyond pF 4.19: no measurement exists there.
  Results at pF 6.2-7.6 are reported as adherence to the imposed boundary
  conditions, not as accuracy.

## Data snapshot
The Lab Data Mart changes. r01 records the query date, row counts and a
SHA-256 of the retrieved table, so the state analysed can be identified.

## Selection rules (fixed before stage 1 returned any result)
Written while the first stage-1 fit was running; no validation or test
number had been seen.

1. A fit is **degenerate** if >= 1% of its validation curves are flat
   (range < 1e-4). Degenerate fits are reported but never selected.
2. **Penalty weight, per head** (monotone, signed integral): lambda* = the
   lambda4 = lambda5 value with the highest validation pooled R2 among
   non-degenerate fits.
3. **S3 form**: for each form, lambda5* = highest validation pooled R2
   (lambda4 = 1000). The recommended form is the one whose selected cell
   has the lower validation mean|theta(7.6)|, unless its validation pooled
   R2 is lower than the other form's by more than 0.01, in which case the
   higher-R2 form is recommended. The rule rewards adherence to the
   boundary condition only at negligible cost in fit; it does not claim
   that adherence is accuracy beyond pF 4.19.
4. **Stage 2 replication** (seeds 2027, 2028): the four factorial cells
   (monotone / signed integral x physics off / on, published weights), the
   lambda* cell of each head, and the selected cell of each S3 form.
5. **Test**, scored once in r04: every factorial cell (including sigmoid),
   every selected cell, at every seed it was fitted at; Rosetta H2 and H3
   on exactly the same records.

## Amendment 1 (2026-11-30, after stage 1 was stopped)
**Not pre-registered.** It was written after seeing the validation results of
14 stage-1 fits (3 without physics, 11 with) and of a 5-cell ablation. The
test partition had not been read. It is recorded here because it changes the
penalty weights and the selection rule.

**Why.** All 11 physics fits did badly on validation (pooled R2 at most 0.39,
against 0.77 without physics), and predictions hardly varied between soils, for
lambda4 = lambda5 from 1 to 1000. Ablation (r02b, monotone head, 30 epochs,
one seed): with S1 at weight 1 and the data term at 1 x MSE the fit collapsed,
with or without S4; without S1 it did not; with the data term x 10 it did
not. One seed and 30 epochs: this locates S1's weight relative to the data
term as the trigger in this setting, and does not establish a mechanism.

**What changes.**
* gamma in {0.01, 0.1, 1} multiplies lambda3-lambda6 together. The
  lambda4 = lambda5 sweep and the lambda5 sweep of stage 1 are replaced; the
  fits already done are reported as run.
* S3 equality form at each gamma (monotone head).
* Compiled training step. Equal to the eager step to 9e-8 in predictions on
  a small fit without dropout; dropout draws differ, so gamma = 1 and
  no-physics fits (eager) and new fits (compiled) are not bit-comparable.
* A fit is also **degenerate** if spread_ratio < 0.5 (SD of predictions over
  SD of observations, same validation records at pF 2.5).
* **gamma, per head**: highest validation within-suction R2 among
  non-degenerate physics fits. This rule favours weak penalties by
  construction; a choice at the edge (0.01) is reported as such, with the
  whole table, and the physical audit is reported beside it.
* **S3 form** (monotone head): each form at its own gamma, chosen as above;
  between forms, original rule 3 applies unchanged. Written 2026-11-30 about
  14:30, with no gamma < 1 and no equality fit finished.
* Stage 2 replicates the four factorial cells at gamma = 1 and the selected
  cells. Sigmoid gamma is reported, not replicated.
* Curves that go negative at the dry end are reported, not repaired.

## Amendment 2 (2026-11-30, about 21:40, after amended stage 1 finished)
**Not pre-registered.** Written after seeing all 15 validation results of the
amended stage 1. The test partition had not been read.

**Why.** Training stops after 5 validation checks (25 epochs) without
improvement, or at the cap of 80 epochs. Five fits ended at the cap and
could have continued: monotone without physics (best epoch 65), monotone
gamma = 0.01 and 0.1 (both 80), monotone equality gamma = 0.01 (80), integral
gamma = 0.01 (70). The other ten stopped by early stopping or at epoch 80 with
the patience already used up, so a higher cap would not change them.

**What changes.** Cap 80 -> 300 epochs, for stage 1 and stage 2; patience and
everything else unchanged. The five fits are repeated from scratch with seed
2026 and their 80-epoch versions are kept in models/ep80/ and reported. The
no-physics monotone fit is now compiled (it was eager). All selection rules
and the 0.5 spread threshold are unchanged, and r03 is run again on the 15
results. A fit that still ends at 300 is reported as capped.

**Notes after the refits (2026-12-01, no rule changed).**
* The monotone fit without physics, repeated (compiled, cap 300, stopped at
  epoch 90), has byte-identical weights to the eager 80-epoch fit. The
  statement in Amendment 1 that dropout draws differ is wrong for this cell.
* The integral gamma = 0.01 fit, repeated with the same seed, diverged from
  the first run by rounding (about 1e-8 in the first epoch loss) and stopped
  earlier (best epoch 45 against 70). Fits with physics are therefore not
  exactly reproducible on this machine; that pair differs by 0.010 in
  within-suction R2. No fit reached the cap of 300.

**Stage 2 started 2026-12-01**, 7 configurations x seeds 2027 and 2028, cap
300, grid not extended below gamma = 0.01 (decided by the author with the
edge-of-grid result known). Test partition not read.

**Stage 2 interrupted 2026-12-01** by a restart of the machine (between about
20:15 and 22:14), with 11 of 14 fits done. The 3 unfinished fits restarted
from scratch at about 22:35; nothing else changed.

**Test scored (r04) 2026-12-02 08:35**, once, after a dry run of the
whole script with the validation partition in place of test (output kept out
of the models folder). Rosetta parameters come from the USDA ROSETTA web API
(soilDB::ROSETTA).

**Rosetta audited on the dense curve (r05) 2026-12-02 08:56**, after
r04: same horizons, pF grid and thresholds as the network audit. r04's own
Rosetta audit used parameter-based definitions and is not comparable. Reads
test predictors only; nothing is chosen.

## Amendment 3 (2026-12-02, about 17:50, after the test partition was scored)
**Not pre-registered.** Written after r04 and r05 had scored the test
partition and after the manuscript had been drafted from those results. It
answers two objections a reader can raise against the design as run, and adds
an external check of the dry end. Nothing reported so far is withdrawn or
re-run under different rules; everything below is added to it.

**(a) The gamma grid is extended to 0.001.** gamma* = 0.01 was the smallest
value tried, so the selected weight sat at the edge of the grid. One fit per
stage-1 physics cell at gamma = 0.001: monotone, integral and sigmoid heads
(inequality form) and the monotone head with the S3 equality form; seed 2026,
cap 300 epochs, everything else as in stage 1. The no-physics fit of each head
is the limit gamma = 0, so with this extension the grid {0, 0.001, 0.01, 0.1,
1} has no open lower edge.
* The selection rules are applied unchanged (r03) to the enlarged stage-1
  table.
* If gamma* does not change, nothing else is fitted and the test results
  stand as reported.
* If gamma* moves to 0.001 for a head (or form), that cell is replicated at
  seeds 2027 and 2028 and scored on the test partition. **That is a second
  reading of the test partition, after the first was seen**; it is reported
  as such, beside the gamma = 0.01 test results, which stay in the article.

**(b) The ablation is repeated with the training regime of every other fit.**
The original ablation used one seed and 30 epochs. It is repeated for all
five cells at seeds 2026, 2027 and 2028, with the cap of 300 epochs and the
same early stopping as r02 (validation every 5 epochs, patience 5 checks,
best weights restored). Validation only; the test partition is not read.
The 30-epoch ablation stays in the record (models/ablation/) and the new one
is written to models/ablation_v2/. The question is unchanged: which term,
switched off, prevents the collapse. The answer is read from the spread
across soils (SD at pF 2.5) and the spread ratio, over three seeds.

**(c) External check of the dry end.** The Lab Data Mart has no measurement
drier than pF 4.18, so the predicted dry end (pF 4.2-7.6) has not been
compared with data. An external dataset with measured water content above
pF 4.2 and the five predictors will be sought, subject to: public online
access, a licence that allows the use, measured (not estimated) water
contents with a stated suction. The dataset, its filters and the metrics are
fixed in a note below **before** any prediction is computed on it. The models
are used as fitted: no refit, no recalibration, no selection on these data.

**Amendment 3 fits started 2026-12-02 about 17:55**: the four gamma = 0.001
stage-1 fits (r02_fit.R, one worker) and the 15 ablation fits
(r02c_ablation_seeds.R, two workers). The r03 outputs as they stood before
amendment 3 (validation_results_g, selection, stage2_jobs, seed_summary) are
kept in models/pre_a3/.

**Note to amendment 3c, the dry-end dataset (2026-12-02, shortly before 18:00,
written before any prediction on it was computed).**
* **Data.** Hohenbrink, T. L., et al. (2023): Soil hydraulic characteristics
  in a wide range of saturation and soil properties. GFZ Data Services,
  https://doi.org/10.5880/fidgeo.2023.012, CC BY 4.0 (stated in the data
  description and in the DataCite record). Undisturbed 250 cm3 rings from
  German research institutions; drying branch by HYPROP evaporation, dry end
  by WP4C dewpoint (pF 4.0-6.3). Units as documented: theta cm3 cm-3, pF =
  log10(cm), BD g cm-3, Corg % mass, texture % mass with USDA fractions
  supplied. Retrieved at run time by r06; the 7z archive is checked against
  SHA-256 8aa1630d...41e68e. Independent of the NCSS data.
* **Samples.** Every sample with USDA sand/silt/clay, BD and Corg present and
  at least one WP4 point at pF > 4.2: 429 samples, 1,177 dry-end points
  (pF 4.2-5: 395; 5-5.5: 204; 5.5-6.3: 578). Eight samples have a
  predictor slightly outside the range of the training partition (sand 7,
  silt 2, BD 1; the min-max scaling extrapolates linearly); they are kept in
  the primary set and excluded in a third, sensitivity set. No observation
  is removed for its value.
* **Primary set:** all 429 samples, theta as reported (per core volume).
  **Sensitivity set:** samples whose stone content is recorded and <= 5 %
  (164), because stones lower theta per core volume while the NCSS data are
  fine earth.
* **Transfer reference.** For the same samples, the HYPROP drying curve
  interpolated (linear in pF, inside each sample's measured range only) at
  the seven NCSS suctions up to pF 3.8. This measures how well the models
  transfer to these soils where they were trained, so that the dry-end error
  can be read against it.
* **Models.** Every fit r04 scored (all seeds), any cell added by amendment 3a,
  and Rosetta 3 with bulk density (H3) from the USDA ROSETTA API, all
  evaluated at the measured pF of each point. No refit, no recalibration,
  nothing selected.
* **Metrics**, at dry-end points (pF > 4.2), overall and by band (4.2-5,
  5-5.5, 5.5-6.3): bias (predicted minus measured), RMSE, MAE, pooled R2, and
  the share of predictions below zero. Paired differences between models
  in RMSE and bias, with 95 % intervals from 1,000 bootstrap resamples of
  samples (all points of a sample kept together), seed 2026.

**r06 run 2026-12-02 18:01** on the 23 fits r04 scored and Rosetta 3 (H3); it
will be run again, unchanged, once the amendment-3a fits exist, to add them.
The first run's output is kept as models/dry_end_results_run1.rds.
**r06 re-run 2026-12-02 18:40** only to also save the list of samples outside
the training range; the metric table and the bootstrap are identical to the
first run.

**Pipeline for amendment 3a and 3b (2026-12-02, about 22:00).** Written while
the last gamma = 0.001 fit (monotone, S3 equality) was still running and
after the validation scores of the other three gamma = 0.001 fits had been
read from their result files (monotone and integral: not degenerate and above
their gamma = 0.01 fits in within-suction R2; sigmoid: collapsed). Code changes
only; no rule changes:
* r03_select.R expects 19 stage-1 fits instead of 15 (the four 0.001 cells).
* r03b_seeds.R and r04_test.R keep the configurations selected before the
  amendment (read from models/pre_a3/) beside any newly selected one, so the
  gamma = 0.01 results stay in the record as the amendment requires. r04
  re-scores those fits on the same records with the same bootstrap seed; their
  rows must come out identical to models/pre_a3/test_results.rds, which is
  checked before anything is reported.
* r03c_ablation_summary.R summarises models/ablation_v2/ over seeds (validation
  only); a fit counts as collapsed when its between-soil SD at pF 2.5 is below
  0.01, the threshold used for the first ablation.
* figures_v3: Figure 4a and Table 4 show the three-seed ablation, with the
  first one-seed, 30-epoch run drawn beside it.

**Amendment 3 run log (2026-12-02 to 2026-12-03).**
* The chain that was to run r03 after stage 1 failed at once: it called r03
  without PTF_LDM_DIR, so r03 tried to write to a directory that does not
  exist and stopped before writing anything. Re-run with the variable set.
* r03 (2026-12-02, 23:53) on the 19 stage-1 fits: gamma* = 0.001 for
  the monotone and the signed head (validation within-suction R2 0.6073 and
  0.5959), none for the sigmoid head (all degenerate); S3 form recommended:
  inequality (equality at its own gamma* = 0.001 lost 0.018 of pooled R2).
  r03 flags 0.001 as the edge of the grid; it is the smallest positive scale,
  and the fit without physics (gamma = 0) scored lower for both heads.
* Stage 2 fitted the three new cells (monotone inequality, monotone
  equality, signed; gamma = 0.001) at seeds 2027 and 2028; the cells fitted
  before the amendment were skipped as done.
* r03 was run a second time after stage 2 (2026-12-03, 04:20), only to rebuild
  validation_results_g.rds from all result files (its selection uses seed
  2026 alone and printed the same output); then r03b, r04 and r06.
* r04: the 27 rows of models/pre_a3/test_results.rds were reproduced exactly
  (largest absolute difference 0); the nine gamma = 0.001 fits were added.
  This is the second reading of the test partition the amendment provides
  for; both readings are reported.
* r06: re-run unchanged; it picked up the gamma = 0.001 fits.
* r02c / r03c: all 15 ablation fits finished; summary in
  models/ablation_v2_summary.rds. all_on and no_S4 collapsed at 3 of 3
  seeds; no_S1, S2S3 and data10x separated at 3 of 3.

## Amendment 4 (2026-12-03): S1 recomputed on one curve per soil

**Why.** A pre-submission review found, and a controlled test confirmed
(soilFlux tests/testthat/test-review-fixes.R), that S1 in soilFlux 0.2.0 took
its second difference across knots that were separate rows of the batch, each
with its own dropout mask in training. The three values of a difference came
from three thinned networks, so S1 measured mask noise as well as curvature:
an exactly linear curve scored about 0.87 per pF^2 (30 readings, range
0.67-1.15) with dropout on and 1e-6 with it off. Every physics fit in
`models/` (stage 1, stage 2, both ablations) was trained with that S1.
soilFlux 0.2.1 evaluates S1 with dropout off (`s1_dropout = FALSE`; gradients
still flow; the data term and S2-S4 keep dropout). `s1_dropout = TRUE`
reproduces 0.2.0.

**What is re-run, in a new tree `models_a4/` (PTF_MODELS=models_a4).** Every
rule of amendments 1-3 applies unchanged; only S1 differs.
* Stage 1, seed 2026: the 16 physics cells (three heads x gamma in {1, 0.1,
  0.01, 0.001}, inequality; monotone equality at the same four gammas).
* Stage 2, seeds 2027 and 2028: gamma in {1, 0.01, 0.001} for the monotone
  and signed heads, inequality, **whatever r03 selects**, plus any cell r03
  selects that is not among them.
* Ablation (r02c), seeds 2026-2028: the cells that contain S1 (all_on, no_S4,
  data10x).
* **Not refitted, copied from `models/`:** the six no-physics fits and the
  no_S1 and S2S3 ablation fits. Their loss does not contain S1 (S = 0, or
  lambda3 = 0), so the correction cannot change them except through the
  random-number stream.

**Fixed before any corrected fit exists.**
* Selection: r03 as amended, on validation.
* Test (r04) and the external dry end (r06) score, for both integral heads,
  the no-physics fits and the inequality fits at gamma = 1, 0.01 and 0.001,
  every seed, plus any selected cell; Rosetta as before. This list does not
  depend on the corrected results. It is the third reading of the test
  partition; all three are reported.
* Interpretation. If all_on and no_S4 still collapse with S1 corrected, the
  collapse is not an artefact of the mask noise and its conditions are
  reported. If they separate, the collapse in `models/` is reported as the
  interaction of S1 with dropout, a methodological finding, and not as a
  property of the published coefficients.
* Gradient norms of each loss term (data, lambda3 S1, lambda4 S2, lambda5 S3,
  lambda6 S4) before any clipping, at initialisation and at the saved
  weights of the gamma = 1 fits, with S1 in both forms, are computed by
  r07_gradients.R, which reads training data only.
