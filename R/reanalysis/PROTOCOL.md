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
