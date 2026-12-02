# Manuscript 5: spatial uncertainty and sensor comparison plan

**Status (updated 2026-11-23): Phases L0, L0b, L1 (`phaseL1_r3_`), L2 (`phaseL2_r3_`), L3 (`phaseL3_`), Step A1 / Phase L3b-1 (`phaseL3b1_r2_`), Step A2 / Phase L3b-2 (`phaseL3b2a_` + `phaseL3b2b_`), and Step A3 / Phase L3b-3 (`phaseL3b3a_r2_` + `phaseL3b3b_`) are completed and independently audited (`PASS`; `1,141` regular files frozen). In Step A3 (`phaseL3b3a_r2_` + `phaseL3b3b_`), we ran strictly causal (`lag <= 0`) local-GPU Super-Resolution (`SR 3 m` RGB + `SR 6 m` B5/B8A, `234 computePixels`, median `SR 6 m r = 0.9816`) alongside causal 365-day `HLS+S1` phenology, `USGS 3DEP 1 m` elevation, local stage/depth, `GEDI` (`2/6`), and `SAV` bio-optics. Under `LOSO_SITE`, free `SR` (`M_FUSE_SR_S2SWIR_S1` / `M_SR_*`) matched or significantly beat paid `PS 3 m` (`M_FUSE_PS_S2SWIR_S1`) and native `S2` on `EXP1E` `DEAD_SHOOTS_M2` (`R² = +0.4996`, `p = 0.0203` vs `PS`, `0.0368` vs `S2`), `MK2017 C10` `T4_LIVE_FRAC` (`+0.4875` vs `-0.0106`, `p = 0.0187`), `MK_LAI` (`p = 0.0398` vs `PS`), and `REGIME_HIGH_DEAD_SHOOTS` (`bAcc = 0.8082, AUC = 0.8213, p = 0.0259`); `PS C20` retained an edge on `MK2017 C20 T4_LIVE_FRAC` (`+0.5798` vs `+0.4936`, `p = 0.631`) and `T2_CANOPY_LD_C` (`+0.1992` vs `-0.0545`). Operational thatch/dead-shoot screening (`bAcc = 0.730–0.808, p = 0.026`) and nested `365d` `AWD_CM` depth mapping (`+0.4953, p = 0.0057`) are supported, whereas cross-cohort continuous `Phase L4` landscape carbon mapping remains unauthorized until multi-cell SFWMD `DBHYDRO` API stage (`client_id`/`client_secret`) and Tier B 3D/`RTK-GNSS` upgrades close cross-basin transfer.**
This revision incorporates external audit closures through Phase L2, locked `Before L3` investigator decisions (section 12), the closed Phase L3 grouped-experiment protocol (section 11), and an operational Agency Field-to-Satellite Co-Design Protocol (section 14). Earlier analyses and their preregistrations remain unchanged.

## 1. Purpose and questions

Relate field measurements of wetland vegetation dry biomass and carbon to
Sentinel-2 (S2), PlanetScope surface reflectance (PS-SR), and frozen
super-resolved Sentinel-2 (SR) outputs. Ask:

1. How accurately can each product predict a clearly defined field target
   relative to a training-fold mean baseline?
2. On the *same eligible harvests*, do products differ in out-of-sample errors?
3. How sensitive are features and, where feasible, predictions to plausible
   reference-location errors, spatial support, image quality and acquisition
   timing?
4. Only if sufficient external evidence and validation support it, can the
   resulting models be used to explore spatial and temporal patterns?

Finer grids may reduce mixing but increase sensitivity to coordinate errors.
These are empirical questions, not assumed advantages. Generated details are
not independent measurements of field conditions.

## 2. Evidence and limits to carry forward

Artifact root for prior evidence:
`/home/eamurciab/.copilot/session-state/5a3a73f3-46bb-4e27-a46e-abc0db4a6255/files/`.
Use exact named inputs below; do not broadly search without authorization.
Companion living knowledge base (non-authoritative; never overrides approved
phase protocols):
`/mnt/TOSHIBA_EXT1/PhD/SR/docs/manuscript/Manuscript_5_Biomass_RS_Estimation/METHODOLOGICAL_LEARNINGS_AND_AGENT_PLAYBOOK.md`.

* `phaseK2_pspoint_protocol.md`, `phaseK2_pspoint_candidates.csv` and
  `phaseK2_pspoint_units.csv` preserve the 2016-2017 provisional point screen.
  The K3 grid table supports identical band grids within the 32 sampled assets.
  The user supplied Planet specifications and Planet's UDM documentation
  describe the UDM schema; the delivered Q-band positional mapping, actual
  mask processing history and apparent pre-2018 availability discrepancy are
  still unverified. Keep the existing Q rule as a provisional exploratory
  assumption; do not claim independent mask certification.
* K2 found 33 PS-SR reference units with a point pass out of 42 units, not
  33 independent observations or verified quadrat matches. Of the 33 selected
  images, signed image-minus-harvest lags are +7 days for 16, -7 days for 8,
  -4 days for 8 and 0 days for 1. Thus 24 are at an *absolute* lag of 7 days,
  not 24 at +7 days. A point pass is not a
  neighborhood-quality pass. Preserve K2's original protocol; its class-sum
  wording is over-strict for blackfill. Do not silently rewrite prior results.
* `phaseK4_targetaudit_source_rows.csv`,
  `phaseK4_targetaudit_target_feasibility.csv` and
  `phaseK5_targetdefinitions_sav.csv` /
  `phaseK5_targetdefinitions_typha.csv` record current field evidence. The
  16 constructible Typha live-leaf reference units span 11 S2 reference
  pixel-dates; all selected PS images are 4-7 days from harvest. The 17 SAV
  recorded-species sums do not establish community completeness; Chara TC
  versus organic carbon is unresolved for 16. Raw dry weights are not
  independently verified. Typha-specific live-plus-dead pairs for three
  mixed-species keys are a possible new definition, not the registered T3/C3.
  At STA2 C1 F3 on 2016-09-22, K4 flags quadrats 1-4 as mixed-species:
  Nymphaea is recorded at quadrats 1-3 and Cladium at quadrat 4. K4 also
  flags eight C200 SAV keys as mixed-species. Preserve these flags and the
  component evidence; a Typha-only target does not imply a Typha-only
  optical footprint, and a field species flag is not an imagery mask.
* Phase G/H5/I comparisons on the earlier 2018-2019 cohort were inconclusive;
  they are not prospective results of this plan. Respect their existing
  selections and targets; do not silently relabel or replace them.
  `phaseF_ps2_extraction.csv`, `phaseH3e_sr_sequences_flagged.csv`,
  `phaseH4_sr_step4_validation.csv` and
  `phaseI_c_preregistration_addendum_carbon.md` provide lineage starting
  points. Verify availability and hashes before using them; missing evidence is
  unresolved, not reconstructed by assumption.
* **Frozen SR model scope (updated 2026-11-18):** By investigator decision
  (section 12), new L-series SR work evaluates **only the frozen primary full
  model** (`/mnt/TOSHIBA_EXT1/PhD/SR/checkpoints/multires_multioutput_schedPer_t0.5_adaptive_learnedUps_full/best_model.pt`,
  expected SHA-256
  `b3161eb9c96514890e5a62c502ec25bd8cc6ef4d965beb5f73b59eeac39c2ae5`),
  excluding the No-SE ablation from new analyses while leaving historical
  `Phase H4/H5` files untouched. It outputs RGB on the nominal 3 m branch,
  and NIR plus red edge on the nominal 6 m branch (previously `~2.73 x 3.03 m`
  and `~5.45 x 6.06 m` on `0.007`-degree tiles; exact sizes and transforms must
  be calculated per tile). Output spacing is not proven effective spatial
  resolution. NIR input is S2 B8A and red edge is B5; verify the checkpoint
  and band mapping before reuse. SR has no SWIR output.
* **SR training period and cross-era provenance (verified in Phase L0b, 2026-11-18):**
  Phase L0b audited 100% of all `46` chunk pickles (`6,839` samples across
  `TRAIN_FIT=5,346`, `VAL_CHECKPOINT_SELECT=100`, `TRAIN_EXCLUDED_BAD=26`,
  `TEST_EVAL=1,360`, `TEST_EXCLUDED_NAN=7`) and verified that all `41,034` S2
  and Planet frame dates lie strictly within **`2022-01-30` to `2024-12-22`**
  (`0` exact-date field overlaps; chronological gaps of `1,642–1,966` days for
  `K2` and `832–1,420` days for `PHASE_F` harvests; `815` days from the latest
  `H3e` third frame to `2022-01-30`). All `5` STA builders, auth helpers, and
  `H4` inference scripts use `COPERNICUS/S2_SR_HARMONIZED` with
  `np.clip(DN / 10000.0, 0, 1)` (`0` raw `COPERNICUS/S2_SR` references),
  clearing the post-Jan-2022 `PB 04.00` `+1000` BOA offset risk. Three verified
  constraints remain: (1) SR trained on `2022–2024` 8-band SuperDove
  (`PSB.SD`: `B2, B4, B6, B7, B8`) targets differs radiometrically from
  `2016–2019` 4-band `PS2` field `PS_SR` observations; (2) `84` of `105` field
  units are `SAME_TILE_OTHER_YEAR` and `21` are
  `SAME_STA_NONOVERLAPPING_TILE_OTHER_YEAR` (zero cross-wetland spatial holdout);
  (3) `741/6,839` (`10.8%`) training sequences wrap circularly from late December
  to January of the same calendar year (`-362` to `-310` d gaps), confirming raw
  training gap quantiles are non-thresholding, and `100/100` `VAL_CHECKPOINT_SELECT`
  sequences intersect `TRAIN_FIT` tiles and dates within `2022–2024`. Also
  verified in `phaseD_outwindow_scene_check_quality_scene_ledger.csv`: `41/42`
  `K2` (`2016-09`) units fall on `SCL=9/10` in the `2016-09-18` S2 scene
  (leaving `1/42` qualifying K2 S2 unit on `2017-08-02`). In the `34` saved
  H3e records, `26` middle frames and all `34` third frames occur after harvest
  (max `+39` days).

## 3. Cohorts and field targets

Maintain distinct cohorts, identified by versioned manifest and stable original
harvest key, source-row IDs, coordinates, sensor, candidate, scene, pixel and
support IDs. Count harvests, reference positions, pixels, pixel-dates, sites,
campaigns and scenes separately; none alone proves independence.

* **Earlier-cohort branch:** preserve the existing 2018-2019 Phase G/H5/I
  cohort and reported results. Evaluate a new spatial-support analysis as a
  separate exploratory addendum, not a replication of the earlier
  preregistered hypothesis test.
* **New provisional branch:** inventory all 42 K2 2016-2017 units, including
  the nine without a PS-SR point pass. K4/K5 cover the 33 passing units only.
  Retain the 33-pass fixed-selection sub-branch separately; the nine are not
  thereby excluded from S2/SR or a future neighborhood-first assessment.
  Separate Typha live leaf from SAV and from all other datasets. Record overlap
  with earlier cohorts and between target types at clearly defined harvest,
  coordinate and pixel levels before reporting additional counts. Do not
  assume there is no overlap or that coordinate overlap equals harvest overlap.
* **Targets:** primary proposed target is Typha live-leaf dry biomass in
  g dry m-2; component TC-derived carbon in g C m-2 is a separate outcome.
  The recorded-species SAV sum is a separate exploratory target, not a
  demonstrated complete community total; label its carbon TC-based and
  distinguish the Chara carbonate question. Existing T3/C3 targets remain
  separate. Do not silently add the three mixed-species pairs; assess only
  under a separately approved new definition and report their identity.
* Report raw-weight trace status, TC source, area and target construction.
  Retain fallback-coordinate flags. Do not fill missing values unless a
  separately approved rule specifies how; any learned imputation must be
  fitted within training folds.
* Phase I historical `TC_FILLED` values use species-by-component campaign
  means (STA x harvest date). For new spatial/sub-campaign folds, do not
  reuse filled values that draw on held-out field chemistry. Prefer measured-TC
  evaluation; if a fill-based sensitivity is approved, estimate means only
  from training data, define the no-donor rule, flag any imputed evaluation
  targets, and report them separately. Do not alter historical Phase I results.

## 4. Spatial support: approved L1/L2 scenario subset and design caveats

Investigator-locked `L1/L2` choices (2026-11-18): **`P0` and `C10` are primary**;
**`C3` is retained only as an optional descriptive geometry/bloat check** (e.g.,
demonstrating coarse-first expansion on `S2 B8A` / `SR 6 m`); **`G3` is
dropped initially**. All retained supports remain nominal design specifications,
not measured GPS errors, coverage probabilities, field quadrat boundaries, or
optimized parameters:

| ID | Support | Status / Purpose |
|---|---|---|
| P0 | Native product pixel containing the proxy point | Primary location-at-reference scenario |
| C3 | Circle of radius 3 m around the proxy | Optional descriptive coarse-first bloat check |
| C10 | Circle of radius 10 m around the proxy | Primary broader common nominal geometry |
| G3 | Radial Gaussian, sigma 3 m, truncated at radius 9 m | Dropped from initial L1/L2 scope |

P0 is product-specific: S2 pixels, PS pixels and SR output cells need not
cover the same ground. C3, C10 and G3 use the same physical geometry for all
products and bands. Their *measurement supports* nevertheless differ because
the sensors have different point-spread functions, grids and acquisition dates.
A 3 m circle does not provide new 3 m information from S2 or 6 m SR. A kernel
is a weighting choice, not a validated distribution of the unknown true
quadrat location. Do not call scenarios confidence intervals.

Use projected metric geometry appropriate to each location. For each native
band/grid, calculate nonnegative cell weights by integrating the support's
uniform or Gaussian weight over cell-area intersection, including partial
cells. Record geometry, CRS, affine transform, cell indices, algorithm and
accuracy tolerance. Use a validated geospatial library, not hand-coded
longitude/latitude conversion. For G3, normalize weights over the full
truncated circle. Record the full intended weight before masking. For P0 use
the containing cell on each band's native grid; boundaries must follow a
documented deterministic convention.

For joint-band features, use an explicit common valid ground support, not
independently selected unmatching fragments. Where only partially valid support
remains, normalize by valid weight only *after* computing completeness against
the original intended support. Report each band's and the joint valid fraction.
Do not silently impute, replace failed reductions with zero, or extend an image
edge. A mathematically defined fractional overlap with a large pixel does not
make the large pixel a subpixel observation.

### Location perturbation

Investigator-locked `L1/L2` shifts relative to the reference (2026-11-18):
`(0,0), (+3,0), (-3,0), (0,+3), (0,-3), (+10,0), (-10,0), (0,+10), (0,-10)`
metres in **`EPSG:32617`** (`(+dE, +dN)` in projected UTM 17N metres). Use each
shifted location for all sensors and their bands for the same harvest. These
are structured stress tests, not samples from a known GPS-error distribution.
Each shift is an alternative realization of the same harvest, never a new
independent observation. Identify shared reference positions and apply the same
shift to all their linked records.

Report ranges and changes in valid coverage/features. If later approved,
distinguish (a) **held-out perturbation**, fitting each fold's unshifted
training data once and shifting only its held-out predictors, from
(b) **whole-workflow sensitivity**, refitting separately under each fixed
scenario with identical grouping and folds. Lock the eligible intersection
for direct scenario comparison and separately report scenario-specific losses;
never select the best-performing shift or radius. Unknown plot boundaries do
not constrain offsets until supported by campaign-specific evidence; disclose
that some scenarios may lie outside the actual sampled plot.

## 5. Multiresolution features and fair sensor comparisons

### 5.1 Band and index rules

* Save reflectance, units, scale/offset, no-data masks, per-band source ID,
  bandpass, grid and processing version. Distinguish S2 surface reflectance,
  PS-SR, PS-TOA and SR outputs; never pool PS-TOA and PS-SR or treat generated
  SR as independent observed PS.
* RGB-only features may be summarized on the nominal SR 3 m branch; describe
  them as generated RGB features, not actual 3 m ground truth.
* For SR red/NIR or other mixed-resolution indices, use the **coarser 6 m
  NIR/red-edge grid**: area-weight aggregate the fine RGB band onto each
  actual coarse grid cell using the recorded transforms, never upsample NIR
  and present the index as 3 m. Require paired valid support and record
  overlap and masks. Compute the index from co-supported band reflectances.
  Apply the scenario weights to these coarse cells after aggregation; record
  the fine-cell footprint used for each coarse value, including any portion
  outside a small circle. This is a declared coarse-support approximation, not
  a claim that the index reflects only the nominal circle. Define an analogous
  coarser-native-grid procedure for S2 B8A indices. In P0, use the coarse cell
  containing the point for the paired bands.
* Candidate common feature definitions are NDVI = (NIR - red)/(NIR + red)
  and McFeeters NDWI = (green - NIR)/(green + NIR). For each scenario,
  calculate these from the weighted mean reflectances on the same support;
  mark zero or near-zero denominators unresolved under a locked numerical
  tolerance. Do not substitute the mean of pixel indices. An optional
  predeclared pixel-index summary is a different estimand and must not be
  conflated with the primary calculation.
* Use S2 B8A for a like-input comparison with SR NIR; S2 B8 (10 m) may be a
  separately labeled native-product comparison. PS NIR is not spectrally
  identical to B8A. Four-band PS2 does not provide red edge or SWIR: SR B5
  red-edge features are sensor-specific analyses, not a matched PS
  red-edge comparison. Do not compute Gao NDWI for SR without SWIR.

For an SR comparison intended to assess added value beyond multitemporal S2,
retain both the single target-frame S2 B8A comparator and an
`S2_3frame_B8A` comparator using exactly the SR input frames, without
super-resolution. Use matched bands, target scene, harvests and declared
ground geometry; log eligible support and frame-level validity. The proposed
simple baseline is the equal-weight mean of valid, co-supported reflectance
from all three frames on a declared native S2 grid before calculating indices;
lock alignment, masking, missing-frame handling and index order before use.
Reuse the inputs if available locally; log any additional data needs.
The comparison benchmarks the SR pipeline against a simple multitemporal
alternative; it does not isolate a pure spatial-resolution effect. If a
matched temporal comparator cannot be produced, report why and restrict the
claim to an end-to-end single-date versus multitemporal product comparison.

### 5.2 Estimands

1. **Common-nominal-geometry comparison:** same requested C3/C10/G3 geometry,
   matched harvests and declared predictor definitions for all compared
   products. Different pixels, masking and coarse-first aggregation can extend
   the contributing footprint beyond the request. Report actual contributing
   footprints, per-product band supports, masks and temporal differences;
   common geometry does not harmonize sensor physics.
2. **Product-specific support comparison:** P0 and, if approved, a defined
   support appropriate to each product. This measures a product-plus-support
   strategy, not an isolated sensor effect.

Consider a separately specified common-coarse-grid comparison where feasible.
It still does not equalize bandpasses, point-spread functions, acquisition dates
or effective resolution. Preserve native fine-grid RGB summaries as a distinct
potential feature family; do not fabricate fine-grid NIR. Before L1 the
investigator must approve the mixed-grid estimator, geometry, masks and
coverage policy. Demonstrate with analytical synthetic cases how fine pixels
outside a requested circle affect coarse-first values and validity.

For each comparison freeze the paired harvest intersection and folds before
fitting. Report the full availability funnel and performance on each product's
own eligible set separately as descriptive, not as the paired comparison.
Never choose a support, a cohort, a date or a product based on observed
biomass prediction accuracy.

## 6. Image selection, quality and temporal evidence

**Investigator-locked `L1/L2` selection & temporal policy (2026-11-18):** Keep
fixed `K2` point-pass PS selections first (since `32/33` K2 passes had only
one passing candidate, neighborhood-first reselection is deferred unless
separately authorized). Hold each of the 33 K2 point-pass PS assets fixed:
report a failed neighborhood as failed and never silently substitute another
asset. Preserve the remaining nine K2 units and their saved candidate outcomes
for S2/SR eligibility checks without inventing a PS selection.

Record signed `image_date - harvest_date` and `PS_date - S2_date` date
differences. Stratify pre/same-day (`lag <= 0`) versus post-harvest
(`lag > 0`) observations rather than dropping post-harvest rows upfront
(dropping `lag > 0` would discard `~83%` of `2018–2019` Phase F PS rows and
`~48%` of `K2` passes), particularly around `+7` days: harvesting itself
changes local cover, so post-harvest sequences remain strictly retrospective
and never operational monitoring.

For PS, retain raw B/Q, per-band masks and the exact K2 provisional rule.
For new support processing, classify mutually exclusive Q1-Q6 values as
contradictory when multiple classes are active; zero-class blackfill is not
itself contradictory. With valid analytic data and zero active classes, mark
quality unresolved, not clear. Q8 is a bitmask; Q8=0 and confidence >=80
are conservative protocol choices, not guarantees. Never declare a band good
from a numerical zero if its mask is missing. S2 quality must use its own
documented SCL/cloud and validity rules at their actual grids; SR needs validity
and quality provenance for **every** required input frame and both branches.

Partition the entire positive intended support weight, including off-grid
weight, in strict precedence—testing `INVALID_DATA` (off-grid, non-finite,
blackfill, analytic nodata) **before** `UNRESOLVED_QUALITY`—into mutually
exclusive passing (`W_pass`), invalid-data (`W_invalid`), rejected-quality
(`W_rejected`), and unresolved-quality (`W_unresolved`) categories. Zero-weight
cells do not affect the result. Unknown quality never counts as passing.
Report each weight, per-band and joint validity, intended denominator, image
edge and blackfill. **Investigator-locked coverage policy (2026-11-18):**
Primary paired comparisons require `100%` passing intended weight
(`W_pass = 1.0`, `W_unresolved = 0`); `>= 90%` (`W_pass >= 0.90`,
`W_unresolved = 0`) is logged strictly as an availability/attrition diagnostic
in L2 (not a primary pass threshold or Planet/field standard). Report both
per-product valid support sets and the paired intersection of valid ground area,
along with full attrition funnels. Define native-grid S2 quality and SR
input-frame/tile quality rules explicitly before L1. Never silently project a
coarse mask into finer independent quality information or tune thresholds
against biomass outcomes.

## 7. Frozen SR model and temporal provenance

Before any new inference:

1. Verify checkpoint path, SHA-256, architecture, normalization, model band
   order, output transforms, reprojection and tile georeferencing from code and
   metadata for **only the primary full SR model**
   (`checkpoints/multires_multioutput_schedPer_t0.5_adaptive_learnedUps_full/best_model.pt`,
   expected SHA-256
   `b3161eb9c96514890e5a62c502ec25bd8cc6ef4d965beb5f73b59eeac39c2ae5`; the
   No-SE ablation is excluded from new L-series analyses). Hash inputs and
   checkpoint. In addition, explicitly audit three cross-era technical checks:
   (a) **S2 Processing Baseline `04.00` (`+1000` BOA offset on `2022-01-25`)**:
   verify that `COPERNICUS/S2_SR_HARMONIZED` and identical `DN / 10000` +
   `clip[0, 1]` scaling hold consistently across `2022–2024` training and
   `2016–2019` inference; (b) **Planet target-sensor shift**: document `2022–2024`
   8-band SuperDove (`PSB.SD`: `B2, B4, B6, B7, B8`) training targets versus
   `2016–2019` 4-band `PS2` (`B1..B4`) field observations; and (c) **Tile-wide
   `.unmask(0)` + global pooling interaction**: verify `.unmask(0)` extraction
   versus `TemporalCrossAttention` global spatial pooling (`x.mean(dim=(-2, -1))`),
   requiring tile-level validity reporting in L1/L2.
2. Reproduce the training/inference tile geometry and record exact per-tile
   affine and actual metric spacing. Do not reuse the previous fixed S2-pixel
   overlap weights for new circles or offsets.
3. Build a three-frame manifest keyed by the **matched S2 target scene**, tile
   and sequence identity, with links to each harvest; never use the harvest
   date as the scene. The same target scene can have distinct sequences.
   Record all asset IDs, acquisition timestamps, frame order, gaps, cloud
   masks, tile bounds, missingness and the target-frame identity. The
   unresolved training chronology prevents treating gap statistics as
   validated acceptance thresholds; Phase L0b must scan 100% of all 46
   training chunk files rather than `H3e`'s `MAX_CHUNKS = 3` sample.
4. Check exact dates, sites, tiles and acquisition groups against SR training
   and any image evaluation splits using available manifests (`TRAIN_FIT`,
   `VAL_CHECKPOINT_SELECT`, `TEST_EVAL`, and excluded indices across all 6,839
   samples). Mark exact-date, same-tile-other-year,
   same-STA-nonoverlapping-tile-other-year, disjoint or unknown with evidence.
   Even when 100% of SR training dates fall in `2022–2024`, same-area training
   in `STA-2` and `STA-3/4` restricts claims to retrospective in-STA hindcast
   rather than cross-wetland spatial independence. Unknown overlap is not
   equivalent to no leakage.
5. Prevent test-field labels, target imagery selection or model selection from
   entering SR training, calibration or predictor tuning. Keep SR checkpoints
   frozen across all field folds. By investigator decision (section 12), if a
   sequence contains future observations, allow **retrospective** paired
   comparison and explicitly prohibit any operational or real-time monitoring
   claim. Operational past-only inference requires its own compatible training
   and validation.

## 8. Modeling and validation: conditional, not yet authorized

After feature availability is audited, lock a separate analysis protocol before
any fit. This is prospectively specified but informed by previous exploratory
results, not a fully blinded confirmatory study. Prespecify target, eligible
keys, scene-selection policy, support,
features, folds, metric, baseline and uncertainty procedure. Use exactly the
same paired field units and folds for each paired product comparison. Fit
scaling, imputation, feature selection and hyperparameter tuning only inside
training data. Never pool sensor reflectances into one model unless a new
explicitly justified harmonization experiment is approved.

Recommended scope for approval: training-fold mean plus one or two
predeclared linear spectral models for Typha live-leaf dry biomass; no random
forest or full product-by-support-by-shift regression matrix in the initial
L3 protocol. Keep SAV descriptive unless separately justified. Consider
2018-2019 grouped development with a separately frozen 2016-2017 Typha
temporal-transfer check only if product/target alignment and independent
group counts permit. Earlier inspection, shared sites and SR training overlap
limit what this check can establish; do not call it blinded or spatially
independent. If this design fails its feasibility gate, keep descriptive
results rather than forcing a fit. Do not choose model, target, support or
lag after looking at held-out results.

Keep each harvest and its alternative shifts and duplicated targets in the
same fold. Before fitting, define separate validation estimands and grouping
rules for prediction within a known scene, spatial transfer and temporal or
campaign transfer. Inspect actual shared feature footprints and SR input
context; shared unlabeled imagery is dependence but not automatically
field-label leakage. Report graph/cluster definitions and fold counts for each
proposed design; overlapping links may collapse the data into too few groups.
Leave-site-out and leave-scene/campaign-out answer different questions and
must not be described as equivalent. Test fold sizes, independent groups and
training variation. If the chosen design is infeasible, stop rather than
relax it after examining model performance.

Report paired out-of-fold RMSE and MAE against training-fold mean, both
product errors and paired differences on common observations, with units and
group counts. Any bootstrap or permutation must resample/exchange appropriate
independent groups and account for dependence, with method and limitations
specified before fitting. When group counts are too small to justify inference,
report descriptive groupwise results; no invented p-values or precise CIs.
No null result is proof of no difference. Explore uncertainty scenarios as
such; they are not calibrated prediction intervals.

## 9. Mapping and dynamics: a later conditional gate

No biomass or carbon map, trend, wetland-wide stock or deployment claim follows
automatically from a feasibility result. A later plan must establish external
or appropriately grouped validation, spatial/temporal transfer, geographic
and spectral applicability, target-domain and sensor-product consistency,
quality masks, valid observation coverage, ground-area integration and units.
Quantify observation gaps, seasonal effects, model extrapolation and uncertainty
before interpreting change. Future-frame SR cannot support a real-time claim.
Species-level leaf biomass is not total ecosystem carbon. If these conditions
are not met, stop at exploratory predictions or do not map.

## 10. Provenance and execution rules for every phase

* Work from explicit paths, read-only inputs and new versioned prefixes. Do
  not overwrite, alter, rename or silently rerun existing outputs. **Never
  rename failed-attempt outputs inside the artifact root to `.superseded*`**;
  stop on filename collisions or failures, preserve partial outputs as-is, and
  obtain an investigator-approved new sub-prefix (e.g., `phaseL1_r2_`) before
  retrying. Run bounded scripts synchronously in the foreground with streaming
  progress rather than issuing repeated identical polling commands.
* Before processing, save the phase protocol and SHA-256, hashes of applicable
  inputs and code, environment, dependencies, UTC time and parameters. Record
  model hashes, data rights, asset IDs and grid/quality definitions where
  relevant to that phase; mark unavailable evidence `UNKNOWN`, never invent
  it. **Never open, read, stat, hash, copy or log credential or key files**
  (specifically `/mnt/TOSHIBA_EXT1/PhD/SR/Auth/*.json`), and during offline
  phases **never `import` modules whose import path triggers live network/GEE
  authentication** (`AuthGEE.py`, `AuthGEESTAs34.py`, `ee`); inspect such
  code as UTF-8 text or Python `ast` only. Record any network calls and data
  downloads in online-authorized phases. Keep original input, intermediate and
  derived identities linked.
* Save row-level outputs and error/missingness tables, not just totals.
  Distinguish unavailable, masked, rejected, unresolved and processing error.
  **Every categorical summary table must iterate over the full predeclared
  enum domain and emit explicit `0` rows for empty categories** (never drop
  zero-count categories via sparse `GROUP BY` aggregation). Preserve original
  values and masks. Zero is data, never a missing-value substitute. Check all
  outputs after writing; emit nonzero exit on failure.
* Hash inputs again and compare before/after; record changes, missing paths
  and the scope of any recursive file snapshot. A self-hash must not be
  embedded in the same file. State separately what was independently checked.
* An audit uses saved outputs and independent calculations, not merely the
  producer's PASS flags. If evidence conflicts, pause that branch.

## 11. Staged implementation and independent audit

Each numbered phase is separately authorized, run once under a new prefix,
reported and audited before proceeding. No phase grants permission for the
next one. Agents should stop on ambiguous definitions, unavailable input
evidence or resource-intensive work not explicitly authorized.

### Phase L0: protocol and feasibility inventory, offline only

**Scope:** inventory and reconcile saved metadata only. No GEE calls, imagery
or pixel processing, spectral feature extraction, SR inference, fitting,
orders, downloads, cohort promotion, or changes to earlier selections.
Inspect only the named inputs below; do not broaden the search. No requirement
to verify checkpoint splits in L0: mark that evidence `UNKNOWN` until a later
explicitly authorized SR provenance audit.

**Required read-only inputs**, all under the artifact root in section 2:

1. `phaseK_toa_v2_units_input.csv`: complete 42-unit K2 reference roster.
2. `phaseK2_pspoint_units.csv` and `phaseK2_pspoint_candidates.csv`: both
   product branches, candidate outcomes and frozen point selections.
3. `phaseD_outwindow_scene_check_component_links.csv` and
   `phaseA_master_groundtruth.csv`: component links and source metadata,
   including for units not covered by K4. K4/K5 target assessments apply only
   to their recorded units and must not be extrapolated.
4. `phaseK4_targetaudit_target_feasibility.csv`: existing per-target verdicts.
5. `phaseF_ps2_extraction.csv`: existing earlier-cohort records; read identity,
   selected scene, pixel and status metadata, not spectral feature columns.
6. `phaseH3e_sr_sequences_flagged.csv`: saved earlier-cohort readiness and
   sequence evidence, not proof of readiness for a new unit.

If a required input is missing, preserve a manifest and explicit error record,
stop the affected inventory and report the missing path. Do not substitute
another file. Only infer what the input records actually establish; saved
selection/readiness does not certify current imagery or future processing.

**Output files**, using the new `phaseL0_` prefix in the artifact root.
Use UTF-8 CSV with headers, RFC-4180 quoting and stable deterministic sorting.
Retain source identifiers exactly; never manufacture a unique ID by rounding.
Use the literal `UNKNOWN` for unavailable values and `NOT_APPLICABLE` only
when applicability is established; do not silently leave missing values blank.
Append `missing_fields_status` and `missing_fields_reason`, in that order,
only to the six inventory tables (units, component links, target evidence,
branches, candidates and prior links). Use JSON objects keyed by field name
with sorted keys and `{}` when empty. Do not add per-field columns. Each
`UNKNOWN` reason must identify the named source and
missing field or failed/ambiguous join. Preserve known source states verbatim
and use CSV strings for missing numeric values rather than inventing numeric
sentinels. Source record keys
must identify exact rows, including stable file row numbers when no explicit
key exists; do not assume compound fields are unique. The tables are an
inventory, not an analysis-ready model dataset:

* `phaseL0_units.csv`: `cohort`, `source_unit_id`, `source_row_id`,
  `STA`, `cell`, `site`, `quadrat`, `harvest_date`, `reference_latitude`,
  `reference_longitude`, `coordinate_basis`, `coordinate_status`,
  `s2_reference_pixel_id`, `source_file`, `source_record_key`.
  One row per K2 roster unit; one row per Phase F `row_id`, retaining its
  Phase F `unit_id`. Distinguish an unavailable coordinate or harvest key
  from a nonexistent one. For Phase F do not derive coordinates from an
  undocumented unit-ID convention; record `UNKNOWN` unless an explicitly
  documented field establishes them. For all K2 rows `source_row_id` is
  `NOT_APPLICABLE`; Phase F `source_row_id` is its verbatim `row_id`.
  Take K2 `coordinate_basis` and coordinate status from the K2 roster, not
  the blank Phase D field. Prefix `cohort` values `K2` and `PHASE_F`.
* `phaseL0_component_links.csv`: `cohort`, `source_unit_id`,
  `source_row_id`, `harvest_key`, `component_record_id`, `source_row_ids_raw`,
  `master_pflux_row`, `species`, `component`, `mass_status`, `carbon_status`,
  `raw_mass_verification`, `component_complete_status`, `join_status`,
  `source_file`, `source_record_key`. Retain one row per component-link /
  master source-row match, including unresolved rows and duplicate matches.
  Restrict K2 links to Phase D rows whose exact `unit_id` is in the K2 roster.
  For Phase F use exact `row_id == phaseD.component_record_id`, then exact
  `phaseD.source_row_ids == master.pflux_row`; record both source locators as
  deterministic JSON arrays in `source_file` and `source_record_key`,
  preserve missing or ambiguous matches and mark successful links
  `PROVISIONAL_EXACT_ID_LINK`, not verified physical harvest identity. Do
  not parse a row number from the Phase F identifier. Record the original
  `source_row_ids` string; if its encoding is ambiguous do not guess a split.
  Map master `SPECIES`, `COMPONENT`, `status_mass`, `status_carbon`,
  `raw_mass_verification`, `status_component_complete` to the corresponding
  output columns. Do not infer identity from date alone.
* `phaseL0_target_evidence.csv`: `cohort`, `source_unit_id`,
  `source_row_id`, `harvest_key`, `target_definition`, `source_verdict`, `multiple_species_key`,
  `target_evidence_status`, `source_file`, `source_record_key`. Preserve every
  applicable K4 target row, mapping `feasibility_outcome` to `source_verdict`
  (not the unrelated K2 roster field of the same name) and retaining
  `multiple_species_key` verbatim. Emit one additional
  `UNKNOWN` target record per K2 unit with no K4 evidence and per Phase F
  record, with `target_definition` and `multiple_species_key` also `UNKNOWN`.
  For placeholder rows use the saved Phase D `harvest_key` via exact K2
  `unit_id` or Phase F `row_id == component_record_id`; require exactly one
  distinct nonempty key across those matches, otherwise use `UNKNOWN`.
  Never construct the key by concatenation. Do not compute targets.
* `phaseL0_branches.csv`: `cohort`, `source_unit_id`, `source_row_id`,
  `product_role`, `source_role_raw`, `candidate_count`, `branch_verdict`, `chosen_asset_id`,
  `chosen_signed_lag_days`, `source_file`, `source_record_key`. Preserve all
  84 K2 unit/role records, including zero-candidate branches and branches
  without a chosen asset. This table is the authoritative branch reconciliation.
* `phaseL0_candidates.csv`: `cohort`, `source_unit_id`, `source_row_id`,
  `product_role`, `source_role_raw`, `asset_id`, `acquired`, `signed_lag_days`,
  `point_status`, `selected`, `branch_verdict`, `selection_status`,
  `inventory_completeness`, `source_file`,
  `source_record_key`. Preserve each K2 candidate and its product role;
  never create a candidate ID for an empty branch. Join K2 `branch_verdict`
  from `phaseK2_pspoint_units.unit_branch_verdict` on exact
  `(unit_id, collection_role)`; record missing or ambiguous matches as
  `UNKNOWN`. Set K2 `inventory_completeness` to `SAVED_SCREEN_ONLY`, not
  proof of archive completeness. For each Phase F row emit one row for its
  saved PS selection (`chosen_asset_id`, `chosen_product_type`,
  `chosen_acquired`, `chosen_signed_lag_days`) and one for its saved S2 target
  (`s2_scene` as `asset_id`, `s2_signed_lag_days`, `source_role_raw` =
  `NOT_APPLICABLE`, `acquired` = `UNKNOWN`). For both set `selected` =
  `YES` when the saved ID is present, `selection_status` = `SAVED_SELECTION`
  in that case, and `inventory_completeness`, `point_status` and
  `branch_verdict` = `UNKNOWN`. If a saved ID is absent, mark selection
  fields `UNKNOWN` rather than inventing a selection. No neighborhood verdict.
* `phaseL0_prior_links.csv`: `cohort`, `source_unit_id`, `source_row_id`,
  `link_type`, `linked_cohort`, `linked_source_unit_id`,
  `linked_source_row_id`, `match_basis`, `evidence_status`,
  `source_sta`, `linked_sta`, `source_date`, `linked_date`, `source_scene`,
  `linked_scene`, `agreeing_fields`, `saved_sequence_frame_dates`,
  `saved_sequence_verdict`, `source_file`,
  `source_record_key`. `source_date` and `linked_date` are harvest dates;
  `agreeing_fields` is a sorted JSON array of matching known fields from the
  stated match key and available scene/date context. Never match on sentinels.
  Use only these `link_type` values:
  * `CROSS_EXACT_HARVEST`: K2 to Phase F, exact `(STA, cell, site, quadrat,
    harvest_date)`.
  * `CROSS_SITE_QUADRAT_DIFF_DATE`: K2 to Phase F, exact `(STA, cell, site,
    quadrat)` and distinct known harvest dates.
  * `CROSS_S2_PIXEL`: K2 to Phase F, exact `(STA, s2_reference_pixel_id)`.
    No scene/date match is implied; retain the scene/date context and use
    `UNKNOWN` for an unavailable K2 target scene. No separate K2-to-H3e
    cross-date pixel links.
  * `COORD_BASIS_UNKNOWN`: one per Phase F row, linked IDs `UNKNOWN`. Do not
    parse Phase F IDs for coordinates or form a Cartesian product.
  * `PHASE_F_H3E_SEQUENCE`: Phase F to H3e, exact `(STA, harvest_date,
    s2_location_pixel_id == pixel, s2_scene)`. Retain all matching H3e
    source rows; missing/ambiguous evidence status is `UNKNOWN` (one
    placeholder if no match). Preserve any matched historical verdict and
    frame dates verbatim, not as current readiness. H3e has no unit ID:
    `linked_source_unit_id` is `NOT_APPLICABLE`; use the H3e CSV record
    number as `linked_source_row_id` for a matched record (header = 1).
  * `K2_H3E_READINESS_UNKNOWN`: one per K2 unit, evidence/readiness `UNKNOWN`;
    cross-date shared pixels do not qualify as readiness evidence.
  * `WITHIN_SITE_QUADRAT_DIFF_DATE`: within either cohort, same
    `(STA, cell, site, quadrat)` and distinct known harvest dates; emit each
    unordered pair once in stable source-key order. No within-cohort
    shared-pixel pair rows.
  Emit one row per qualifying pair **per link type**. A missing link is
  not `NO_OVERLAP` when required fields are unknown.
* For product roles map K2 raw `SR` to `PS_SR` and `TOA` to `PS_TOA`,
  retaining the original in `source_role_raw`; use the same mapping for
  Phase F `chosen_product_type`. Use `S2_TARGET` for saved S2
  scene records. `PS_SR` is Planet surface reflectance, not super-resolution.
* `phaseL0_summary.csv`: `scope`, `metric`, `value`, `unit_of_count`,
  `source_table`, `note`. Derive every count from saved L0 tables; distinguish
  records, source units, harvest keys, coordinates, pixel-dates, candidates
  and unknowns. Audit expectations (not forced counts): 105 units (42 + 63);
  207 component-link rows (144 + 63 provisional exact links); 171 target
  rows (99 K4 + 9 K2 placeholders + 63 Phase F placeholders); 84 K2 branch
  rows; 289 candidate-table rows (163 K2 candidates + 63 PS selections + 63
  S2 scenes). For prior links reconcile counts by type and distinguish pairs
  from distinct units, pixels and H3e records. Report K2 signed selected lags.
* `phaseL0_validation.csv`: `section`, `check`, `expected`, `observed`,
  `result`, `detail`, where `result` is `PASS`, `FAIL`, `UNRESOLVED` or
  `RECORDED`. `phaseL0_input_manifest.csv`: `path`, `sha256`, `size_bytes`,
  `role`, `availability`. Also save the script and the standalone phase
  protocol.

**Execution and checks:**

1. Give the L0 executor only section 10, this L0 specification, the exact
   artifact root from section 2 and explicit authorization; do not hand it
   later phases. Before the run, save the phase protocol, input hashes, script hash, UTC
   timestamp, interpreter and parameters. Snapshot hashes for pre-existing
   regular files in the artifact root without following external symlinks;
   record the scope and verify after the run: zero modifications or removals
   among pre-existing files; new L0 outputs are expected additions and must
   all use the `phaseL0_` prefix. Refuse collisions and preserve partial files.
   Do not overwrite any input or silently rerun.
2. Validate K2 roster uniqueness, 42 x 2 product rows, all candidate records,
   Phase F `row_id` uniqueness and source join cardinalities. Compare the
   actual counts with the expectations above and report discrepancies.
   Check every source-linked key against the corresponding source table.
3. Preserve a row for each of the nine K2 non-passing units even if targets,
   assets, S2 availability or SR readiness remain `UNKNOWN`. Confirm K4's
   point-pass-only scope and never treat its absence as target ineligibility.
4. Validate that no K2 point-pass becomes a neighborhood pass, no missing
   link becomes `NO_OVERLAP`, and no field-coordinate or target-eligibility
   status is promoted. Confirm candidate rows are not collapsed by scene or
   coordinate alone. Count any duplicate or ambiguous links explicitly.
5. Save independent evidence locators and a discrepancy table or explicit
   `UNRESOLVED` validation rows. A failed invariant is `FAIL`, not PASS.
   Produce a compact report with counts and output hashes and stop. A
   separate auditor—not the producing script—recomputes selected joins,
   multiplicities and counts before L1 is considered.

**Phase L0 audit closure (2026-11-18):** Phase L0 ran once and passed its
independent read-only audit (`105` units = `42 K2 + 63 PHASE_F`; `207`
component links = `144 + 63 PROVISIONAL_EXACT_ID_LINK`; `171` target-evidence
rows; `84` K2 branch rows; `289` candidate/saved-scene rows; `245` prior links;
all `9` K2 point-fail units retained; `627/627` pre-existing file hashes
unchanged). One minor reporting omission—`phaseL0_summary.csv` did not emit an
explicit zero row for `CROSS_EXACT_HARVEST`—was independently verified as `0`
from saved harvest IDs (while `CROSS_SITE_QUADRAT_DIFF_DATE = 15` and
`CROSS_S2_PIXEL = 29` confirm cohorts are not spatially independent). Existing
`phaseL0_*` files remain untouched per section 10; `CROSS_EXACT_HARVEST = 0` is
carried forward here and enforced by the section 10 full-enum zero-row rule in
later phases.

### Phase L0b: offline SR provenance and radiometric gate (closed specification, separate authorization)

**Scope and hard prohibitions:** Offline read-only provenance audit of the
frozen primary full SR checkpoint, local training/preprocessing/inference code,
the combined training dataset (`11` STA-years, `46` chunk files, `6,839`
samples), and temporal/spatial overlap against the `105` Phase L0 field units.
**No GEE calls, no network calls, no imagery downloads, no pixel/feature
extraction, no SR inference on field tiles, and no edits to any pre-existing
file.** **Credential and import quarantine:** NEVER open, read, `stat`, hash,
copy, or log `/mnt/TOSHIBA_EXT1/PhD/SR/Auth/*.json`, and NEVER `import ee`,
`import AuthGEE`, or `import AuthGEESTAs34` (inspect `.py` files as UTF-8 text
or Python `ast` only). Run under a verified-idle artifact root with `phaseL0b_`
output prefix only; refuse filename collisions.

**Exact named read-only inputs:**

1. Under `/home/eamurciab/.copilot/session-state/5a3a73f3-46bb-4e27-a46e-abc0db4a6255/files/`:
   `phaseL0_units.csv`, `phaseL0_candidates.csv`, `phaseL0_prior_links.csv`,
   `phaseD_s2extract_pixel_samples.csv`, `phaseH2_sr_checkpoints.csv`,
   `phaseH3b_sr_tiles.csv`, `phaseH3d_sr_sequences.csv`,
   `phaseH3e_sr_sequences_flagged.csv`, `phaseH4_sr_step2_lr.py`, and
   `phaseH4_sr_step3_inference.py` (inspect `.py` files as text/`ast` only).
2. Under `/mnt/TOSHIBA_EXT1/PhD/SR/`:
   * Primary full checkpoint ONLY:
     `checkpoints/multires_multioutput_schedPer_t0.5_adaptive_learnedUps_full/best_model.pt`
     (expected SHA-256
     `b3161eb9c96514890e5a62c502ec25bd8cc6ef4d965beb5f73b59eeac39c2ae5`) and
     `checkpoints/multires_multioutput_schedPer_t0.5_adaptive_learnedUps_full/training_history.json`.
   * Training/model/eval code & configs (read as text/`ast` + JSON):
     `scripts/training/variants/multioutput_schedper/training_adaptive_residual.log`,
     `scripts/training/variants/multioutput_schedper/train_multires_temporal_multiOutput_schedPer_learnedUps.py`,
     `scripts/training/variants/multioutput_schedper/satellite_sr_model_v2.py`,
     `scripts/training/variants/multioutput_schedper/satellite_sr_model_v2_learned_upscale.py`,
     `scripts/evaluation/evaluate_models.py`,
     `scripts/evaluation/evaluation_config_20260218.json`,
     `scripts/training/prepare_all_stas_streaming.py`,
     `scripts/preprocessing/generate_sta2_grid_parallel.py`,
     `scripts/preprocessing/generate_sta34_grid_parallel.py`,
     `scripts/preprocessing/convert_dataset_to_5band.py`,
     `scripts/preprocessing/convert_dataset_to_5band_sta34.py`,
     `Auth/AuthGEE.py`, and `Auth/AuthGEESTAs34.py` (NEVER `import` Auth files).
   * Combined dataset metadata, exclusions, arrays, symlink & all `46` chunks:
     `data/sr_training/all_stas_combined/metadata.json`,
     `data/sr_training/all_stas_combined/bad_indices.npy`,
     `data/sr_training/5band_v3/combined/mmap` (inspect target with `os.readlink`
     ONLY; note the legacy `/media/eamurciab/TOSHIBA_EXT1/...` symlink target
     is unmounted here—do NOT alter the symlink, and read arrays directly under
     `/mnt/TOSHIBA_EXT1/PhD/SR/data/sr_training/all_stas_combined/`),
     `np.load(..., mmap_mode='r')` on `mmap_train/lr_20m.npy`,
     `mmap_train_clean/lr_20m.npy`, and `mmap_test/lr_20m.npy`, and **all `46`
     chunk `.pkl` files** enumerated in `metadata.json["datasets"]` (parse
     100% of `6,839` samples via pure-Python `StubUnpickler` skipping raw byte
     payloads `>= 65536` bytes so peak RSS stays `< 250 MB`; no `MAX_CHUNKS`
     subsampling).

**Deterministic checks and linkage rules:**

1. **Checkpoint, code & cross-era radiometry checks (`phaseL0b_checkpoint_and_code_audit.csv`):**
   Verify `best_model.pt` SHA-256, epoch/val_loss against `training_history.json`
   and `training_adaptive_residual.log`, `MultiOutputTemporalSRLearnedUps`
   constructor args and band order (`LR 10m = B2,B3,B4`; `LR 20m = B5,B8A`;
   `HR = [B2, B4, B6, B7, B8]` / SuperDove 5-band), `COPERNICUS/S2_SR_HARMONIZED`
   consistency across training preprocessing and `phaseH4_sr_step2_lr.py`,
   `np.clip(DN / 10000.0, 0, 1)` scaling (`PB 04.00` `+1000` offset safety),
   SuperDove vs `PS2` target-sensor shift, `.unmask(0)` + `TemporalCrossAttention`
   `x.mean(dim=(-2, -1))` global pooling interaction, and raw `mmap_train_clean`
   index identity (`5,446` clean-train rows matching `mmap_train` outside the
   `26` `bad_indices.npy` rows via `np.array_equal(..., equal_nan=True)`).
2. **Full `6,839`-sample split reconstruction & chronology (`phaseL0b_sr_sample_inventory.csv`, `phaseL0b_sta_gap_distributions.csv`):**
   Traverse `metadata.json["datasets"]` and `chunk_files` in listed order
   (`sample_id = 0..6838`). Reconstruct `perm = list(range(6839));
   random.Random(42).shuffle(perm); test_ids = set(perm[:1367])`. Map test rows
   sequentially (`0..1366`) to `TEST_EXCLUDED_NAN` (`7` `skip_indices`) or
   `TEST_EVAL` (`1,360`); map non-test rows (`0..5471`) to `TRAIN_EXCLUDED_BAD`
   (`26` `bad_indices.npy`) or sequential `clean_train_index` (`0..5445`), then
   reconstruct `torch.utils.data.random_split(range(5446), [5346, 100],
   generator=torch.Generator().manual_seed(42))` (`TRAIN_FIT` = `5,346`,
   `VAL_CHECKPOINT_SELECT` = `100`). For each sample extract `sequence_id`,
   `tile_id`, `tile_bounds`, `temporal_dates` (`s2_frame_dates`), `planet_dates`
   (`planet_frame_dates`), min/max dates, signed S2 frame gaps (`d[1]-d[0]`,
   `d[2]-d[1]`), and `all_dates_in_2022_2025` (`YES`/`NO`/`UNKNOWN`), plus
   STA-level min/p50/p90/max gap distributions vs `phaseH3e_sr_gap_summary.csv`
   (flagging unsorted or negative S2 frame sequences explicitly).
3. **Field-to-SR overlap (`105` L0 units, `phaseL0b_field_sr_overlap.csv`):**
   * For `PHASE_F` (`63` rows, `21` unique `s2_reference_pixel_id`), join
     `phaseH3b_sr_tiles.csv` on `s2_location_pixel_id`
     (`field_tile_bounds_status = SAVED_H3B_TILE`).
   * For `K2` (`42` units, `27` unique `s2_reference_pixel_id`), verify the
     unique `T17RNK` `EPSG:32617` 10 m transform `10;0;499980;0;-10;3000000`
     from `phaseD_s2extract_pixel_samples.csv`; mark the 23 pixels present there
     `DERIVED_FROM_SAVED_PHASED_PIXEL_TRANSFORM` and verify the remaining 4
     against K2 `(reference_longitude, reference_latitude)` via `pyproj`
     `EPSG:4326 -> EPSG:32617` (`floor((E-499980)/10)==col`,
     `floor((3000000-N)/10)==row` ->
     `DERIVED_FROM_VERIFIED_T17RNK_GRID_AND_K2_COORD`, or `UNKNOWN` on mismatch).
     Compute unrounded float64 `0.007°` bounds around `utm_to_lonlat(x0+5, y0+5)`
     matching `phaseH4_sr_common.py`, and format CSV bounds to 8 decimals.
   * Test exact float64 bounding-box intersection within normalized STA (`STA2 ->
     STA-2`, `STA34 -> STA-3/4`) across `TRAIN_FIT`, `VAL_CHECKPOINT_SELECT`,
     and all test samples; test exact date matches across all `6,839` samples
     (for `PHASE_F`: harvest, `s2_scene` date, and all 3 `H3e` frame dates ->
     `exact_date_match_status = VERIFIED_ZERO_TARGET_AND_SEQUENCE_DATES` if `0`;
     for `K2`: harvest date + `min_chronological_gap_days_to_any_sr_date` ->
     `HARVEST_DISJOINT_SCENE_PENDING_L2`, because target scenes remain `UNKNOWN`).
   * Allowed `overlap_classification` enum: `EXACT_DATE_OVERLAP`,
     `SAME_TILE_OTHER_YEAR`, `SAME_STA_NONOVERLAPPING_TILE_OTHER_YEAR`,
     `DISJOINT_STA_AND_YEAR`, `UNKNOWN`.
   * Allowed `permitted_sr_claim_scope` enum: `WITHHOLD_EXACT_LEAKAGE`,
     `RETROSPECTIVE_IN_STA_HINDCAST_POSTHARVEST_SEQ`,
     `RETROSPECTIVE_IN_STA_HINDCAST_PREHARVEST_SEQ`,
     `RETROSPECTIVE_IN_STA_HINDCAST_SCENE_PENDING_L2`,
     `DESCRIPTIVE_ONLY_UNRESOLVED`.

**Closed `Phase L0b` output files (`phaseL0b_` prefix in the section 2 artifact root):**
Use UTF-8 RFC-4180 CSV with deterministic sorting and explicit `UNKNOWN` /
`NOT_APPLICABLE` sentinels (`missing_fields_status` and sorted-key JSON
`missing_fields_reason` on `sr_sample_inventory` and `field_sr_overlap` only):

* `phaseL0b_checkpoint_and_code_audit.csv`: `check_id`, `component`, `source_file`,
  `observed_value`, `expected_or_reference`, `consistency_status`
  (`PASS`/`FAIL`/`INFO`/`UNRESOLVED`), `evidence_locator`, `note`.
* `phaseL0b_sr_sample_inventory.csv`: `sample_id`, `sta`, `dataset_year`,
  `source_chunk`, `chunk_sample_index`, `original_pool`, `pool_index`,
  `clean_train_index`, `split_role`, `sequence_id`, `tile_id`, `tile_lon_min`,
  `tile_lat_min`, `tile_lon_max`, `tile_lat_max`, `bounds_status`,
  `s2_frame_dates`, `planet_frame_dates`, `s2_min_date`, `s2_max_date`,
  `planet_min_date`, `planet_max_date`, `s2_gap_1_2_days`, `s2_gap_2_3_days`,
  `all_dates_in_2022_2025`, `missing_fields_status`, `missing_fields_reason`.
* `phaseL0b_sta_gap_distributions.csv`: `sta`, `split_scope`, `n_sequences`,
  `n_valid_3frame_s2`, `gap_metric`, `min_days`, `p50_days`, `p90_days`,
  `max_days`, `h3e_reference_p90_max`, `note`.
* `phaseL0b_field_sr_overlap.csv`: `cohort`, `source_unit_id`, `source_row_id`,
  `STA`, `harvest_date`, `s2_reference_pixel_id`, `field_tile_bounds_status`,
  `field_tile_lon_min`, `field_tile_lat_min`, `field_tile_lon_max`,
  `field_tile_lat_max`, `saved_s2_target_scene`, `saved_h3e_frame_dates`,
  `exact_date_match_count_all_splits`, `exact_date_match_status`,
  `spatial_sta_match_count_train_fit`, `spatial_sta_match_count_val`,
  `spatial_sta_match_count_test`, `spatial_tile_intersect_count_train_fit`,
  `spatial_tile_intersect_count_val`, `spatial_tile_intersect_count_test`,
  `min_chronological_gap_days_to_any_sr_date`, `overlap_classification`,
  `permitted_sr_claim_scope`, `missing_fields_status`, `missing_fields_reason`.
* `phaseL0b_summary.csv`: `scope`, `metric`, `value`, `unit_of_count`,
  `source_table`, `note` — **must emit explicit `0` rows across the complete
  predeclared enum domains** for `split_role`, `all_dates_in_2022_2025`,
  `overlap_classification`, `permitted_sr_claim_scope`, and `consistency_status`.
* `phaseL0b_validation.csv`: `section`, `check`, `expected`, `observed`,
  `result`, `detail`.
* Provenance files: `phaseL0b_input_manifest.csv` (`path`, `sha256`,
  `size_bytes`, `role`, `availability`), `phaseL0b_output_manifest.csv`,
  `phaseL0b_preservation_manifest.csv` (pre/post hashes of pre-existing regular
  files in the artifact root without following external symlinks),
  `phaseL0b_run_metadata.csv`, `phaseL0b_protocol.md`, `phaseL0b_producer.py`.
Stop after writing and verifying all outputs; an independent read-only audit must
pass before any SR-related L1 geometry or L2 inference begins. (A separately
authorized PS/S2-only prototype need not wait for this SR gate.)

**Phase L0b audit closure (2026-11-18):** Phase L0b completed and passed its
independent read-only audit (`43/43 PASS` in `phaseL0b_validation.csv`;
`21 PASS, 4 INFO, 0 FAIL` in `phaseL0b_checkpoint_and_code_audit.csv`): `46/46`
chunks (`6,839` samples, `88.1 MB` chunk-pass peak RSS via `SEEK_CUR` + lazy
`torch`); `0` split, raw-pickle (`530`-sample spot check), or `105`-unit overlap
mismatches; `100%` of `41,034` dates in `2022-01-30..2024-12-22` (`0`
`EXACT_DATE_OVERLAP`; `84` `SAME_TILE_OTHER_YEAR`; `21`
`SAME_STA_NONOVERLAPPING_TILE_OTHER_YEAR`); `COPERNICUS/S2_SR_HARMONIZED` +
`/10000` verified everywhere (`0` raw `S2_SR`); `630/630` pre-L0b top-level
files unchanged; `0` credentials accessed. All `48` `phaseL0b*` files (including
disclosed `.superseded_run*` prior attempts) remain frozen immutable; **Full SR**
is cleared for retrospective in-STA paired hindcast comparisons (`PHASE_F` as
`RETROSPECTIVE_IN_STA_HINDCAST_POSTHARVEST_SEQ`; `K2` target scenes still
pending L2 verification).

### Phase L1: geometry and quality prototype, closed specification (separate authorization)

**Scope and hard prohibitions:** Prototype and independently verify exact
native grids, `EPSG:32617` support weights, `9`-shift location perturbations,
`4`-way quality precedence, coarse-first mixed-grid aggregation, and ratio
index behavior on analytical synthetic cases plus an `8`-unit real-asset
prototype roster.
* **Zero access to biomass or carbon labels:** NEVER read or parse `dry_g_m2`,
  `carbon_gC_m2`, or any target value column from any table.
* **No modeling, reselection, or new SR inference:** Do not fit any regression,
  tune thresholds, substitute PS/S2 assets, or execute SR neural-network
  forward passes (reuse saved primary `phaseH4_sr_lr_*.npz` and
  `phaseH4_sr_out_*_primary.npz` arrays after SHA-256 verification).
* **Bounded read-only GEE access:** Initialize ONLY via `ee.Initialize(project="stas16to19")`
  (NEVER open/stat/hash `/mnt/TOSHIBA_EXT1/PhD/SR/Auth/*.json`; NEVER `import
  AuthGEE` or `import AuthGEESTAs34`). Fetch `computePixels` ONLY for the fixed
  assets of the `8` prototype units below, caching every native raster window
  with `.toFloat().unmask(-9999.0)` AND explicit `img.select(bands).mask().toFloat()`
  into immutable `phaseL1_patch_<patch_id>.npz` files before computing support
  weights. Run synchronously in foreground under `phaseL1_` prefix; refuse
  collisions; never rename failed outputs to `.superseded*`.

**Exact named read-only inputs** (all under section 2 artifact root):
`phaseL0_units.csv`, `phaseL0_candidates.csv`, `phaseL0_prior_links.csv`,
`phaseD_qualified_cohort_v3_ledger.csv` (*read ONLY metadata columns*
`component_record_id, reference_latitude, reference_longitude, coordinate_basis, coordinate_source`
*— NEVER read biomass/carbon*), `phaseD_s2extract_pixel_samples.csv`,
`phaseD_outwindow_scene_check_quality_scene_ledger.csv`,
`phaseF_ps2_extraction.csv` (*read ONLY identity, grid, and* `native_raw_B1..Q8`),
`phaseK2_pspoint_units.csv`, `phaseK2_pspoint_candidates.csv`,
`phaseH3b_sr_tiles.csv`, `phaseH3d_sr_sequences.csv`,
`phaseH3d_sr_candidates.csv`, `phaseH4_sr_inference_sanity_rows.csv`, and the
`4` `(pixel, target)` pairs `T17RNK_c5092_r7806_20180317`,
`T17RNK_c4938_r8006_20180317`, `T17RNK_c3243_r8088_20180511`,
`T17RNK_c3243_r8088_20191023` in `phaseH4_sr_lr_*.npz` and
`phaseH4_sr_out_*_primary.npz`.

**Fixed 8-unit real-asset prototype roster (selected strictly by metadata/geometry edge cases):**

* **`PF1`** (`PHASE_F`): `source_row_id = PFLUX-STA2-C1-A3-q1-2018-03-12-LIVE_LEAVES-r313`,
  `pixel = T17RNK_c5092_r7806`, `PS = projects/stas16to19/assets/STAs20162019/20180313_152427_0f51_3B_AnalyticMS_SR_clip_e316516e-62aa-4743-9882-1b9f8a75e982`,
  `S2 = 20180317T160509_20180317T160504_T17RNK`, `3-frame S2 = [20180302T160511_20180302T160508_T17RNK, 20180317T160509_20180317T160504_T17RNK, 20180322T160511_20180322T160508_T17RNK]`.
* **`PF2`** (`PHASE_F`, shared site/quadrat with K2): `source_row_id = PFLUX-STA2-C1-F3-q1-2018-03-12-LIVE_LEAVES-r354`,
  `pixel = T17RNK_c4938_r8006`, `PS = projects/stas16to19/assets/STAs20162019/20180313_152428_0f51_3B_AnalyticMS_SR_clip_e316516e-62aa-4743-9882-1b9f8a75e982`,
  same S2 target and 3-frame IDs as `PF1` at `PF2`'s pixel.
* **`PF3`** (`PHASE_F`, `0.32 m` from 10 m pixel edge; duplicate coord #1): `source_row_id = PFLUX-STA34-C3A-A16-q1-2018-05-07-LIVE_LEAVES-r414`,
  `pixel = T17RNK_c3243_r8088`, `PS = projects/stas16to19/assets/STAs20162019/20180509_155146_104d_3B_AnalyticMS_SR_clip_ebfbac8b-7e0e-4367-a87d-4fff18ff9006`,
  `S2 = 20180511T160511_20180511T160514_T17RNK`, `3-frame S2 = [20180501T160511_20180501T160513_T17RNK, 20180511T160511_20180511T160514_T17RNK, 20180605T160509_20180605T160508_T17RNK]`.
* **`PF4`** (`PHASE_F`, exact duplicate fallback coord with `PF3`, 2019): `source_row_id = PFLUX-STA34-C3A-A16-q1-2019-10-16-LIVE_LEAVES-r710`,
  `pixel = T17RNK_c3243_r8088`, `PS = projects/stas16to19/assets/STAs20162019/20191014_154203_0f31_3B_AnalyticMS_SR_clip_2fbe669a-aefd-479c-8fe0-9a7da29cfe79`,
  `S2 = 20191023T160511_20191023T160514_T17RNK`, `3-frame S2 = [20191003T160511_20191003T160513_T17RNK, 20191023T160511_20191023T160514_T17RNK, 20191102T160511_20191102T160514_T17RNK]`.
* **`K2_1`** (`K2` PS point-pass; S2 cirrus-rejected): `source_unit_id = 26.41711|-80.49098|2016-09-19`,
  `pixel = T17RNK_c5078_r7802`, `PS = projects/stas16to19/assets/STAs20162019/20160915_150932_0e19_3B_AnalyticMS_SR_clip_f262de79-71d0-4b29-8b7b-7699c4caf880` (`FIXED_K2_POINT_PASS`),
  `S2 = 20160918T160512_20160918T160506_T17RNK` (`DIAGNOSTIC_PHASED_REJECTED_S2`).
* **`K2_2`** (`K2` `ALL_CANDIDATES_REJECTED`, tested on 2 diagnostic PS candidates without selection promotion): `source_unit_id = 26.41672|-80.48953|2016-09-19`,
  `pixel = T17RNK_c5092_r7806`, `PS_a = projects/stas16to19/assets/STAs20162019/20160919_150951_0e0f_3B_AnalyticMS_SR_clip_f262de79-71d0-4b29-8b7b-7699c4caf880` (`Q7=44<80`),
  `PS_b = projects/stas16to19/assets/STAs20162019/20160924_151000_0e2f_3B_AnalyticMS_SR_clip_f262de79-71d0-4b29-8b7b-7699c4caf880` (`maskB=0` real edge/invalid-data check),
  `selection_role = DIAGNOSTIC_CANDIDATE_NOT_SELECTED`, `S2 = 20160918T160512_20160918T160506_T17RNK` (`DIAGNOSTIC_PHASED_REJECTED_S2`).
* **`K2_3`** (`K2` `ALL_CANDIDATES_REJECTED`; absent from `phaseD_s2extract_pixel_samples.csv`): `source_unit_id = 26.41737|-80.54911|2016-09-14`,
  `pixel = T17RNK_c4498_r7801`, `PS = projects/stas16to19/assets/STAs20162019/20160919_151100_0e1f_3B_AnalyticMS_SR_clip_f262de79-71d0-4b29-8b7b-7699c4caf880` (`Q6=1, Q8=2`, `DIAGNOSTIC_CANDIDATE_NOT_SELECTED`),
  `S2 = 20160918T160512_20160918T160506_T17RNK` (`DIAGNOSTIC_PHASED_REJECTED_S2`).
* **`K2_4`** (`K2` PS point-pass + ONLY K2 qualifying S2 pixel; shares coord with 2016-09-12): `source_unit_id = 26.39543|-80.54814|2017-08-02`,
  `pixel = T17RNK_c4508_r8044`, `PS = projects/stas16to19/assets/STAs20162019/20170802_151451_1044_3B_AnalyticMS_SR_clip_c05b759a-eb1c-408a-936f-ffa861cb5c8a` (`FIXED_K2_POINT_PASS`),
  `S2 = 20170804T160511_20170804T160513_T17RNK` (`SAVED_PHASED_QUALIFYING_S2`, `SCL=6`).
For `K2_1..K2_4`, `S2_3frame_B8A`, `SR_3m_RGB`, and `SR_6m_COARSEST` are not evaluated in L1 (`NOT_APPLICABLE_NO_FROZEN_K2_3FRAME_SEQ` in summary).

**Closed geometric, quality, coarse-first, and feature constants:**
* **Scenarios & shifts:** `support_id in {P0, C10, C3_DIAGNOSTIC}` (`C3` radius `3.0 m`, `C10` radius `10.0 m`) × 9 `EPSG:32617` shifts `{(0,0), (+3,0), (-3,0), (0,+3), (0,-3), (+10,0), (-10,0), (0,+10), (0,-10)}` applied identically to `(E0 + dE, N0 + dN)` for all product branches (`PS_3m`, `S2_10m`, `S2_20m_COARSEST`, `S2_3frame_B8A`, `SR_3m_RGB`, `SR_6m_COARSEST`).
* **Native-grid fetch windows:**
  - PS (`projects/stas16to19/assets/STAs20162019/<id>`): fetch `B1..B4, Q1..Q8` + `mask_*` at native `Projection` (`3 m` `EPSG:32617`) over `41×41` pixels (`[col_c - 20 .. col_c + 20]`, `[row_c - 20 .. row_c + 20]`).
  - S2 local UTM (`COPERNICUS/S2_SR_HARMONIZED/<id>`): fetch nested `9×9` `20 m` (`B5, B8A, SCL` + `mask_*`) aligned to exact `[col20_c - 4 .. col20_c + 4]`, `[row20_c - 4 .. row20_c + 4]` on `20;0;499980;0;-20;3000000` AND `18×18` `10 m` (`B2, B3, B4, B8` + `mask_*`) aligned to `[2*patch_col20_start .. +17]`, `[2*patch_row20_start .. +17]` on `10;0;499980;0;-10;3000000` (so every `20 m` cell contains `4` exact `10 m` subcells).
  - SR tile diagnostics (`PF1..PF4`, 12 `(pixel, frame_date)` tiles): fetch `77×77` `EPSG:4326` `B2, B3, B4 + mask_B2..B4` and `38×38` `EPSG:4326` `SCL, B5, B8A + mask_SCL, mask_B5, mask_B8A` using the exact `phaseH3b_sr_tiles.csv` 8-decimal `0.007°` tile bounds (`tile_lon_min .. tile_lat_max`, matching `phaseH4_sr_step2_lr.py` lines `138–140` verbatim so nearest-neighbor `computePixels` reproduces `phaseH4_sr_lr_*.npz` `lr10` and `lr20` to `<= 1e-4`), while keeping `phaseH4_sr_common.py`'s unrounded float64 `sr_tile` origin for `256×256` / `128×128` `phaseH4_sr_out_*_primary.npz` polygon-clipping weights (`<= 1e-5` vs `phaseH4_sr_inference_sanity_rows.csv`). (In Phase L2, any newly fetched SR tiles must use one canonical float64 bounds definition across both LR fetch and output clipping.)
* **`P0` cell convention & disk integration:** East `[left, right)` (`col = floor((E - x0)/dx)`) and North `(bottom, top]` (`row = floor((y0 - N)/|dy|)`); for `SR` `EPSG:4326` (`row 0` at `lat_max`), convert shifted UTM `(E_s, N_s)` to `(lon_s, lat_s)` and index `col = floor((lon_s - lon0)/cs)`, `row_from_top = floor((lat1 - lat_s)/cs)` (`j_from_bottom = n - 1 - row_from_top`). For circles (`C10`, `C3_DIAGNOSTIC`), normalize `shapely` `Point(E_s, N_s).buffer(R, quad_segs=2048)` (`8192`-gon) cell intersection areas by `disk_poly.area` (`|disk_poly.area - π R²| / (π R²) < 1e-6`), and cross-check every contributing cell intersection against exact analytical true-circle integrals (closed-form circle-rectangle antiderivatives for axis-aligned `PS`/`S2` cells and exact chord-sector fan decomposition for convex `SR` UTM quads) on three invariants: (i) normalized weight agreement `|inter_area_shapely_m2 / disk_poly.area - inter_area_indep_m2 / (π R²)| <= 1e-6`, (ii) independent `8192`-gon Sutherland–Hodgman polygon-clipper agreement `<= 1e-9 m²`, and (iii) raw true-circle area difference bounded by the `8192`-gon's exact perimeter chord deficit `|inter_area_shapely_m2 - inter_area_indep_m2| <= (π R² - disk_poly.area) + 1e-9` (`<= 3.081e-5 m²` on `C10`, `<= 2.773e-6 m²` on `C3_DIAGNOSTIC`). Enumerate only in-patch/in-tile cells in `cell_weights` so any support fraction outside the fetched raster window is recorded cleanly as `w_offgrid = 1 - sum_inpatch(w)` inside `w_invalid` (`0` expected for the 8 real units). Include `B5` (`re_refl`) alongside `B8A` (`nir_refl`) in both `20 m` quality screening and passing band means for `S2_20m_COARSEST`, `S2_3frame_B8A`, and `SR_6m_COARSEST`.
* **Exhaustive 4-way quality precedence (`INVALID_DATA` tested FIRST):**
  1. `INVALID_DATA`: off-patch/off-grid, GEE `mask == 0`, non-finite value (`-9999` or `NaN`/`Inf`), or PS blackfill (`B1==0 and B2==0 and B3==0 and B4==0 and sum(Q1..Q6)==0`), or S2 `SCL == 0`.
  2. `UNRESOLVED_QUALITY`: valid analytic reflectance (`0 <= DN/10000 <= 1` or SR `[0, 1]`), AND quality missing/masked/non-finite (`mask_Q == 0` / `mask_SCL == 0`) or out-of-domain (`Q1..Q6` not binary, `Q7` outside `0..100`, `Q8` non-int/`0..255`, `sum(Q1..Q6) != 1`) or `SCL` missing/unrecognized (`!= 0..11`).
  3. `REJECTED_QUALITY`: analytic out of `[0, 1]`; PS fails `Q1==1 and Q2==..==Q6==0 and Q7>=80 and Q8==0`; S2 `SCL not in {4, 5, 6}`; mixed-grid coarse cell has `fine_in_coarse_pass_frac < 1.0`; or 3-frame `S2_3frame_B8A`/`SR` fails any of the 3 frames.
  4. `PASS`: passes all analytic, quality, and (`100%`) fine-in-coarse / multi-frame rules.
* **Indices & coverage policy:** Partition `w_pass + w_invalid + w_rejected + w_unresolved = 1.0` (`<= 1e-9` residual tolerance); `primary_100pct_pass = (w_pass >= 1.0 - 1e-6 and w_unresolved <= 1e-9)`; `diag_90pct_pass = (w_pass >= 0.90 and w_unresolved <= 1e-9)`. Only compute reflectances and ratio indices (`NDVI`, `NDWI_McFeeters`) when `primary_100pct_pass` holds (`E[band]` weighted on passing cells BEFORE ratios; `INDEX_DENOM_TOL = 1e-6` -> `index_status = UNRESOLVED_DENOM` if `|denom| < 1e-6`, else `COMPUTED`, else `WITHHELD_INCOMPLETE_SUPPORT`).
* **Mandatory verification suites (`phaseL1_synthetic_checks.csv` & `phaseL1_validation.csv`):**
  Run synthetic tests `SYN-01..SYN-10` (P0 boundary edges, `C10`/`C3` analytical integrals, `C3` coarse-first bloat on S2 `20 m` vs `SR 6 m`, PS blackfill vs unresolved vs Q-reject precedence, `K2_2b`-style `mask=0 & sumQ=0 & Q8=1 -> INVALID_DATA`, S2 `SCL` classes `0, 4, 5, 6, 9, 10, masked`, `fine_in_coarse < 1.0` rejection, `256/128` SR grid alignment & `row_from_top`, `W_offgrid` accounting, near-zero denominator `|NIR+Red| = 5e-7 -> UNRESOLVED_DENOM`), plus exact `P0 @ (0,0)` cross-phase sanity checks against `phaseF_ps2_extraction.csv`, `phaseK2_pspoint_candidates.csv`, `phaseD_s2extract_pixel_samples.csv` (`<= 1e-4`), and `phaseH4_sr_inference_sanity_rows.csv` (`<= 1e-5` on `10 m` pixel clip).

**Closed `Phase L1` output files (`phaseL1_` prefix under section 2 artifact root):**
1. `phaseL1_synthetic_checks.csv`: `test_id,category,description,expected,observed,max_abs_diff,result,detail`
2. `phaseL1_asset_grid_manifest.csv`: `patch_id,sensor_family,asset_id,crs,native_transform,band_names,patch_col_start,patch_row_start,patch_width,patch_height,patch_npz_file,grid_alignment_status,note` + cached `phaseL1_patch_<patch_id>.npz`
3. `phaseL1_cell_weights.csv`: `eval_id,cohort,source_unit_id,source_row_id,product_branch,asset_or_seq_id,support_id,shift_id,dE_m,dN_m,cell_col,cell_row,cell_area_m2,inter_area_shapely_m2,inter_area_indep_m2,intended_weight_frac,cell_quality_category,cell_quality_reason,fine_in_coarse_pass_frac`
4. `phaseL1_support_features.csv`: `eval_id,cohort,source_unit_id,source_row_id,selection_role,product_branch,asset_or_seq_id,signed_lag_days,lag_stratum,support_id,shift_id,dE_m,dN_m,nominal_support_area_m2,n_contributing_cells_total,n_contributing_cells_pass,contributing_cells_union_area_m2,bloat_ratio_union_over_nominal,w_pass,w_invalid,w_rejected,w_unresolved,w_offgrid,primary_100pct_pass,diag_90pct_pass,quality_basis,blue_refl,green_refl,red_refl,re_refl,nir_refl,ndvi,ndwi_mcfeeters,index_status,missing_fields_status,missing_fields_reason`
5. `phaseL1_sr_tile_quality.csv`: `eval_id,source_row_id,pixel,target_date,frame_index,frame_date,s2_image_id,frame_lag_vs_harvest_days,frame_timing_class,tile_valid_frac,tile_scl_pass_frac,tile_unmask_zero_frac,local_c10_s2_20m_w_pass_shift0,note`
6. `phaseL1_summary.csv`: `scope,metric,value,unit_of_count,source_table,note` (must emit explicit `0` rows across full enum domains)
7. `phaseL1_validation.csv`: `section,check,expected,observed,result,detail`
8. Provenance files: `phaseL1_input_manifest.csv`, `phaseL1_output_manifest.csv`, `phaseL1_preservation_manifest.csv`, `phaseL1_run_metadata.csv`, `phaseL1_protocol.md`, `phaseL1_producer.py`.
Stop after writing and verifying all outputs; an independent read-only audit must pass before Phase L2 begins.

**Phase L1 attempt 1 (`phaseL1_`) audit & `phaseL1_r2_` retry authorization (2026-11-18):** Attempt 1 (`phaseL1_producer.py`, SHA-256 `07c270cad841974a75dd20a55818a1444513ec9a01ddff229b26f0bc25be44ab`) preserved all quarantine and immutability rules (`0/690` pre-existing files modified or removed, `0` biomass/carbon reads, `0` `Auth/*.json` access) and halted cleanly after `22/50` validation checks failed (`phaseL1_`, `81` files = `67` `.npz` + `14` tables/logs/script, frozen untouched). Independent read-only code and output audit identified all `4` visible causes (`fetch_patch` passed integer `(col0, row0)` instead of affine map origin `(x0, y0)` into `computePixels`, fetching masked zeros ~2,900 km away / at `(0°N, 0°E)` and failing `17` cross-phase checks; raw `8192`-gon vs true-circle area compared against `1e-5 m²` instead of the `3.080e-5 m²` `C10` chord deficit while normalized weights agreed to `9.26e-8`; `SYN-03b` perturbed subcell `(0,0)` instead of `(8,8)`; `SYN-08` enumerated off-patch cells into `w_invalid` before `w_offgrid` and used `cy = +60` instead of `-60`) **plus `5` latent defects** masked by all-zero patches: (1) `K2` cross-phase check mapped `REJECT_PROVISIONAL_QUALITY` to `UNKNOWN` instead of `REJECTED_QUALITY`; (2) `aggregate()` inverted `SR_3m_RGB` `index_status` (`WITHHELD_INCOMPLETE_SUPPORT` instead of `NOT_APPLICABLE_RGB_ONLY` when passing) and left `missing_fields_status = UNKNOWN` on all `999` rows; (3) `B5` (`re_refl`) was fetched in `S2_20m` patches yet omitted from `S2_20m_COARSEST`, `S2_3frame_B8A`, and `SR_6m_COARSEST` `20 m` band-mask checks, and `SR_6m_COARSEST` downgraded `INVALID_DATA`/`UNRESOLVED_QUALITY` fine `sr10` cells to `REJECTED_QUALITY`; (4) `local_c10_s2_20m_w_pass_shift0` in `sr_tile_quality` ran before `S2_20m_COARSEST` (`UNKNOWN` on all `12` rows) and lacked a `sid == "C10"` guard; and (5) `unmask(-9999.0)` omitted `sameFootprint=False` while `output_manifest` hashed `progress.log` before final writes. Retry **`phaseL1_r2_`** is authorized as a single corrected foreground run using prefix `phaseL1_r2_` only, keeping all `81` `phaseL1_*` files inside the `770`-file pre-run preservation snapshot (`689` pre-L1 + `81` `phaseL1_*`, before adding `phaseL1_r2_producer.py`).

**Phase L1 attempt 2 (`phaseL1_r2_`) audit & `phaseL1_r3_` closure authorization (2026-11-18):** Attempt 2 (`phaseL1_r2_producer.py`, SHA-256 `100ff1ff09c2dffd88f104bb9af5217e06947da578a294d8f5885c0a4984a81f`) passed `55/58` validation checks, including **`11/11` synthetic checks**, **`21/21` cross-phase `P0 @ (0,0)` checks** (`0.000e+00` raw DN/mask diffs across `PF` & `K2` PS/S2, `<= 4.75e-7` vs `H4`), **`80/80` exact `output_manifest` hashes**, and `0/771` pre-existing snapshot entries altered (`0` outcome/credential reads; `81` `phaseL1_r2_*` files frozen untouched). Independent offline audit root-caused all `3` residual `FAIL`s: (1–2) `phaseL1_r2_producer.py` retained the `2` superseded flat `<= 1e-5 m²` raw-area rows alongside the `3` new deficit-aware geometry rows (which all passed: weight diff `3.121e-8 <= 1e-6`, `8192`-gon clipper diff `8.948e-10 <= 1e-9 m²`, chord-deficit margin `0.000e+00 <= 0`); and (3) on `LR10` (`12 × 5,929 = 71,148` cells), `71,142 / 71,148` cells (`99.9916%`, plus `17,328 / 17,328` `LR20` cells) already matched `phaseH4_sr_lr_*.npz` to `<= 3e-8`, while the **only `2` spatial cells** (`PF1` `(r=49, c=1)` at `550,569.999708 m` vs `550,570.000187 m` and `PF2` `(r=12, c=53)` at `549,500.000400 m` vs `549,499.999906 m` across 3 dates = `6` values, max diff `8.900e-3`) straddled exact `10 m` S2 UTM pixel boundaries (`550,570 m`, `549,500 m`) by `< 0.49 mm` because `phaseH4_sr_step2_lr.py` fetched `lr10` from `phaseH3b_sr_tiles.csv` 8-decimal bounds (`SRT[r, c±1] == H4_lr[r, c]` identically). Substantively, `phaseL1_r2_` also revealed that `PF3` (`H3d` tile-level `READY`) has clouds directly over the field unit on frame 2 (`2018-06-05`, `local_c10 w_pass = 0.420`, `P0 w_pass = 0.0`), and `PF2` `SR_6m_COARSEST C10` (`w_pass = 0.943`) fails strict `100%` due to a rotated `6 m` SR quad touching an adjacent cloudy `20 m` S2 pixel. Retry **`phaseL1_r3_`** is authorized (`PFX = "phaseL1_r3_"`, freezing all `851` existing regular files = `689` pre-L1 + `81` `phaseL1_*` + `81` `phaseL1_r2_*`) to remove the `2` superseded `1e-5` rows, use `phaseH3b_sr_tiles.csv` bounds in `build_sr_diag_patch` (verifying both `LR10` and `LR20` `<= 1e-4`), apply explicit primary-key CSV sorting, and clean remaining `"phaseL1_"` display strings for a `0 FAIL` Phase L1 closure.

**Phase L1 final audit closure (`PASS` via `phaseL1_r3_`, 2026-11-18):** Attempt 3 (`phaseL1_r3_producer.py`, SHA-256 `282d05c6d73a4c812b4cbde687675e75929b526c27e46c94717bb290853e58e9`) completed in a single pass with **`57/57 PASS` and `0 FAIL`** in `phaseL1_r3_validation.csv` and passed independent external audit (`0` discrepancies): `852/852` pre-run files (`689` pre-L1 + `81` `phaseL1_*` + `81` `phaseL1_r2_*` + `phaseL1_r3_producer.py`) verified byte-unchanged on disk; `80/80` `phaseL1_r3_output_manifest.csv` hashes exact (`932` regular files now frozen in the artifact root); `0` outcome-column reads (`outcome_column_reads = 0`); `0` `Auth/*.json` or `AuthGEE` accesses; `11/11` synthetic checks `PASS`; `21/21` `P0 @ (0,0)` cross-phase checks `PASS`; all `12/12` `SRT_*_77` (`LR10`) and `12/12` `SRT_*_38` (`LR20`) patches reproduced `phaseH4_sr_lr_*.npz` to **`2.975e-08`** (`float32` machine epsilon); all `999` support rows and `9,306` cell rows verified value-identical to `r2` in canonical primary-key order (`0` enum summary mismatches). **Phase L1 is formally closed (`PASS`); its geometry, 4-way quality precedence, coarse-first `B5+B8A+SCL` / `SR` screening, and ratio-after-aggregation engine are frozen as the reference implementation for Phase L2.**

### Phase L2: full imagery feasibility and model-free diagnostics, closed specification (separate authorization)

**Scope and hard prohibitions:** Scale the audited `Phase L1` (`phaseL1_r3_`) engine across all **`105` Phase L0 units (`42 K2 + 63 PHASE_F`)** to establish exact paired eligibility, exclusion funnels, candidate validation group counts, and model-free spatial-shift/support spectral sensitivity before any regression modeling is considered.
* **Strict outcome quarantine preserved (`outcome_column_reads = 0`):** NEVER request, parse, or reference `dry_g_m2`, `carbon_gC_m2`, or any numeric biomass/carbon target column (read `phaseD_qualified_cohort_v3_ledger.csv` only through an explicit non-outcome metadata allow-list). All eligibility subsets and CV group counts MUST be locked 100% blind to biomass/carbon values before Phase L3.
* **No modeling, threshold tuning, or new SR inference:** Do not fit any statistical/ML model or alter frozen L1 constants (`EPSG:32617`, `P0`, `C10`, `C3_DIAGNOSTIC`, `9` shifts, `quad_segs=2048` normalized to `disk_poly.area`, `SCL in {4,5,6}`, `Q1==1 & Q2..Q6==0 & Q7>=80 & Q8==0`, `100%` fine-in-coarse validity, `INVALID_DATA`-first 4-way precedence, `INDEX_DENOM_TOL = 1e-6`). Reuse all `34` frozen `phaseH4_sr_lr_*.npz` + `34` `phaseH4_sr_out_*_primary.npz` pairs (`68` files) after SHA-256 verification.
* **Bounded read-only GEE access & immutability:** `ee.Initialize(project="stas16to19")` ONLY (NEVER open/stat/hash `/mnt/TOSHIBA_EXT1/PhD/SR/Auth/*.json`; NEVER import `AuthGEE` or `AuthGEESTAs34`). Deduplicate `computePixels` calls by `(asset_id, col0, row0)` for PS and `(pixel, scene_id)` for S2 (`<= 553` calls across `<= 14` PS projections), storing raw float64 arrays + `mask_*` in `5` consolidated `.npz` archives (`phaseL2_patches_ps_pf.npz`, `phaseL2_patches_ps_k2.npz`, `phaseL2_patches_s2_utm.npz`, `phaseL2_patches_srt77.npz`, `phaseL2_patches_srt38.npz`). Run under `phaseL2_` prefix ONLY (`932` existing regular files before adding `phaseL2_producer.py` frozen immutable; NO `.superseded*` renames).

**Exact named read-only inputs** (all under section 2 artifact root):
`phaseL0_units.csv`, `phaseL0_branches.csv`, `phaseL0_candidates.csv`, `phaseL0_target_evidence.csv`, `phaseL0_prior_links.csv`, `phaseD_qualified_cohort_v3_ledger.csv` (*read ONLY metadata allow-list:* `component_record_id, STA, cell, site, quadrat, vegetation_type, eav_subtype, component, target_definition, coordinate_basis, coordinate_source, reference_latitude, reference_longitude, harvest_date, location_group_id`), `phaseD_s2extract_pixel_samples.csv`, `phaseD_outwindow_scene_check_quality_scene_ledger.csv`, `phaseF_ps2_extraction.csv` (*read ONLY identity, grid, S2 scene, and `native_raw_B1..Q8`*), `phaseK2_pspoint_units.csv`, `phaseK2_pspoint_candidates.csv`, `phaseH3b_sr_tiles.csv`, `phaseH3d_sr_sequences.csv`, `phaseH3d_sr_candidates.csv`, `phaseH4_sr_inference_sanity_rows.csv`, `phaseL1_r3_support_features.csv` (*regression equivalence check on overlapping L1 units*), and all `34` `(pixel, target)` pairs in `phaseH4_sr_lr_*.npz` + `phaseH4_sr_out_*_primary.npz`.

**Deterministic 105-unit roster & evaluation rules:**
* Assign stable IDs: `K2_U01..K2_U42` sorted ascending by `source_unit_id`, and `PF_R01..PF_R63` sorted ascending by `source_row_id`.
* Derive `T17RNK` `10 m` SW pixel corner `(x0, y0)` directly from `parse_pixel(pixel)` (`499980.0 + col10*10.0, 3000000.0 - (row10 + 1)*10.0`) so all `42` `K2` pixels (including the `4` absent from `phaseD_s2extract_pixel_samples.csv`) resolve cleanly; assert `<= 1e-4 m` agreement on all pixels present in `phaseD_s2extract_pixel_samples.csv`.
* **`PHASE_F` (`63` rows = `60 PF_EAV_TYPHA_LIVE_LEAVES` + `3 PF_EAV_OTHER_LIVE_LEAVES`):** Evaluate all `6` branches (`PS_3m`, `S2_10m`, `S2_20m_COARSEST`, `S2_3frame_B8A`, `SR_3m_RGB`, `SR_6m_COARSEST`) using saved `phaseF` PS/S2 selections and matched `phaseH3d` `READY` 3-frame sequences + `phaseH3b` tile bounds for `SRT_*_77`/`38` + unrounded `sr_tile` for `sr_cells` (`63 × 6 = 378` branch evaluations × `27` support-shifts = `10,206` support rows).
* **`K2` (`42` units = `16 K2_TYPHA_CONSTRUCTIBLE` + `17 K2_SAV_CONSTRUCTIBLE` + `9 K2_POINT_FAIL_TARGET_UNVERIFIED`):**
  - `PS_3m`: evaluate fixed `FIXED_K2_POINT_PASS` asset for the `33` `PROVISIONAL_PASS` units (`33 × 27 = 891` support rows); record the `9` `ALL_CANDIDATES_REJECTED` units explicitly in `unit_attrition_funnel.csv` (`NO_FIXED_K2_POINT_PASS`) and verify on `phaseK2_pspoint_candidates.csv` that `0` of those `9` units have any candidate passing `P0 @ S0`, confirming `100%`-`C10 @ S0` Reselection Equivalence (and verify `K2_U...` / `K2_4` fixed `lag=0` passes `C10 @ S0` with `w_pass = 1.0`).
  - `S2_10m` and `S2_20m_COARSEST`: evaluate all `42` `K2` units on their saved ledger scene (`20170804T160511_20170804T160513_T17RNK` `SAVED_PHASED_QUALIFYING_S2` for `26.39543|-80.54814|2017-08-02`; `20160918T160512_20160918T160506_T17RNK` `DIAGNOSTIC_PHASED_REJECTED_S2` for the `41` `2016-09` units; `42 × 2 × 27 = 2,268` support rows). Record `S2_3frame_B8A`, `SR_3m_RGB`, `SR_6m_COARSEST` on `K2` as `NOT_APPLICABLE_K2_NO_3FRAME_SEQ` in `unit_attrition_funnel.csv`.
  - Total `support_features` rows: `13,365` (`495` branch evaluations × `27`), with zero `UNKNOWN` numeric fields and exact `w_offgrid = 0.0` expected on every row.

**Model-free paired cohorts, candidate grouping (`phaseL2_paired_cohorts_and_groups.csv`), and shift/support diagnostics (`phaseL2_shift_and_support_diagnostics.csv`):**
* Compute paired eligible unit/row counts and exact candidate CV group counts across all combinations of:
  - **Paired branch set (`cohort_comparison_id`):** `PF_4WAY_COARSEST_TYPHA` (`60` Typha rows across `PS_3m & S2_20m_COARSEST & S2_3frame_B8A & SR_6m_COARSEST`), `PF_4WAY_COARSEST_ALL63` (`63` EAV rows), `PF_SINGLE_DATE_PS_S2_TYPHA` (`PS_3m & S2_10m & S2_20m_COARSEST`), `PF_RGB_3WAY_TYPHA` (`PS_3m & S2_10m & SR_3m_RGB`), `K2_PS_TYPHA_ALL16`, `K2_PS_TYPHA_MONOSPECIFIC12` (`multiple_species_key=NO`), `K2_PS_SAV_DESCRIPTIVE17`, and `K2_PS_S2_PAIRED_ALL42` (`PS_3m & S2_10m & S2_20m_COARSEST`).
  - **Support × Coverage rule × Lag stratum:** `{P0, C10}` × `{PRIMARY_100PCT_S0, PRIMARY_100PCT_ALL9SHIFTS, DIAG_90PCT_S0}` × `{ALL_LAGS, PRE_OR_SAMEDAY_ONLY, POST_HARVEST_ONLY}` (for 3-frame `PF`, require all 3 frames / sequence target lag matching the stratum).
  - **Candidate grouping definitions (blind to outcome):** exact counts of distinct `(STA, cell, site)` (`n_sites`), `(STA, cell, site, quadrat)` (`n_quadrats`), unique `harvest_date` (`n_harvest_dates`), unique `s2_scene` (`n_s2_scenes`), unique `location_group_id` / pixels (`n_pixels`), connected spatial components of `C10` disks (`hypot(ΔE, ΔN) <= 20.0 + 1e-6 m`: `n_c10_spatial_clusters`), connected components unioning `C10` spatial proximity + shared target `s2_scene` (`n_spatial_plus_s2_components`), connected components unioning `C10` + `s2_scene` + `ps_asset` (`n_full_sensor_components`), plus exact minimum two-sided site-level permutation p-value (`2^(1 - n_sites)` if `n_sites >= 1` else `1.0`). Record explicit `group_feasibility_flag` (`FEASIBLE_GE_6_SPATIAL_CLUSTERS`, `BORDERLINE_4_TO_5`, `UNDERPOWERED_LT_4_ZERO_ELIGIBLE`).
* **Model-free spectral sensitivity diagnostics:** For every `(cohort_scope, product_branch, support_id, feature in {red_refl, nir_refl, re_refl, ndvi, ndwi_mcfeeters})`, compare paired `S0` support differences (`C10 − P0`, `C3_DIAGNOSTIC − P0`), worst-of-8 shifted vs `S0` dispersion within each unit (`max |shift − S0|`, median/p90 across passing units), within-site IQR across quadrats/dates at `S0`, between-site IQR across site medians at `S0`, and ratio `(median max |shift − S0|) / (between-site IQR)` treating shifts strictly as fixed deterministic perturbations (`SYN-10`-consistent ratios after aggregation).

**Closed `Phase L2` output files (`phaseL2_` prefix under section 2 artifact root):**
All CSVs UTF-8 RFC-4180, sorted deterministically by primary key, using explicit `UNKNOWN` / `NOT_APPLICABLE` sentinels and iterating complete predeclared enums (explicit `0` rows in `summary`):
1. `phaseL2_unit_attrition_funnel.csv` (`630` rows = `105` units × `6` branches): `eval_id,cohort,source_unit_id,source_row_id,STA,cell,site,quadrat,harvest_date,pixel,target_subgroup,multiple_species_key,product_branch,selection_role,asset_or_seq_id,signed_lag_days,lag_stratum,funnel_status,funnel_reason,w_pass_P0_S0,w_pass_C10_S0,w_pass_C10_min_9shifts,w_pass_C3_S0,primary_P0_S0,primary_C10_S0,primary_C10_all9shifts,diag90_C10_S0`
2. `phaseL2_support_features.csv` (`13,365` rows, exact 36-column L1 schema)
3. `phaseL2_unshifted_cell_weights.csv` (all `S0` cells across `1,485` unshifted evaluations, exact 19-column L1 schema)
4. `phaseL2_sr_tile_quality.csv` (`102` rows = `34` `H3d` sequences × `3` frames, exact 14-column L1 schema plus canonical `pixel` key)
5. `phaseL2_paired_cohorts_and_groups.csv`: `cohort_comparison_id,support_id,coverage_rule,lag_stratum,branches_required,n_candidate_units,n_eligible_units,attrition_frac,n_sites,n_quadrats,n_harvest_dates,n_s2_scenes,n_pixels,n_c10_spatial_clusters,n_spatial_plus_s2_components,n_full_sensor_components,exact_site_perm_pmin,group_feasibility_flag,eligible_eval_ids_json`
6. `phaseL2_shift_and_support_diagnostics.csv`: `cohort_scope,product_branch,support_id,feature,n_primary_S0_units,n_all9shift_units,s0_median,s0_iqr,within_site_iqr_median,between_site_iqr,max_shift_abs_diff_median,max_shift_abs_diff_p90,shift_to_between_site_iqr_ratio,c10_minus_p0_abs_median,c10_minus_p0_abs_p90`
7. `phaseL2_asset_grid_manifest.csv` (`patch_id,sensor_family,asset_id,crs,native_transform,band_names,patch_col_start,patch_row_start,patch_width,patch_height,archive_npz_file,archive_key_prefix,grid_alignment_status,note` + `5` `phaseL2_patches_*.npz` archives)
8. `phaseL2_summary.csv`, `phaseL2_validation.csv` (all `105`-unit P0/DN/mask cross-phase checks + `34×3=102` `LR10`/`LR20` `<= 1e-4` checks + `34` `H4` `<= 1e-5` checks + exact `<= 1e-6` regression match vs `phaseL1_r3_support_features.csv` on `PF1..PF4, K2_1, K2_4` + all geometry/weight/completeness checks), `phaseL2_input_manifest.csv`, `phaseL2_output_manifest.csv`, `phaseL2_preservation_manifest.csv`, `phaseL2_run_metadata.csv`, `phaseL2_protocol.md`, `phaseL2_producer.py`.
Stop after writing and verifying all outputs; an independent read-only audit AND explicit investigator `Before L3` approval MUST pass before Phase L3 begins.

**Phase L2 attempt 1 (`phaseL2_`) audit & `phaseL2_r2_` retry authorization (2026-11-18):** Attempt 1 (`phaseL2_producer.py`, SHA-256 `c84e5aea07641820b23e6eae3517d0725595a1bdfe784a60527f8883fab017f6`) preserved all `932` pre-L2 frozen files (`0` modified/deleted, `0` outcome/credential reads) and aborted cleanly at `2 s` (`phaseL2_progress.log` only; plus `68` prior `_smoke.out` / `phaseL2_smoke*` pre-flight files = `1,002` existing regular files now frozen untouched) when PS projection warm-up called `ee.Image("UNKNOWN")` on the `9` `ALL_CANDIDATES_REJECTED` `K2` units. Full `1,729`-line read-only audit of `phaseL2_producer.py` uncovered **`10` additional critical latent bugs** hidden behind the 2-second abort: (1) `unit_center()` omitted `refs["ledger"][source_row_id]` and substituted `10 m` S2 pixel centres `(x0+5, y0+5)` for **all `63/63` `PHASE_F` units**; (2) `build_rows()` placed `if shift_id != "S0": continue` *before* `sup.append(...)`, dropping `11,880` of `13,365` support rows, and omitted `missing_fields_status`/`reason` from `SUP_ROW`; (3) `tilt` (`sr_tile_quality`) and `_cross_phase` (`LR10`/`LR20`/`H4`) looped over `63` `PHASE_F` rows (`189` rows) instead of the `34` unique `(pixel, target)` `H3d` sequences (`102` rows), and `TILT_ROW` passed 3-frame `SR_3m_RGB` `w_pass` instead of each frame's own `S2_20m_COARSEST` `C10 @ S0` `w_pass`; (4) `build_evaluations()` set `eval_id = tag + "_PS"` while `_cross_phase` looked up `tag + "_PS_3m"` (missing `162` of `810` L1 regression rows); (5) `get_s2_patches()` / `get_srt_patches()` sliced `pixel.split("_")[-1]` (`rXXXX` only, colliding `25` distinct S2 pixels across `10` shared `rXXXX` rows up to `15.5 km` apart) and `get_ps_patch()` sliced `asset[:12]` (`20180313_152` shared across strip scenes); (6) `prefetch()` dispatched duplicate `(asset, col0, row0)` PS tasks concurrently across `ThreadPoolExecutor` without locking `L1.PATCHES` / `L1.FETCH_COUNT["calls"]`; (7) `build_funnel()` defaulted unknown `multiple_species_key` to `NOT_APPLICABLE` instead of `UNKNOWN`; (8) `eligible()` checked only middle-frame `tl <= 0` on 3-frame branches (misclassifying sequences with post-harvest 3rd frames as `PRE_OR_SAMEDAY_ONLY`) and `cohort_row()` applied `same_s2` even to `PS_3m`-only `K2` comparisons; (9) `build_diagnostics()` emitted `"UNKNOWN"` via `numfmt(None)` on structurally empty/inapplicable branch-band cells instead of `"NOT_APPLICABLE"`; and (10) `--smoke` wrote `68` files into the artifact root instead of using zero-file `--dry-run` on all `105` units. Retry **`phaseL2_r2_`** (`PFX = "phaseL2_r2_"`, zero `--smoke` writes, `1,002` existing regular files frozen immutable) is authorized with all `11` fixes required.

**Phase L2 attempt 2 (`phaseL2_r2_`) audit & `phaseL2_r3_` closure authorization (2026-11-18):** Attempt 2 (`phaseL2_r2_producer.py`, SHA-256 `11288918f3a38a5abdad7412a9769e220d030eeb50cd6ca08950411730630504`) completed in one foreground pass with **`40/42 PASS` and `2 FAIL`** in `phaseL2_r2_validation.csv` and passed all quarantine and cross-phase raw-data verifications: `1,003/1,003` pre-run files (`1,002` + `phaseL2_r2_producer.py`) verified byte-unchanged on live disk (`0` modified, `0` deleted, `0` non-`phaseL2_r2_` added); `20/20` `phaseL2_r2_output_manifest.csv` hashes exact (`21` `phaseL2_r2_*` files + `1` `__pycache__/phaseL1_r3_producer.cpython-310.pyc` bytecode file -> `1,024` regular files now frozen untouched); `0` outcome-column reads (`outcome_column_reads = 0`); `0` `Auth/*.json` or `AuthGEE` accesses; `63/63` `PF` `PS_3m` (`0.000e+00`), `33/33` `K2` `PS_3m` (`0.000e+00`), `63/63` `PF` `S2_10m/20m` (`0.000e+00`), `42/42` `K2` `SCL` (`0` failures), `102/102` `SRT_*_77` `LR10` & `102/102` `SRT_*_38` `LR20` (`2.975e-08`), `34/34` `H4` `10 m` pixel clips (`4.917e-07`), and `810/810` `phaseL1_r3_` overlapping support rows (`12,150` values, `0.000e+00`); and all `13,365` `support_features` + `13,352` `unshifted_cell_weights` rows contain `0` `UNKNOWN` tokens and exact `w_offgrid = 0.0`. Independent read-only audit uncovered **`4` defects** (`2` visible `FAIL`s + **`2` critical silent logic bugs** missed by the executor):
1. **Silent Bug A (`K2` `ev["na"] = True` across single-date branches + `n_s2_scenes` on `PS_3m`-only cohorts):** `build_evaluations()` (line `470`) set `na = True` on *all* `K2` branches (`PS_3m`, `S2_10m`, `S2_20m_COARSEST`), so `eligible()` (line `853`) and `build_diagnostics()` (line `954`) rejected every `K2` unit—falsely reporting `0/16`, `0/12`, `0/17`, and `0/42` in `paired_cohorts_and_groups.csv` and `0` `K2` rows in `shift_and_support_diagnostics.csv`, whereas `unit_attrition_funnel.csv` (which gated `ev["na"]` on 3-frame branches only, line `732`) proves **`16/16` `K2` Typha (`3` sites, `4` `C10` clusters -> `BORDERLINE_4_TO_5`)**, **`12/12` monospecific Typha (`3` sites, `3` `C10` clusters -> `UNDERPOWERED_LT_4_ZERO_ELIGIBLE`)**, **`17/17` SAV (`2` sites, `4` `C10` clusters -> `BORDERLINE_4_TO_5`)**, and **`1/42` `K2` PS+S2 (`1` SAV unit)** actually pass `C10 @ S0`; additionally `cohort_row()` (line `901`) lacked `if has_s2 else 0` for `n_s2_scenes` on `PS_3m`-only cohorts. Meanwhile, verified `PHASE_F` `C10 @ PRIMARY_100PCT_S0 / ALL_LAGS` counts passed (`PF_SINGLE_DATE_PS_S2_TYPHA`: `56/60`, `9` clusters, `8` sites; `PF_RGB_3WAY_TYPHA`: `51/60`, `9` clusters, `8` sites; `PF_4WAY_COARSEST_TYPHA`: `36/60`, `8` clusters, `7` sites; `PF_4WAY_COARSEST_ALL63`: `37/63`, `8` clusters, `7` sites).
2. **Silent Bug B (`build_tilt()` omitting `branch="S2_20m_COARSEST"`):** `build_tilt()` (lines `600–606`) selected `evs[0]` (`branch == "PS_3m"`) and passed `tmp = dict(ev, rec10=f["rec10"], rec20=f["rec20"])` without overriding `branch="S2_20m_COARSEST"`, causing `L1.cells_for()` to evaluate PlanetScope `PS_3m` cells and emit `local_c10_s2_20m_w_pass_shift0 = 1.000000` on all `102/102` rows—masking **`10/102` frames** whose true S2 `20 m` `C10 @ S0` `w_pass < 1.0` (including `T17RNK_c3243_r8088_20180511` / `PF3` frame 2 at `0.419939` matching `phaseL1_r3_`). Where `> 1` unit shares `(pixel, target)` with distinct coordinates (`4` frames), `build_tilt()` must explicitly report the minimum `w_pass` across member units in that `(pixel, target)` group.
3. **Visible `FAIL` #1 (`2 / 13,365` rows exceeding `1e-9` on formatted 9-decimal weight sum):** Float64 closure `abs(agg["w_total"] - 1.0) <= 1e-15` already held on all `13,365` rows, while formatting 3 non-zero weights independently to `9` decimal places summed to `0.999999999` on `2` `SR_6m_COARSEST` `C10` rows (`PF_R12 @ S_E3`, `PF_R52 @ S_N10`, where IEEE-754 `|0.999999999 - 1.0| = 1.00000008e-9 > 1e-9`). Validate float64 closure `<= 1e-12` directly in memory plus 9-decimal CSV string sum `<= 2e-9` without altering cell weights.
4. **Visible `FAIL` #2 (`552` patch IDs vs `336` `(asset, bands, col0, row0, w, h)` windows — misdiagnosed as PS):** Offline manifest verification proved **`0` collisions were in `PS_3m` (`88` distinct windows)**: `36` groups (`18 SRT77 + 18 SRT38`) occurred because `build_validation()` omitted `native_transform` (`EPSG:4326` tiles all share `col0=0, row0=0` with distinct `(b0, b3)` origins across `204` unique tiles), and `48` groups (`52` redundant fetches: `26 S2_20m + 26 S2_10m`) occurred because adjacent `10 m` pixels `(2k, r)` and `(2k+1, r)` share the same `20 m` parent `(col10//2, row10//2)`. Keying S2 UTM windows by `(c20, r20, scene)` and including `native_transform` in the uniqueness check yields **`500` unique physical windows (`88 PS + 104 S2_20m + 104 S2_10m + 102 SRT77 + 102 SRT38`) with `0` collisions**.
Closure retry **`phaseL2_r3_`** (`PFX = "phaseL2_r3_"`, freezing all `1,024` existing regular files before adding `phaseL2_r3_producer.py`, with `sys.dont_write_bytecode = True` / `python -B`) is authorized with all `4` fixes, in-memory `sup` passed into `_cross_phase` for `--dry-run` safety, and `3` explicit reconciliation checks (`paired_cohorts_and_groups` vs `unit_attrition_funnel`, `shift_and_support_diagnostics` `K2 PS_3m C10` vs funnel, and `sr_tile_quality` exact `0.419939` frame-2 match against `phaseL1_r3_sr_tile_quality.csv`) targeting **`0 FAIL`**.

**Phase L2 final audit closure (`PASS` via `phaseL2_r3_` with 1 auditor-resolved validation join-key note, 2026-11-19):** Attempt 3 (`phaseL2_r3_producer.py`, SHA-256 `561858004e277ec904d2d8057af0d8b50487f1eacdace2622ba05e27934c6780`) completed in one foreground pass (`-B` / `sys.dont_write_bytecode = True`, `0` `.pyc` added) with `54/55 PASS` and `1 FAIL` in `phaseL2_r3_validation.csv`: `1,025/1,025` pre-run files (`1,024` + `phaseL2_r3_producer.py`) verified byte-unchanged on live disk (`0` modified, `0` deleted, `0` non-`phaseL2_r3_` added); `20/20` `phaseL2_r3_output_manifest.csv` hashes exact (`21` `phaseL2_r3_*` files added -> **`1,045` regular files** now frozen untouched); `outcome_column_reads = 0`; `0` `Auth/*.json` or `AuthGEE` accesses. Independent external recomputation verified **`0` substantive discrepancies across 100% of tables, `.npz` archives, and summaries**:
* `phaseL2_r3_support_features.csv` (`13,365` rows, SHA-256 `d6dcd03864bf2d1c2a2b1f778b2bbbeb4712492aec47c84d36965e92ab56989a`), `phaseL2_r3_unshifted_cell_weights.csv` (`13,352` rows, SHA-256 `59fba38375ef28051c46d7e673cb215bbc7c9bf07bd7f9d4cdeec8edda0fd34c`), and `phaseL2_r3_unit_attrition_funnel.csv` (`630` rows, SHA-256 `ff2b949f2933d520425d83c4d0885aaf7777738d9218fc0c02341a2ca1268214`) are byte-for-byte identical to `r2` (`float64` closure `3.619e-14 <= 1e-12`, 9-decimal formatted CSV sum `<= 1.000e-9 <= 2e-9`, `w_offgrid = 0.0`, `0` `UNKNOWN`).
* All `5` `.npz` archives (`500` unique physical windows = `88 PS + 104 S2_20m + 104 S2_10m + 102 SRT77 + 102 SRT38`, `4,792` arrays, `0` collisions) match `phaseL2_r3_asset_grid_manifest.csv` (`3505643c...`) 1-to-1.
* Independent recomputation confirmed `0` mismatches across all `144/144` rows of `phaseL2_r3_paired_cohorts_and_groups.csv` (`4d29da02...`), all `180/180` rows (`1,620` stat cells, `max_abs_err = 7.14e-05` from CSV 8-decimal rounding) of `phaseL2_r3_shift_and_support_diagnostics.csv` (`5d3920fd...`), all `102/102` rows of `phaseL2_r3_sr_tile_quality.csv` (`7268ccf3...`, `10/102` frames `< 1.0`, `PF3` frame 2 = `0.419939`), and all `64/64` rows of `phaseL2_r3_summary.csv` (`127e10b6...`).
* *Auditor resolution of `validation.csv` row 47 (`15 rows, max_abs_diff = 5.801e-01`):* `build_validation()` (`lines 1331–1336` of `phaseL2_r3_producer.py`) indexed `phaseL1_r3_sr_tile_quality.csv` by 2-tuple `(pixel, frame_index)` omitting `target_date`, overwriting `T17RNK_c3243_r8088` `20180511` (`0.419939`) with `20191023` (`1.000000`) and matching `5` L2 sequences (`15` rows) instead of `4` (`12` rows). Independent 3-key `(pixel, target_date, frame_index)` verification confirmed **`12/12` matched rows with `max_abs_diff = 0.000000000e+00`**. Per the Phase L0 immutability precedent, no redundant `phaseL2_r4_` GEE re-run is warranted; **Phase L2 is formally closed (`PASS`), freezing `phaseL2_r3_*` (`1,045` files) as the authoritative Phase L2 baseline.**
* *Verified blind-to-outcome Phase L2 findings:* `C3_DIAGNOSTIC` median footprint bloat reaches `28.3×` (`56.6×` max) on `S2_20m` vs `C10` `1.42×` (`PS_3m`), `1.39×` (`SR_3m_RGB`), `1.89×` (`SR_6m_COARSEST`), `2.55×` (`S2_10m`), and `5.09×` (`S2_20m`). At `C10 @ PRIMARY_100PCT_S0 / ALL_LAGS`, `PHASE_F` `Typha` (`60` rows) yields `56/60` (`8` sites, `9` `C10` clusters) on `PF_SINGLE_DATE_PS_S2_TYPHA`, `51/60` (`8` sites, `9` clusters) on `PF_RGB_3WAY_TYPHA`, and `36/60` (`7` sites, `8` clusters — dropping all `STA2|C1|F3` rows vs `56/60` across `8` sites on `P0 @ 100%` and `28/60` across `6` sites / `7` clusters on `ALL9SHIFTS`) on `PF_4WAY_COARSEST_TYPHA`, with `0/60` 3-frame `PF` rows in `PRE_OR_SAMEDAY_ONLY` (requiring retrospective paired hindcast framing). Standalone `K2` `PS_3m` passes `16/16` `Typha` (`3` sites, `4` `C10` clusters, `p_min = 0.25`, all `lag <= 0`; `12/12` monospecific `3` clusters) and `17/17` `SAV` (`2` sites, `4` clusters, `16/17` `lag = +7 d`), with `0/16` S2-paired `K2` `Typha` (`1/42` SAV overall). Worst-of-8 `±3 m / ±10 m` `C10` shifts equal `15.8%–32.9%` of between-site NDVI IQR on `PHASE_F` (`21.0%` on `K2` `PS_3m`).

### Phase L3: prospective grouped experiment, closed specification (authorized 2026-11-19)

**Scope and hard prohibitions:** Following Phase L2 audit closure and Investigator `Before L3` Gate approval (`§12`, 2026-11-19), the outcome quarantine (`dry_g_m2`, `carbon_gC_m2`) is lifted strictly under this closed specification. Run as a **100% offline**, deterministic, single foreground execution (`PFX = "phaseL3_"`, `sys.dont_write_bytecode = True` before any import + `PYTHONDONTWRITEBYTECODE=1 python -B`; all `1,045` existing regular files in the artifact root frozen immutable; `0` GEE/network calls, `0` `Auth/*.json` or `AuthGEE` accesses, `0` `torch`/SR forward passes, `0` `--smoke` disk writes; `--dry-run` validates schemas/folds/matrices in memory with `0` files written). No random forests, gradient boosting, neural networks, automated subset/stepwise feature selection, or post-hoc cherry-picking across supports, shifts, or response scales.

**Exact 11 named read-only inputs** (all under section 2 artifact root):
`phaseL0_units.csv`, `phaseL0_component_links.csv`, `phaseA_master_groundtruth.csv`, `phaseD_qualified_cohort_v3_ledger.csv`, `phaseI_c_targets.csv`, `phaseK4_targetaudit_target_feasibility.csv`, `phaseK4_targetaudit_source_rows.csv`, `phaseK5_targetdefinitions_sav.csv`, `phaseL2_r3_unit_attrition_funnel.csv`, `phaseL2_r3_paired_cohorts_and_groups.csv`, and `phaseL2_r3_support_features.csv`.

**Deterministic 105-unit target & provenance reconciliation (`phaseL3_target_and_fold_table.csv`):**
1. **`PHASE_F` (`PF_R01..PF_R63`):** Join `source_row_id == phaseD_qualified_cohort_v3_ledger.component_record_id`, `phaseL0_component_links` -> `phaseA_master_groundtruth.pflux_row`, and `phaseI_c_targets` (`target == "C1"`, `row_id == source_row_id`). Assert `abs(ledger.dry_g_m2 - master.dry_g_m2) <= 1e-6`, `abs(ledger.carbon_gC_m2 - master.carbon_gC_m2) <= 1e-6`, and `tc_status == "TC_MEASURED"` + `status_chem == "VERIFIED"` on all `63/63` rows (`0` `TC_FILLED` rows). Retain all `60` `PF_EAV_TYPHA_LIVE_LEAVES` rows (`47` in `STA34`, `13` in `STA2` at `A3=8, F3=5`) as candidate `Typha` modeling rows and mark the `3` `PF_EAV_OTHER_LIVE_LEAVES` rows `EXCLUDED_NON_TYPHA_EAV`.
2. **`K2` (`K2_U01..K2_U42`):**
   * Join `16` `K2_TYPHA_CONSTRUCTIBLE` units via `source_unit_id == unit_id` on `phaseK4_targetaudit_target_feasibility.csv` with **exact `target_definition == "TYPHA_LIVE_LEAF_DRY_AND_CARBON"` and `feasibility_outcome == "DOCUMENTED_CONSTRUCTIBLE"`** (assert `n_contributing_rows == "1"` and `status_mass_values == status_chem_values == status_carbon_values == "VERIFIED"` on all `16/16`), plus compute `nontarget_live_dry_g_m2` by summing `dry_g_m2_documented` over `pool == "LIVE_AG"` and `species_original != "Typha domingensis"` in `phaseK4_targetaudit_source_rows.csv` for that `unit_id` (`> 0` on the `4` mixed `F3` units, `0.0` on the `12` monospecific units).
   * Join `17` `K2_SAV_CONSTRUCTIBLE` units via exact `target_definition == "ABOVEGROUND_SAV_DRY_AND_CARBON"` + `phaseK5_targetdefinitions_sav.csv` (`harvest_key` -> `recorded_dry_g_m2_sum`, `recorded_carbon_gC_m2_sum`, `chara_present`, `community_completeness_supported`, `organic_carbon_basis_supported`).
   * Preserve the `9` `K2_POINT_FAIL_TARGET_UNVERIFIED` units explicitly with `target_status = EXCLUDED_NO_FIXED_K2_POINT_PASS` and `UNKNOWN` target values.
3. Compute `E0_utm_m, N0_utm_m` via `pyproj.Transformer.from_crs("EPSG:4326", "EPSG:32617", always_xy=True)` from `phaseD_qualified_cohort_v3_ledger` (`PHASE_F`) / `phaseL0_units` (`K2`) and assert exact cluster-count agreement against `phaseL2_r3_paired_cohorts_and_groups.csv`.

**Locked paired benchmarks (`experiment_id`), targets (`target_id`), and grouped folds (`cv_scheme`):**
* **Targets:** `TYPHA_LIVE_DRY_GM2` (`dry_g_m2`, primary) and `TYPHA_LIVE_CARBON_GCM2` (`carbon_gC_m2`, secondary, `100%` `TC_MEASURED`).
* **Paired `PHASE_F` experiments (`ALL_LAGS`):**
  1. `E1_PF_4WAY_C10_PRIMARY` (`PF_4WAY_COARSEST_TYPHA`, `C10 @ PRIMARY_100PCT_S0`, `n = 36`, `7` sites, `8` `C10` clusters): `PS_3m, S2_20m_COARSEST, S2_3frame_B8A, SR_6m_COARSEST`. CV: `LOCO_C10_CLUSTER` (`8` folds), `LOSO_SITE` (`7` folds), `L2CO_SPATIAL_S2_STRESS` (`2` folds, descriptive stress-test only).
  2. `E2_PF_4WAY_P0_INTERSECT36` (exact same `36` units & folds as `E1` under `P0 @ S0` across the same `4` branches; CV: `LOCO_C10_CLUSTER`, `LOSO_SITE`) — isolates `C10` vs `P0` spatial averaging unconfounded by `STA2|C1|F3` attrition.
  3. `E3_PF_4WAY_P0_FULL56` (`PF_4WAY_COARSEST_TYPHA`, `P0 @ PRIMARY_100PCT_S0`, `n = 56`, `8` sites, `10` `C10` clusters; CV: `LOCO_C10_CLUSTER`, `LOSO_SITE`).
  4. `E4_PF_RGB_3WAY_C10` (`PF_RGB_3WAY_TYPHA`, `C10 @ PRIMARY_100PCT_S0`, `n = 51`, `8` sites, `9` `C10` clusters): `PS_3m, S2_10m, SR_3m_RGB` restricted to common RGB predictors (`blue_refl, green_refl, red_refl, grvi` where `grvi = (green_refl - red_refl)/(green_refl + red_refl)`; CV: `LOCO_C10_CLUSTER`, `LOSO_SITE`).
  5. `E5_PF_SINGLEDATE_PSS2_C10` (`PF_SINGLE_DATE_PS_S2_TYPHA`, `C10 @ PRIMARY_100PCT_S0`, `n = 56`, `8` sites, `9` `C10` clusters): `PS_3m, S2_10m, S2_20m_COARSEST`; CV: `LOCO_C10_CLUSTER`, `LOSO_SITE`.
* **Deterministic fold construction:** Connected components under `hypot(dE_i - dE_j, dN_i - dN_j) <= 20.0 + 1e-6 m` (for `LOCO_C10_CLUSTER`, labeled `CL01..CLk` sorted by smallest `eval_id`), unique `(STA, cell, site)` sorted ascending (for `LOSO_SITE`), and connected components unioning `C10` distance `<= 20.0 + 1e-6 m` with shared `asset_or_seq_id` of `S2_20m_COARSEST` sorted by smallest `eval_id` (`L2CO_SPATIAL_S2_STRESS`, `2` folds). Assert `min_n_clusters == 8` (`E1/E2`) / `10` (`E3`) / `9` (`E4/E5`).

**Closed-form model families (`model_id`) & response scales (`response_scale`):**
* `M0_FOLD_MEAN` (`RAW_IDENTITY` only): $\hat{y}_{\text{test}} = \bar{y}_{\text{train}(f)}$.
* `M1_OLS_INDEX`: univariate closed-form OLS on `ndvi` (`E1, E2, E3, E5`) or `grvi` (`E4`).
* `M2_RIDGE_COMMON4B`: closed-form Ridge on `["blue_refl", "green_refl", "red_refl", "nir_refl", "ndvi", "ndwi_mcfeeters"]` (`E1, E2, E3, E5`); in `E4`, `M2_RIDGE_RGB4` on `["blue_refl", "green_refl", "red_refl", "grvi"]`.
* `M2_RIDGE_FULL5B`: closed-form Ridge adding `"re_refl"` (`7` predictors) on 5-band branches (`S2_20m_COARSEST, S2_3frame_B8A, SR_6m_COARSEST` in `E1, E2, E3, E5`; omitted on `PS_3m`, `S2_10m`, and `E4`).
* **Standardization, inner tuning & smearing (100% inside training fold $f$):**
  - Standardize predictors using training-fold mean $\mu_j$ and population SD $\sigma_j = \max(\text{std}_{\text{ddof}=0}(x_j), 10^{-12})$.
  - Select Ridge $\alpha^* \in \{0.01, 0.1, 1.0, 10.0, 100.0\}$ solving $(\mathbf{X}_s^\top \mathbf{X}_s + \alpha \mathbf{I}_p)\hat{\boldsymbol{\beta}} = \mathbf{X}_s^\top (z - \bar{z})$ by minimizing **inner leave-one-group-out MSE** on $z$ (inner groups = training-fold `C10` clusters for `LOCO_C10_CLUSTER` & `L2CO_SPATIAL_S2_STRESS`; training-fold sites for `LOSO_SITE`; ties broken in favor of larger $\alpha$), then refit on all of outer training fold $f$.
  - Evaluate `M1` & `M2` under `RAW_IDENTITY` ($z = y$, unclipped linear prediction, logging `n_negative_preds`) AND `LOG1P_SMEARING` ($z = \ln(1 + y)$, training-fold Duan smearing $S_f = \text{mean}_{\text{train}}(\exp(z_i - \hat{z}_i))$, capping $\hat{z}_j \le \max_{\text{train}}(z_i) + \ln(5.0)$ and logging `n_extrap_capped`, $\hat{y}_j = \max(0.0, S_f \exp(\hat{z}_j) - 1.0)$).

**Out-of-fold metrics, exact $2^G$ randomization, shift sensitivity & `K2` cross-year `PS_3m` transfer:**
* **`phaseL3_oof_metrics.csv`:** Pooled (`rmse_pooled`, `rel_rmse_pct = 100*rmse_pooled/mean(y)`, `mae_pooled`, `bias_pooled = mean(yhat - y)`, `r2_oof_vs_fold_mean = 1 - sum((y-yhat)^2)/sum((y-yhat_M0)^2)`), group-equal (`rmse_group_equal`, `mae_group_equal`), and exact two-sided $2^G$ group-level sign-flip randomization $p$-values vs `M0_FOLD_MEAN` on group mean MSE (`p_exact_vs_m0_mse`) and MAE (`p_exact_vs_m0_mae`) whenever $G \ge 6$ (`NOT_APPLICABLE` when $G < 6$ or `M0_FOLD_MEAN`).
* **`phaseL3_paired_comparisons.csv`:** On matched `(experiment_id, target_id, cv_scheme, model_id, response_scale)`, test `(SR_6m_COARSEST, S2_3frame_B8A)`, `(SR_6m_COARSEST, S2_20m_COARSEST)`, `(S2_3frame_B8A, S2_20m_COARSEST)`, `(PS_3m, SR_6m_COARSEST)`, `(PS_3m, S2_20m_COARSEST)` in `E1/E2/E3`; `(SR_3m_RGB, S2_10m)`, `(PS_3m, SR_3m_RGB)`, `(PS_3m, S2_10m)` in `E4`; `(PS_3m, S2_20m_COARSEST)`, `(PS_3m, S2_10m)`, `(S2_10m, S2_20m_COARSEST)` in `E5`; PLUS cross-support pairing `(E1_C10, E2_P0)` per branch across the `36` shared units, reporting `delta_rmse_pooled` ($A - B$), `delta_mae_pooled`, `mean_group_delta_mse`, `mean_group_delta_mae`, `n_groups_A_beats_B_mae`, `p_exact_group_mse`, `p_exact_group_mae`.
* **`phaseL3_shift_sensitivity.csv`:** Locked to the **`28` all-9-shift `PF_4WAY_COARSEST_TYPHA` `C10` units** (`7` `C10` clusters, `6` sites) across all `4` branches, both targets, `LOCO_C10_CLUSTER` & `LOSO_SITE`, and `M1_OLS_INDEX` + `M2_RIDGE_COMMON4B` (`RAW_IDENTITY` & `LOG1P_SMEARING`), contrasting `HELD_OUT_PERTURBATION` (`S0`-fitted fold models scored across all `9` shifts) vs `WHOLE_WORKFLOW_REFIT` (refitted per shift across `9` shifts), reporting `rmse_S0`, `rmse_min_9shifts`, `rmse_median_9shifts`, `rmse_max_9shifts`, `rmse_range_9shifts`, `mae_S0`, `mae_range_9shifts`, `unit_max_abs_pred_swing_median`, `unit_max_abs_pred_swing_p90`.
* **`phaseL3_k2_descriptive_and_transfer.csv`:**
  1. `K2_DESCRIPTIVE`: target & NDVI summaries (`median, iqr, min, max`, `spearman_rho_ndvi` with `inferential_status = DESCRIPTIVE_UNDERPOWERED_LT_6_SITES`) for `K2_PS_TYPHA_ALL16` (`16`, `C10` & `P0`), `K2_PS_TYPHA_MONOSPECIFIC12` (`12`), `K2_PS_TYPHA_MIXED4` (`4`, plus `nontarget_live_dry_median`), and `K2_PS_SAV_DESCRIPTIVE17` (`17`, with `U-COMPLETE` + `U-CHEM` caveats).
  2. `CROSS_YEAR_PS3M_TRANSFER`: `PS_3m` models (`M0_FOLD_MEAN`, `M1_OLS_INDEX`, `M2_RIDGE_COMMON4B` across `RAW_IDENTITY` & `LOG1P_SMEARING`, both supports `C10` & `P0`, both targets) trained on (a) `TRAIN_PF_ALL60_TYPHA` (`n = 60`, includes `13` `STA2` rows) AND (b) `TRAIN_PF_STA34_DISJOINT47` (`n = 47` `STA34`-only, site- and STA-disjoint from `K2` `STA2`), evaluated zero-shot on `EVAL_K2_ALL16`, `EVAL_K2_MONO12`, and `EVAL_K2_MIXED4` (`inferential_status = DESCRIPTIVE_TEMPORAL_TRANSFER_3_K2_SITES`).

**Closed `Phase L3` output files (`phaseL3_` prefix under section 2 artifact root):**
All CSVs UTF-8 RFC-4180, sorted deterministically by primary key, zero `UNKNOWN` numeric values where computable, complete enum rows in `summary.csv`:
1. `phaseL3_target_and_fold_table.csv` (`105` rows, sorted by `eval_id`)
2. `phaseL3_fold_predictions.csv` (sorted by `experiment_id, target_id, cv_scheme, product_branch, model_id, response_scale, eval_id`)
3. `phaseL3_fold_models.csv` (fitted intercept, $\alpha^*$, standardization scales, Duan smearing factor, coefficients JSON; sorted by `experiment_id, target_id, cv_scheme, product_branch, model_id, response_scale, fold_id`)
4. `phaseL3_oof_metrics.csv` (sorted by `experiment_id, target_id, cv_scheme, product_branch, model_id, response_scale`)
5. `phaseL3_paired_comparisons.csv` (sorted by `comparison_kind, experiment_id, target_id, cv_scheme, branch_A, branch_B, model_id, response_scale`)
6. `phaseL3_shift_sensitivity.csv` (sorted by `perturbation_mode, target_id, cv_scheme, product_branch, model_id, response_scale`)
7. `phaseL3_k2_descriptive_and_transfer.csv` (sorted by `analysis_kind, train_scope, eval_subset, support_id, target_id, model_id, response_scale`)
8. `phaseL3_summary.csv`, `phaseL3_validation.csv` (target/ledger reconciliation, fold disjointness, exact `M2` Ridge closed-form inner/outer verification, zero data leakage checks, `1,045/1,045` preservation, complete `0` GEE/Auth checks), `phaseL3_input_manifest.csv`, `phaseL3_output_manifest.csv`, `phaseL3_preservation_manifest.csv`, `phaseL3_run_metadata.csv`, `phaseL3_protocol.md`, `phaseL3_producer.py`.
Stop after writing and verifying all outputs (`validation_fail = 0`) for independent read-only audit before any Phase L4 proposal.

**Phase L3 audit closure (`PASS` via `phaseL3_`, 2026-11-19):** Executed once offline (`PFX = "phaseL3_"`, `sys.dont_write_bytecode = True`, `elapsed = 5.641 s`, `peak_rss = 127.20 MB`) by the internal `phase-executor` subagent after the external executor exhausted working budget on an incomplete `1,082`-line draft. Audited independently (`20/20 PASS` in `phaseL3_validation.csv`; `1,045/1,045` pre-L3 regular files byte-identical on disk and `1,046/1,046 UNCHANGED` in `phaseL3_preservation_manifest.csv`; `14/14` `phaseL3_output_manifest.csv` and `11/11` `phaseL3_input_manifest.csv` SHA-256 exact; `12` `__pycache__` files unchanged; `0` GEE/Auth/PyTorch/SR-forward calls; `1,061` regular files now frozen). Independent read-only Python recomputation confirmed `0` discrepancies across all `8` analytical CSVs (`492` `oof_metrics` rows max diff `6.11e-09`, `658` `paired_comparisons` rows max diff `6.53e-09`, `3,688` `fold_models` (`3,084` non-`M0` Ridge/OLS coef diff `<= 1e-8` with `max_exact_kkt = 3.615e-11` and `604` `M0_FOLD_MEAN` intercept diff `<= 4.90e-09`), `128` `shift_sensitivity` rows max diff `4.995e-09`, `136` `k2_descriptive_and_transfer` rows max diff `5.000e-09`, `306` `summary` rows max diff `0.000e+00`, and `0` blank/`NaN`/`Inf` tokens). Key empirical findings: (1) **`0/368` non-`M0` `LOCO_C10_CLUSTER`/`LOSO_SITE` spectral configurations beat `M0_FOLD_MEAN` out of fold** (`max r2_oof_vs_fold_mean = -0.0376` on `E4 SR_3m_RGB M1_OLS_INDEX RAW_IDENTITY` carbon LOCO; `-0.0384` `E3 S2_3frame_B8A M1 RAW` dry LOSO; `-0.0394` `E4 SR_3m_RGB M1 RAW` dry LOCO); (2) within `E1` (`n=36`), `SR_6m_COARSEST` vs `S2_20m_COARSEST` (`M1 RAW`) showed `dRMSE = -14.45 g/m^2` (`p_mse = 0.5234`) LOCO / `-14.86` (`p_mse = 0.5625`) LOSO; within `E5` (`n=56`), `S2_10m` beat `S2_20m_COARSEST` on `M2_RIDGE_COMMON4B` (`dRMSE = -10.11` to `-13.17`, `p_mse = 0.03125–0.046875`) while still worse than `M0` (`r2 = -0.2008` to `-0.2145`); `C10` vs `P0` (`n=36`) beat `P0` on `SR_6m_COARSEST M2_RIDGE_FULL5B` LOSO (`dRMSE = -10.90`/`-18.15`, `p_mse = 0.015625`) but slightly favored `P0` on `S2_20m_COARSEST` (`p >= 0.117`); (3) 9-shift sensitivity (`n=28`) under `HELD_OUT_PERTURBATION` reached `1.63–11.39 g/m^2` RMSE range (`4.45–41.16` median unit swing) on non-3-frame branches and up to `961.93` (`S2_3frame_B8A M2_COMMON4B LOG1P`), expanding under `WHOLE_WORKFLOW_REFIT` to `4.70–128.70` (`15.99–121.43` median swing) on non-3-frame branches and `44.34–1,563.05` on `S2_3frame_B8A`, while unregularized/log-smearing tail extrapolations occurred in `L2CO` (up to `5,507.58 g/m^2` on `PS_3m M1 LOG1P`, `cap=9`) and `PF_R37` (`obs=558.80`, `pred=3,899.72`, `alpha=0.01`); (4) `K2` descriptive (`16 Typha` `med=714.60, rho=-0.3000`; `12` monoculture `med=742.20, rho=-0.0140`; `4` mixed `med=319.20, nt_med=70.80, rho=+0.4000`; `17 SAV` `med=349.60, rho=+0.1789` dry / `med=88.27, rho=-0.0956` carbon) and zero-shot `PS_3m` `PHASE_F -> K2` transfer (`M2_COMMON4B`: `eval_r2_vs_train_mean = +0.0602` to `+0.0722` `ALL16`, `+0.0205` to `+0.0445` `MONO12`, with `+383.34` to `+409.97 g/m^2` positive bias on `MIXED4`) confirm small residual signal overwhelmed by within-STA spatial confounding and mixed-canopy mismatch. Section 9 readiness gates for **Phase L4** are **not** satisfied.

### Phase L3b-1: offline target, support, and 3 m sub-support reformulation (closed specification, `PFX = "phaseL3b1_"`, Step A1)

* **Purpose & inferential status:** Following Investigator approval (`2026-11-22`) of Tier A Step A1 (`ALTERNATIVES_FOR_AQUATIC_BIOMASS_CARBON_RS.md` §3), run one **100% offline** experiment testing whether reformulating the biophysical target (`LIVE_LEAVES` -> `CANOPY(LIVE+DEAD)`, `TOTAL_AG`, and Two-Stage `Canopy × LiveFrac`), evaluating at site-date composite and precision-weighted hierarchical scales, exploiting `3 m`/`6 m` sub-support texture & vegetated-cover distributions (`f_veg_nir`, `p90`, `IQR`, `CV`) inside `C10`, and anchoring `NIR` at open water removes the barriers identified after Phase L3. All results must carry explicit `provenance_tier = "POST_L3_REFORMULATED_PROSPECTIVE"` distinguishing exploratory diagnosis-motivated hypotheses (`CANOPY(L+D) ~ NIR`) from prospective multi-feature formulations. Keep all **`1,061`** pre-L3b1 files frozen (`0` GEE calls, `0` `Auth/*.json` / `AuthGEE` / `torch` imports, `sys.dont_write_bytecode = True`).
* **Frozen local inputs (`0` new GEE calls):** `phaseL3_target_and_fold_table.csv`, `phaseA_master_groundtruth.csv`, `phaseL0_component_links.csv`, `phaseK4_targetaudit_source_rows.csv`, `phaseL2_r3_support_features.csv`, `phaseL2_r3_unshifted_cell_weights.csv`, `phaseL2_r3_asset_grid_manifest.csv`, `phaseL2_r3_patches_ps_pf.npz`, `phaseL2_r3_patches_ps_k2.npz`, `phaseL2_r3_patches_s2_utm.npz`, `phaseH4_sr_inference_sanity_rows.csv`, and the `34` frozen `phaseH4_sr_out_*_primary.npz` (`sr10` `(256,256,3)` float32, `sr20` `(128,128,2)` float32).
* **Verified multi-pool targets (`60/60` `PF` & `16/16` `K2` `100%` `VERIFIED`):**
  1. `T1_LIVE_DRY` / `T1_LIVE_C` (`LIVE LEAVES`, `21.9%` of plant C — Phase L3 comparator);
  2. **`T2_CANOPY_LD_DRY` / `T2_CANOPY_LD_C` (PRIMARY `L3b-1` target:** `LIVE LEAVES + DEAD LEAVES`, `66.3%` of plant C);
  3. `T3_TOTAL_AG_DRY` / `T3_TOTAL_AG_C` (`LIVE LEAVES + DEAD LEAVES + SHOOTBASE`, `88.1%` of plant C);
  4. `T4_LIVE_FRAC` ($\phi_{\text{live}} = M_{\text{live}} / (M_{\text{live}} + M_{\text{dead}}) \in (0,1)$, modeled in clipped `logit` space with clip `[0.02, 0.98]`).
* **Exact `C10 @ S0` sub-support cell feature extraction:** Recompute support reflectance from every `PASS` cell in `phaseL2_r3_unshifted_cell_weights.csv` + the frozen `.npz` archives (asserting weighted band mean `max_abs_diff <= 1e-6` vs `phaseL2_r3_support_features.csv` across `100%` of units and all `6` branches before modeling). Within `C10 @ S0`, compute weighted `mean`, weighted `std`, `cv = std / max(mean, 1e-6)`, and weighted `p10`, `p50`, `p90`, `iqr = p90 - p10` on `nir_refl` (plus `red_refl` and `vari = (green-red)/(green+red-blue)` on RGB branches), vegetated cover fraction `f_veg_nir` (sum of `intended_weight_frac` for `PASS` cells with `nir > 0.08` and `ndwi < 0.15`, divided by total `PASS` weight), `nir_veg_only_mean` (weighted mean `nir` over vegetated cells, falling back to `nir_mean` if none), `dvi = nir - red`, `evi2 = 2.5*(nir - red)/(nir + 2.4*red + 1.0)`, Red-Edge `ndre = (nir - re)/(nir + re)`, `ci_re = nir/max(re,1e-6) - 1`, `psri = (red - blue)/max(re,1e-6)` (Red-Edge branches `S2_20m_COARSEST`, `S2_3frame_B8A`, `SR_6m_COARSEST`), and RGB `vari`, `exg = 2*green - red - blue` (`SR_3m_RGB`, `PS_3m`, `S2_10m`).
* **Benchmarks (`B1..B5`):**
  * `B1_COMPOSITE_E5_15SD` (`56` quadrats -> `15` site-dates across `8` sites; `PS_3m`, `S2_10m`, `S2_20m_COARSEST` at `C10`) and `B1_COMPOSITE_PF60_PS` (`60` quadrats -> `15` site-dates, `8` sites; `PS_3m` at `C10`), evaluated under `LOSO_SITE` (`G=8`, primary), `LOSD_SITE_DATE` (`G=15`), and `LODO_CAMPAIGN` (`G=5`, descriptive temporal stress).
  * `B2_COMPOSITE_E1_4WAY` (`36` quadrats -> `12` all site-dates & `10` multi-replicate `m>=2` site-dates across `7`/`6` sites; `PS_3m`, `SR_6m_COARSEST`, `S2_20m_COARSEST`, `S2_3frame_B8A` at `C10`).
  * `B3_COMPOSITE_E4_RGB3WAY` (`51` quadrats -> `14` site-dates across `8` sites; `PS_3m`, `SR_3m_RGB`, `S2_10m` at `C10`).
  * `B4_HIERARCHICAL_QUADRAT` (`E5 n=56`, `E1 n=36`, `PF60 n=60`): strictly training-fold precision-weighted site-date calibration ($w_{gs} = m_{gs} / (\hat{\sigma}^2_{\text{within}} + m_{gs}\hat{\sigma}^2_{\text{between}})$ with ANOVA components clipped $\ge 0$) scored on both held-out site-date composites and held-out individual `0.25 m²` quadrats (reporting oracle-normalized $R^2_{\text{vs\_oracle}} = R^2_{\text{OOF}} / R^2_{\max,\text{between}}$).
  * `B5_SCALE_GEOLOCATION_ABLATION`: exact `P0` collision variance table (`400/100/36/9/9 m²`), empirical `< 3 m`/`3–6 m`/`6–15 m`/`15–200 m` variogram, paired `P0` vs `C10` (`E1` vs `E2`, `n=36`) on `LIVE_LEAVES` and `CANOPY(L+D)`, and zero-shot cross-year `PS_3m` transfer (`PF60` and strictly STA-disjoint `STA34-47` -> `K2_16` `ALL16`/`MONO12`/`MIXED4` at both quadrat and `K2` `3`-site-date levels).
* **Closed-form low-dimensional models (`RAW_IDENTITY` primary, `KKT <= 1e-10`, linear features standardized per training fold):** `M0_FOLD_MEAN` (unweighted & precision-weighted), `M1_OLS_NDVI`, `M2_OLS_NIR`, `M3_WATER_ANCHORED_NIR` (1-parameter positive slope above verified dark-water `NIR = 0.0205`: $\hat{y} = \max(0, \hat{\beta}\cdot\max(0, \text{NIR} - 0.0205))$), `M4a_TEXTURE_P90_CV` (2-parameter Ridge on `[nir_p90, nir_cv]`, or `[vari_p90, red_cv]` on RGB-only `B3`, inner-CV $\alpha \in \{0.1, 1.0, 10.0, 100.0\}$), `M4b_HURDLE_VEG_COVER` (2-parameter Ridge on `[nir_veg_only_mean, f_veg_nir]`), `M5a_RE_NIR_PSRI` & `M5b_RE_NDRE_PSRI` (Red-Edge branches: `[nir_refl, psri]` & `[ndre, psri]`), and `M6_TWO_STAGE_COMPOSITIONAL` (Stage 1 `M2_OLS_NIR` / `M3_WATER_ANCHORED_NIR` for `CANOPY(L+D)` × Stage 2 Ridge on clipped logit `LIVE_FRAC` via `[ndvi, psri]` or `[ndvi, nir_refl]`, reconstructing `LIVE` and `CANOPY_C = 0.422*M_live + 0.449*M_dead`).
* **Required outputs (`phaseL3b1_*`):** `phaseL3b1_producer.py`, `phaseL3b1_multipool_targets_and_composites.csv`, `phaseL3b1_subsupport_features.csv`, `phaseL3b1_scale_geolocation_diagnostics.csv`, `phaseL3b1_oof_predictions.csv`, `phaseL3b1_oof_metrics.csv`, `phaseL3b1_paired_comparisons.csv`, `phaseL3b1_k2_transfer.csv`, `phaseL3b1_summary.csv`, `phaseL3b1_validation.csv` (`validation_fail = 0`), `phaseL3b1_input_manifest.csv`, `phaseL3b1_output_manifest.csv`, `phaseL3b1_preservation_manifest.csv`, `phaseL3b1_run_metadata.csv`, `phaseL3b1_protocol.md`, `phaseL3b1_progress.log`. Stop for independent read-only audit before any Step A2 (`Phase L3b-2`) GEE work.

**Phase L3b-1 execution & independent audit closure (`PASS` via `phaseL3b1_r2_`, 2026-11-22):**
* *Attempt 1 (`phaseL3b1_`):* Passed `13/13` `--dry-run` checks (`0` discrepancies `<= 4.998e-07`), then halted cleanly before writing output CSVs on `AttributeError: module 'shapely.geometry' has no attribute '__version__'` in `build_protocol_md()`; `3` partial files (`phaseL3b1_producer.py`, `phaseL3b1_progress.log`, empty `phaseL3b1_protocol.md`) preserved untouched (`1,064` files).
* *Retry 2 (`phaseL3b1_r2_`, `13/13 PASS`, `elapsed = 39.569 s`, `peak_rss = 452.76 MB`, **`1,080` regular files now frozen**):* Added `import shapely`, tested protocol/metadata in dry-run, and executed cleanly with `0` GEE/`Auth`/PyTorch/`SR`-forward calls and `0` `.pyc` creation (`__pycache__` = `12`). Independent read-only Python recomputation confirmed **`0` discrepancies across all tables and manifests**: `46/46` input manifest exact, `14/14` output manifest exact, `1,078/1,078` preservation manifest exact (`1,064/1,064` pre-r2 & `1,061/1,061` L0–L3 byte-identical), `76/76` quadrat & `73/73` composite multi-pool targets (`<= 3.33e-07`), `695/695` sub-support vs `phaseL2_r3_support_features` (`<= 5.00e-07`), raw `.npz` weighted quantiles (`mergesort` tie-matched to `0.00e+00`) & Red-Edge/PSRI (`<= 6.39e-08`), `4,428/4,428` OOF metrics (`<= 5.21e-07`), `6,699/6,699` paired comparisons (`<= 5.02e-07`), `K2` independent fits (`<= 4.12e-05` from CSV 8-dec vs full float64), `450/450` summary counts, and `0` forbidden tokens.
* *Verified empirical outcomes (`POST_L3_REFORMULATED_PROSPECTIVE`):* (1) **Target + water-anchored scale fix:** On `B1_COMPOSITE_PF60_PS` (`15` site-dates, `8` sites, `LOSO_SITE`), `T1_LIVE_DRY` `M1_OLS_NDVI` = `R²_OOF -0.1376` (`416.76 g/m²`) -> `T2_CANOPY_LD_DRY` (`LIVE+DEAD`) `M2_OLS_NIR` = `+0.3828` (`577.83`) -> **`M3_WATER_ANCHORED_NIR`** (`NIR > 0.0205`) = **`+0.5316` (`503.43 g/m²`)** dry / **`+0.5376` (`217.20 g C/m²`)** carbon (`M6_FOLDCF` `+0.5389`, `216.90 g C/m²`; `LODO_CAMPAIGN` `M3` `+0.4323` dry / `M6` `+0.4371` carbon). On `B4_HIERARCHICAL_PF60` (`QUADRAT_025M2`), `M3` reaches `+0.2150` (`44.4%` of exact between-stand oracle ceiling `0.4838`), vs `-0.0319` for `NDVI`. Adding submerged `SHOOTBASE` (`T3_TOTAL_AG_C`) drops `LOSO R²` to `+0.2091` (`M2`), quantifying basal water loss; `T4_LIVE_FRAC` stays unrecoverable in VIS–NIR (`R² <= -0.0415`), showing `SWIR` is required. (2) **Resolution & Red-Edge hypothesis:** Across identical `15` `E5` site-dates (`T2_CANOPY_LD_C`, `LOSO_SITE` `M3`), **`PS_3m` (`+0.4992`, `222.60`) > `S2_10m` (`+0.2972`, `263.70`) > `S2_20m_COARSEST` (`+0.2642`, `269.81`)** (`dRMSE = -41.10` / `-47.21 g C/m²`, `6/8` sites). In `B2_E1`, Red-Edge + Senescence **`M5b_RE_NDRE_PSRI`** boosts `SR_6m` (`+0.4714` `G=7`) and `S2_20m_COARSEST` (`+0.6252` `G=6`), while `RGB`-only `B3` fails (`R² <= +0.0876` on `SR_3m_RGB`). (3) **Why Step A2 (`Phase L3b-2`) is needed next:** `f_veg_nir = 1.0000` across `100%` (`1,226/1,226`) of passing Typha disks (dense internal stands lacking open-water hurdles, limiting `M4a`/`M4b`); small site count (`G=8`) leaves exact $2^8$ permutation non-significant (`p = 0.617–0.758` under `LOSO`, `0.249` under `LOSD`); and `P0` trails `C10` on `PS_3m` `T2_CANOPY_LD_DRY` (`dRMSE = -24.32 g/m²`) while cross-year `PS_3m` `STA34 -> K2` shows negative `NIR` bias (`-477` to `-661 g/m²`) and mixed-species `F3` error (`+1,015 g/m²`). Phase L4 remains unauthorized until multi-site/all-weather `Step A2` validates across `> 15–20` sites.

### Phase L3b-2: multi-sensor VSWIR + SAR + PlanetScope fusion and optical LAI-2200 / 6 m² validation bridge (closed specification, `PFX = "phaseL3b2a_"` & `"phaseL3b2b_"`, Step A2)

* **Purpose, two-phase firewall & immutability:** Execute **Step A2 (`Phase L3b-2`)** after Investigator authorization (`2026-11-22`) in two strictly separated, independently audited stages while keeping all **`1,080`** frozen regular files (`L0–L3b1`) byte-identical (`0` `.pyc` added, `sys.dont_write_bytecode = True`, `0` `/mnt/TOSHIBA_EXT1/PhD/SR/Auth/*.json` file accesses):
  1. **`Phase L3b-2a` (`PFX = "phaseL3b2a_"`, bounded GEE extraction + cohort harmonization under strict outcome quarantine):** Read ONLY identifiers, dates, and coordinates (`outcome_reads = 0` — zero access to dry biomass, carbon, LAI, stem density, or water depth). Harmonize the deduplicated unit roster and extract `100%` `C10` (`r = 10 m`, `314.16 m²`, primary) + `C20` (`r = 20 m`, `1,256.64 m²`, sensitivity) multi-sensor imagery into compressed `.npz` archives and feature tables (`<= 800` `computePixels` calls via `ee.Initialize(project="stas16to19")`, audited independently before `L3b-2b`).
  2. **`Phase L3b-2b` (`PFX = "phaseL3b2b_"`, 100% offline modeling & optical canopy bridge):** Read `L3b-2a` outputs + ground-truth biomass/carbon/LAI/density/water-depth tables (`0` GEE calls, `0` `Auth`, `0` `torch`), test `EXP1..EXP6` under `POST_L3_REFORMULATED_PROSPECTIVE`, and audit independently before updating readiness gates.
* **Authorized cohorts & verified inputs (zero double-counting):**
  * **Pure-Python `.xlsx` & `teros` cross-audit rule:** Because `tf_gpu` lacks `openpyxl`, `L3b2a`/`L3b2b` read `.xlsx` via a deterministic stdlib `zipfile` + `xml.etree.ElementTree` parser, cross-verified row-for-row against `/home/eamurciab/miniconda3/envs/teros/bin/python -B` (`openpyxl 3.1.5`) during independent audit (`0` discrepancies).
  * **`PFLUX_TYPHA_SD` (`27` site-dates, `9` sites, `126` `LIVE+DEAD` quadrats):** `phaseA_master_groundtruth.csv` + `phaseA_master_coordinate_evidence.csv` (prefer valid `primary_lat/lon` with `flag_a3_2015_invalid == False`, else `fallback_lat/lon`; fill `STA2 C1 OUT` subsites `5–8` from available site-date mean of `1–4`). *No-double-counting rule:* `PFLUX_2016` (`24` quadrats) encompasses `K2` `STA-2 C1` (`20` units), so `K2` is NEVER pooled with `PFLUX`.
  * **`MK_BIOMASS` (`MK_SECOND` `2015-10-06..13` `15` plots & `MK_THIRD` `2017-11-27..30` `15` plots):** `phaseD_additional_biomass_target_candidates.csv` (`component in {'LIVE_LEAVES', 'DEAD', 'SHOOTBASE', 'ROOTS', 'RHIZOMES'}`; note `MK_SECOND MK3 SHOOTBASE` lacks `TC %` so `14/15` have shootbase C and `15/15` have `CANOPY(L+D)` dry/C) + `Data/Data/STA34 Cell2A_2015_2018/STA34 WQ & Well Coordinates.csv` (`MK1–MK15`, `min_dist = 126 m`, `STATION_REFERENCE`, `m = 1` quadrat).
  * **`MK_OPTICAL_BRIDGE` (`2016–2018`, `15` `MK` stations):**
    - `LAI-2200` (`45` plot-dates across `2016-06-20..2017-02-10`) from `Data/Data/STA34 Cell2A_2015_2018/2016 Wet Season/STA34_LeafGrowth_LAI_Photo_2016_2017.xlsx` (`"Leaf Area Index"` sheet; note `2017–2018` workbook states `"No longer collected."`).
    - `6 m²` Cattail Density & Field Average Water Depth (`AWD, cm`, `90` unique plot-dates across `2016-06..2018-01`) from `STA34_Cattail Density_2016_2017.xlsx` (`"Jump Data"`, `45` rows) + `STA34_Cattail Density_2017_2018.xlsx` (`"JMP data"`, deduplicated by `(Plot, Date)` to remove the verbatim duplicate block rows `54..98` -> `45` unique rows, with `2017-11` matching `MK_THIRD` `1-to-1`). Deduplicate `(plot, date)` across cohorts in `phaseL3b2a_units.csv` with explicit boolean linkage flags (`has_mk_biomass`, `has_mk_lai`, `has_mk_density6m2`).
  * **`CT_STA1W_EXT` (`CT1–CT18`, exploratory third-STA validation):** Coordinates from Garmin MapSource `.gdb` `Data/Data/STA34 Cell2A_2015_2018/2015 Wet Season/1st Monitoring/GPS Data File/2015-06.gdb` (`WCt1..WCt18` int32 semicircles; log `CT19/CT20` as `EXCLUDED_NO_GPS_WAYPOINT`). Covers `CT_FINAL` (`18` plots, `2015-09-01..29`, `TC_FLAG_Q` flagged) + `CT_LAI_NOV` (`18` plots, `2015-11-10..12` from `STA 1W_LeafGroth_LAI_photo_2015.xlsx` `"Leaf Area Index"`).
* **GEE sensors, window/orbit rules & physical aggregation (`Phase L3b-2a`):**
  * **`COPERNICUS/S2_SR_HARMONIZED` (`S2_VSWIR_10B`):** native `10 m` `[B2, B3, B4, B8]` + `20 m` `[B5, B6, B7, B8A, B11, B12, SCL]`, scaled `/ 10000.0`, `SCL in {4, 5, 6}` + valid band masks (`phaseL1_r3` rules). Window `[-15 d, +15 d]`; prefer closest causal `lag <= 0` (`CAUSAL_PRE_OR_SAMEDAY`), fallback closest symmetric `lag in [+1, +15]` (`POST_HARVEST_SYMMETRIC`). Compute `B2..B12`, `ndvi, evi2, ndre1, ndre2, ci_re, psri_b6, psri_b5, ndii_b11, ndwi_b12, ndsvi, sti, ndti_swir, swir_ratio, gv_npv_contrast`.
  * **`COPERNICUS/S1_GRD_FLOAT` (`S1_SAR_IW`):** `IW`, dual-pol `VV + VH`, native `EPSG:32617` `10 m` linear power `['VV', 'VH', 'angle']` (MUST average linear power before `dB` conversion!). Prefer `ASCENDING` (`relativeOrbitNumber_start == 48`). Window `[-16 d, +16 d]`; prefer closest causal `[-16, 0]`, fallback symmetric `[+1, +16]`. Compute `vv_lin_mean, vh_lin_mean, vv_lin_std, vh_lin_std, angle_deg_mean, vv_db, vh_db, vv_gamma0_db, vh_gamma0_db, vh_vv_ratio_lin, vh_vv_db, rvi = 4*vh_lin/(vv_lin+vh_lin)`.
  * **`projects/stas16to19/assets/STAs20162019` (`PS_3m`):** `B1..B4, Q1..Q8`, scaled `/ 10000.0`, exact `L1` quality (`Q1==1, Q2..6==0, Q7>=80, Q8==0`, valid masks). Window `[-14 d, +14 d]`; prefer causal `[-14, 0]`, fallback symmetric `[+1, +14]`. Compute band means + `ndvi, evi2, dvi, vari, nir_p10, nir_p50, nir_p90, nir_std, nir_cv, nir_iqr, f_veg_nir, nir_veg_only_mean`.
  * **Exact `shapely` (`quad_segs=2048`) geometry at `C10` (PRIMARY) & `C20` (sensitivity):** Require `w_pass == 1.0` (`PRIMARY_100PCT`), logging `>= 0.90` fallback explicitly if triggered; deduplicate every `computePixels` tile fetch by `(sensor, asset_id, col0, row0, w, h, crs, transform)`.
* **Prospective `Phase L3b-2b` benchmarks (`EXP1..EXP6`), parsimonious models (`<= 6` features, closed-form/inner-CV Ridge `KKT <= 1e-10`), & inference:**
  * `EXP1_PFLUX_EXPANDED` (`G = 9` sites, causal `<= 0` vs full `|lag| <= 15`, `LOSO_SITE`/`LOSD_SITE_DATE`/`LODO_CAMPAIGN`, `T1..T4`); `EXP2_MK2017_15SITES` (`G = 15`, `C10` vs `C20`, `AWD cm` hydrology interaction); `EXP3_POOLED_24SITES_AND_TRANSFER` (`G = 24` sites + precision weighting + `coord_tier` check + `54` S1 plot-dates with `MK_2015` + cross-STA zero-shot & `Leave-One-Cell-Out`); `EXP4_OPTICAL_LAI2200_BRIDGE` (`45` `MK_LAI` `LOSO_SITE`/`LO_SEASON` + zero-shot `MK -> CT_LAI_NOV` on `S2 VSWIR`); `EXP5_6M2_STEM_DENSITY_AND_WATER_DEPTH` (`90` plot-dates + `S1 ~ AWD cm` confounding test); `EXP6_TWO_STAGE_SWIR_LIVE_FRAC_AND_C20` (`Canopy × LiveFrac(SWIR)` + `C10` vs `C20`).
  * Models: `M0_FOLD_MEAN` (unweighted & precision-weighted), `M_S2_NIR_WA`, `M_S2_RE_PSRI`, `M_S2_SWIR_NDII_STI`, `M_S2_SWIR_NDSVI_NDTI`, `M_S2_UNMIX_3EM` (strictly training-fold `GV/NPV/Water` `NNLS` unmixing -> `[f_GV, f_NPV, B8A]`), `M_S2_VSWIR_RIDGE`, `M_S1_VH_DB`, `M_S1_RVI_VH`, `M_S1_DUALPOL_RIDGE`, `M_S1_PLUS_AWD`, `M_PS_NIR_WA`, `M_PS_TEX_HURDLE`, `M_FUSE_S2_S1`, `M_FUSE_PS_S2SWIR`, `M_FUSE_ALL3`. Exact $2^G$ sign-flip randomization for $6 \le G \le 15$, fixed-seed `100,000`-draw Monte Carlo sign-flip + exact Wilcoxon for $G > 15$.
* **Required outputs:**
  * `phaseL3b2a_`: `producer.py`, `units.csv`, `scene_manifest.csv`, `features_c10_c20.csv`, `patches_s2_vswir.npz`, `patches_s1_float.npz`, `patches_ps.npz`, `summary.csv`, `validation.csv`, `input_manifest.csv`, `output_manifest.csv`, `preservation_manifest.csv`, `run_metadata.csv`, `protocol.md`, `progress.log`.
  * `phaseL3b2b_`: `producer.py`, `targets_harmonized.csv`, `oof_predictions.csv`, `oof_metrics.csv`, `paired_comparisons.csv`, `transfer_and_hydrology.csv`, `summary.csv`, `validation.csv`, `input_manifest.csv`, `output_manifest.csv`, `preservation_manifest.csv`, `run_metadata.csv`, `protocol.md`, `progress.log`.

**Phase L3b-2 execution & independent audit closure (`PASS` via `phaseL3b2a_` + `phaseL3b2b_`, 2026-11-22):**
* *`Phase L3b-2a` (`phaseL3b2a_`, `14/14 PASS`, `elapsed = 77.141 s`, `peak_rss = 484.23 MB`, `482 computePixels == 482` unique windows `<= 800`, `outcome_reads = 0`, `0` `.pyc` added -> **`1,095` regular files frozen**):* Harmonized `178` unique deduplicated units (`27` `PFLUX` SD from `126` foliar quadrats, `115` `MK1–15` plot-dates across `30` biomass / `45` `LAI-2200` / `90` deduplicated `6 m²` density rows, and `36` `STA-1W CT1–18` `.gdb` plot-dates) and extracted `S2_SR_HARMONIZED` 10-band VSWIR, `COPERNICUS/S1_GRD_FLOAT` linear-power `IW VV+VH`, and `PS_3m` over both `C10` (`r=10m`) and `C20` (`r=20m`). Independent read-only audit verified `14/14` output / `13/13` input / `1,080/1,080` preservation hashes, `0` forbidden tokens, `100%` `openpyxl` + `.gdb` + `phaseA` unit verification (`max_lat_lon_diff = 4.66e-9`), and `736/736` `.npz` feature recomputation (`S2 max_err = 4.01e-7`, `S1 unrounded FWD = 2.05e-7`, `PS col-major mergesort = 3.61e-9`).
* *`Phase L3b-2b` (`phaseL3b2b_`, `9/9 PASS`, 100% offline, `elapsed = 255.391 s`, `peak_rss = 512.73 MB`, `max_kkt = 1.273e-11`, `0` GEE/Auth/PyTorch/`.pyc` side effects -> **`1,109` regular files frozen**):* Independent read-only audit verified `13/13` output / `9/9` input / `1,095/1,095` preservation hashes, `178/178` targets via `openpyxl`/`phaseA`/`phaseD` (`MK/CT <= 9.1e-13`, `LAI/Density/AWD <= 3.33e-7`, `PFLUX <= 4.86e-9`), `3,587/3,587` OOF metrics from `128,333` predictions (`RMSE/MAE/Bias <= 8.70e-7`, `R² <= 5.50e-6`), `5,838/5,838` paired comparisons (`<= 8.27e-7`), and closed-form Ridge/logit/`NNLS` fold solves (`<= 4.95e-7`).
* *Verified empirical outcomes (`POST_L3_REFORMULATED_PROSPECTIVE`):* **(1) SWIR + Multi-Sensor Fusion solved `T4_LIVE_FRAC`:** On `EXP2 MK_2017` (`G=15`), `C20 M_FUSE_ALL3` achieved `R²_OOF = +0.6781` (`rho = 0.832, p_mse = 0.0106`), `M_FUSE_PS_S2SWIR = +0.5081` (`p = 0.0394`), and on `EXP3 COORD_TIER_ADJUSTED` (`n=34, G=24`), `M_FUSE_PS_S2SWIR` reached `+0.2895` (`p = 0.0292`); `EXP6` Two-Stage `T1_LIVE` beat 1-stage (`p = 0.0229`), while fusion beat single-sensor `PS_3m` (`-79` to `-193 g C/m²`, `p = 0.017–0.041`) and `PS_3m` beat `S2 NIR` (`p = 0.032`). **(2) `6 m²` scale-matched plots & `LAI-2200` bridge (`EXP4`/`EXP5`):** `DEAD_SHOOTS_M2` reached `+0.3879` (`p = 0.0139–0.0234`), `TOTAL_SHOOTS_M2 +0.3750` (`p = 0.0374`), and **`AWD_CM` water depth `+0.4135` (`RMSE = 12.04 cm`, `p = 0.0056–0.0068`)**; `MK_LAI` reached `+0.3364` (`M_FUSE_PS_S2SWIR C20`, `G=13`), and `f_veg_nir == 1.000` held on all `106/106` `PS` disks. **(3) Remaining bottlenecks requiring Step A3:** Field water depth (`AWD_CM`) strongly confounds `S2 NDSVI` (`partial rho = +0.389` `n=74`, `+0.860` `n=15`) and `S1` biomass residuals (`rho = +0.407`); static `S1` alone fails (`<= +0.010`); expanded `EXP1 PFLUX` lowers static single-sensor `R²` (`+0.435` `M_S2_NIR_WA`, `+0.205` full); and naive pooling (`<= +0.082`) or zero-shot cross-STA transfers (`<= +0.069`, `+371.5 g C/m²` bias) remain unsolved—keeping Phase L4 mapping unauthorized until hydrology (`DBHYDRO`) and multi-month integrals (`Step A3`) are tested.

### Phase L3b-3: causal GPU Super-Resolution replication, hydrology coupling, 365-day phenology, SAV bio-optics & operational regimes (closed specification, `PFX = "phaseL3b3a_r2_"` & `"phaseL3b3b_"`, Step A3)

* **Purpose, two-phase firewall & SFWMD DBHYDRO API check (2026-11-23):** Executed **Step A3 (`Phase L3b-3`)** to test (a) the **core thesis question**—whether strictly causal, free Super-Resolved Sentinel-2 (`SR 3 m RGB + SR 6 m B5/B8A`) replicates (or exceeds) paid `PlanetScope 3 m` alone and when fused with `S2 SWIR` + `S1 SAR` (`M_FUSE_SR_S2SWIR_S1` vs `M_FUSE_PS_S2SWIR_S1`, including exact `p=6` dimensionality parity)—alongside (b) hydrologic coupling (`USGS/3DEP 1 m`, `STA-3/4 Cell 2A G377/G378` stage, `STA-1W JUMP AWD`, and strictly nested OOF `SAT_AWD_HAT_OOF`), (c) causal `365-d` `HLS + S1` phenology, (d) `GEDI` & `SAV` bio-optics, and (e) `L3b-4` calibrated operational regime classifiers. Checking SFWMD's official 2026 guides confirmed that external programmatic REST pulls (`dataserviceproxy.api.sfwmd.gov/v1/ext/data/...`) strictly require an SFWMD-issued `client_id` & `client_secret` (`datarequests@sfwmd.gov`), while legacy `my.sfwmd.gov` is retired; `L3b-3a` therefore ingested local verified stage/depth records + `3DEP 1 m` + GEE/GPU features while exposing a clean `--dbhydro-dir` plug-in loader (`0` external CSVs loaded now).
* **Attempt 1 -> Closure (`phaseL3b3a_r2_` & `phaseL3b3b_`, `PASS` & independently audited, `1,141` regular files frozen):**
  * *Halted Attempt 1 (`phaseL3b3a_`, `2` files preserved -> `1,111` total):* Passed `8/8` `--dry-run`, then halted cleanly before any `computePixels` call (`0` calls) on `"COPERNICUS/S2_SR_HARMONIZED/" + ee.String(...)` (GEE rejects dynamic `ee.Image` asset IDs, requiring constant strings).
  * *Retry 2 (`phaseL3b3a_r2_`, `8/8 PASS`, `elapsed = 186.758 s`, `peak_rss = 1,287.70 MB`, `cuda` RTX 4060, `234 computePixels <= 400`, `18` GEE discovery RPCs, `outcome_reads = 0`, `0` `.pyc` -> `1,126` regular files):* Grouped causal stack discovery by unique `s0_id` (`18` batches), pulled `SCL`-masked cloud-safe median-filled `77×77` (`12`-band) & `38×38` (`9`-band) sequences (`CAUSAL_3FRAME_T2 = 58`, `CAUSAL_2FRAME_T1 = 30`, `SINGLE_FRAME_T1 = 29`; eliminating legacy `.unmask(0)` edge cliffs), ran `MultiOutputTemporalSRLearnedUps` (`best_model.pt` SHA-256 `b3161eb9...`) with `med sr20_area_r = 0.9816` (`0.7940–0.9985`) and `med sr10_area_r = 0.9678` (`0.2706–0.9923`), extracted `178/178` causal `365-d` `HLS+S1` phenology (`hls_n_clear_365d` `3–42`, `s1_n_365d` `2–33`, `max_img_date <= harvest_date`), `42/42` `3DEP 1 m/10 m`, `G377/G378` (`0.0150 ft` overlap), `STA-1W JUMP` (`35/36`), `GEDI` (`2/6` hits `rh98 = 2.97, 2.87 m`), and `29` `SAV` units. Independent read-only audit (`teros` + `tf_gpu`) verified `1,111/1,111` unchanged, `234/234` SR disk metrics recomputed from `patches_sr.npz` (`<= 5.00e-7`), and `openpyxl` stage/`AWD` cross-checks (`<= 1.13e-5 ft` / `0.00e+00 cm`).
  * *Stage 2 (`phaseL3b3b_`, `12/12 PASS`, 100% offline, `elapsed = 599.601 s`, `peak_rss = 247.45 MB`, `max_kkt = 3.274e-11`, `max_grad_inf = 3.332e-6`, `798/798` `SAT_AWD_HAT_OOF` leak checks `0` breaches, **`1,141` regular files frozen**, `__pycache__ = 12`):* Independent read-only audit verified `1,126/1,126` unchanged, `9/9` input & `14/14` output hashes exact, AST offline imports (`0` `ee`/`torch`/network), `1,657/1,657` OOF metrics (`RMSE/MAE/Bias <= 6.72e-7`, `R² <= 4.24e-6`), `1,783/1,783` paired comparisons (`<= 7.58e-7`; `exact_2G` matched within `1e-7` 6dp relative tolerance except 3 boundary tie flips at non-significant `p = 0.25–0.37`), and independent `15/15` fold Ridge LOSO checks (`<= 4.71e-7`, `KKT <= 1.42e-14`).
* **Verified empirical outcomes (`POST_L3_REFORMULATED_PROSPECTIVE`):**
  1. **Core Thesis — Causal `SR` Replication of `PlanetScope 3 m` (`EXP1`):** Under `LOSO_SITE` on identical units, free causal `SR` (`M_FUSE_SR_S2SWIR_S1` `p=6` / `M_SR_*`) matched or significantly outperformed both paid `M_FUSE_PS_S2SWIR_S1` and native `M_FUSE_S2_NATIVE_S1` on `EXP1E` `DEAD_SHOOTS_M2` (`ALL3 C10 n=57`: **`R² = +0.4996`**, `RMSE = 2.238`, `rho = +0.711, p_vs_m0 = 0.0140`; beating `PS p = 0.0203` & native `S2 p = 0.0368`; replicated at `C20 +0.4995` and `S2FREE n=74 +0.4382`), `EXP1B MK2017 C10` `T4_LIVE_FRAC` (**`+0.4875`** vs `PS -0.0106`, **`p = 0.0187`**; `M_SR_RE_PSRI` vs `M_PS_4B_FULL` **`p = 0.0150`**), `EXP1D MK_LAI C10` (`p = 0.0398` vs `PS`; `SR_TEX` vs `S2_NATIVE_S1 p = 0.0347–0.0471`), `EXP1A PFLUX C10` `T2_CANOPY_LD_C` (`M_SR_NIR_WA +0.4693` vs `S2 +0.4351` & `PS +0.2070`), and `PFLUX C20 T3_TOTAL_AG_C` (`M_FUSE_SR` vs `M_FUSE_PS` `p = 0.0469`). Conversely, paid `M_FUSE_PS_S2SWIR_S1 C20` still outperformed on `MK2017 C20 T4_LIVE_FRAC` (`+0.5798` vs `SR +0.4936`, `p_diff = 0.631`) and `T2_CANOPY_LD_C` (`+0.1992` vs `-0.0545`, `p = 0.0085`), `PFLUX T1_LIVE_C` (`p = 0.0039–0.0195`), and `MK2017 C10 T1_LIVE_C` (`+0.1773` vs `-0.0532`), while cross-cohort pooled `T2_CANOPY_LD_C` stayed near zero (`<= +0.0769` `C20`).
  2. **Hydrologic Coupling (`EXP2`):** Adding **`USGS 3DEP 1 m`** (`R² = +0.2795, p = 0.0712`) or **strictly nested `SAT_AWD_HAT_OOF`** (`+0.2607, p = 0.0335`) broke `S1`-only depth confounding on `n=90 DEAD_SHOOTS_M2` (`resid_rho_awd = -0.4387 -> -0.1528`, `R² = +0.0066`) and `TOTAL_SHOOTS_M2` (`-0.0171 -> +0.2145`), and lifted `GAUGE30_S2 TOTAL_SHOOTS_M2` (`M_FUSE_S2 +3DEP` `+0.1476 -> +0.2083, p = 0.0054`; `+G377_G378 +0.2218`), `POOLED_ALL3 T2_CANOPY_LD_C` (`M_FUSE_PS +SAT_AWD_HAT dRMSE = -11.97, p = 0.0137`), and `MK2017 T4_LIVE_FRAC` (`M_FUSE_PS +FIELD_AWD` `-0.0106 -> +0.3036, p = 0.0516`). However, within `STA-3/4 Cell 2A`, field `AWD_CM` varies `30–50 cm` on a single day (`43.0%` temporal variance vs `79.8%` with bed-elevation offset), local `G377/G378` stops `2017-05-01`, and blindly appending hydro predictors on small `n=15–19` optical Ridge fits degrades OOF error via dimensionality inflation.
  3. **Causal `365-d` Phenology (`EXP3`):** With `0` cloud dropouts across all `178` units, `M_PHENO_HLS_S1_365D` reached `AWD_CM R² = +0.4953` (`11.75 cm, p = 0.0057`) and `DEAD_SHOOTS_M2 +0.3562` (`p = 0.0342`) on `ALL90`, `DEAD_C +0.2121` (`p = 0.0484`) on `ALL57`, and adding compact `PHENO5` lifted `PFLUX_ALL3_19` `M_FUSE_SR_S2SWIR_S1` from `-0.325` to **`+0.6944` (`216.43 g C/m², p = 0.0625`)** on `T2_CANOPY_LD_C` and `+0.6114` on `T3_TOTAL_AG_C`.
  4. **`SAV` (`EXP4A`), `GEDI`, & Operational Regimes (`EXP4B`):** On `SAV_STA2_C1_2015` (`n=12, G=3`, `chara = 0.6667`), `hls_ndvi` correlated with `water_depth_cm` (`r = -0.727, rho = -0.709`), `hls_nir` (`r = -0.866`) and `hls_mndwi` (`r = +0.884`) tracked dry mass (`HLS_RAW` `G=3 LOSO R² = +0.7914`), whereas `G=2` `SAV_STA2_C3_K5` (`n=17`, `94.1%` *Chara*) failed `LOSO` (`<= -0.208`); `100%` of `SAV` targets retain `organic_carbon_basis_supported = False`. `GEDI` hit `2/6` `2019-10` plots (`rh98 = 2.97, 2.87 m`). Under `EXP4B`, operational binary regimes reached strong OOF discrimination: `REGIME_HIGH_DEAD_SHOOTS` (`M_FUSE_SR_TEX_S2SWIR_S1 C20`, `n=73`) **`bAcc = 0.8082, Macro-F1 = 0.8082, kappa = 0.6164, AUC = 0.8213, p_brier = 0.0259`**, and `REGIME_THATCH_ALERT` (`t4_live_frac < 0.30`, `POOLED_ALL3`, `G=24`) **`bAcc = 0.7298, AUC = 0.7757, p = 0.0258` (`M_S2_NATIVE_VSWIR C20`)** / `AUC = 0.8272, bAcc = 0.7279, p = 0.0699` (`M_FUSE_SR_TEX C20`), whereas continuous canopy biomass terciles (`bAcc <= 0.600` `MK2017`, `<= 0.482` pooled) and `> 1,000 g C/m²` thresholding (`<= 0.550`) remain weak.

### Phase L4: spatial-temporal application

Propose only if the gate in section 9 is met and the investigator authorizes
it. Specify the population, dates, map coverage, uncertainty and deployment
validation prospectively. Do not imply this stage is currently ready.

## 12. Investigator decision register

Recommendations remain separated from approvals. Record each approved choice,
rationale, evidence and protocol version before the relevant phase begins.

| When | Investigator decision | Recommended starting position | Approved status / locked decision (2026-11-18) |
|---|---|---|---|
| Before L0 | Authorize the revised offline run. No support, imagery or model choices needed. | Keep the approved provisional Phase F identifier link; audit the inventory independently. | **COMPLETED & AUDITED (2026-11-18):** `phaseL0_*` verified (`105` units, `207` links, `627/627` pre-existing hashes unchanged); auditor-verified `CROSS_EXACT_HARVEST = 0` recorded in §11/L0b. |
| After L0, before SR work | Authorize L0b and name the checkpoint and local manifests. After audit decide whether SR supports an independence claim, is descriptive only, or is withheld. Choose retrospective versus operational use. | Retrospective first; do not claim independent imagery if overlap is unknown. Use single-date and matched three-frame S2 comparators if testing added value beyond multitemporal S2. | **COMPLETED & AUDITED (2026-11-18):** `phaseL0b_*` passed (`43/43` validation checks; `0` split/overlap mismatches across `6,839` samples & `105` units; all dates `2022-01-30..2024-12-22`; `COPERNICUS/S2_SR_HARMONIZED` everywhere). **Full SR** cleared for retrospective in-STA paired hindcasts (`S2_B8A`, `S2_3frame_B8A`, `PS_SR`). |
| Before L1 | Choose the prototype supports and shifts, and the intended comparison: common nominal ground geometry, product-specific support, or both. Approve mixed-grid aggregation, per-product versus intersected valid area, quality masks, minimum coverage and treatment of unresolved weight. | Start with P0 and one common circle, centered plus a small set of named offsets. Keep a second radius or kernel as optional sensitivity, not a regression grid. | **COMPLETED & AUDITED (`PASS` via `phaseL1_r3_`, 2026-11-18):** `57/57 PASS`, `11/11` synthetic, `21/21` `P0 @ (0,0)`, `12/12` `LR10`/`LR20` (`2.975e-08`), `80/80` manifest hashes exact, `0` audit mismatches; `932` files frozen. |
| Before asset selection or extraction | Choose fixed K2 selections only or a separately logged neighborhood-first branch; lock image-to-harvest and PS-to-S2 lags (including treatment of post-harvest scenes), SR frame timing, and ranking/tie rules. | Keep fixed K2 as the first PS branch; evaluate reselection only if its purpose and eligibility rules are specified separately. | **COMPLETED & AUDITED (`PASS` via `phaseL2_r3_`, 2026-11-19):** `54/55 PASS` in-script + row 47 verified `12/12` `0.000e+00` on 3-key `(pixel, target_date, frame_index)` (`0` substantive discrepancies across `6` tables & `5` `.npz` archives, `500` unique windows, `1,025/1,025` pre-run intact, `20/20` manifest exact, `0` outcome reads); **`1,045` regular files frozen** without a redundant `r4` GEE re-run. |
| After L2 audit, before L3 | Choose whether to fit at all; lock the target, paired population, transfer question, groups/folds, minimum evidence and reporting, predictors/models, metrics and any prediction-shift analysis. Decide whether to pursue separate carbon, SAV, or a new species-restricted Typha definition. | Start with Typha live-leaf dry biomass and descriptive L2 diagnostics. Fit only if groups support it: training-fold mean plus simple linear models. Keep cohorts separate initially, SAV descriptive and carbon secondary; prefer measured TC. | **COMPLETED & AUDITED (`PASS` 2026-11-19 -> `phaseL3_`):** Baseline = `phaseL2_r3_*` (`1,045` files); primary target = `Typha` live-leaf dry biomass (`dry_g_m2`), secondary = carbon (`100%` `TC_MEASURED`); benchmarks `E1..E5`; `LOCO_C10_CLUSTER`, `LOSO_SITE` & `L2CO` stress; closed-form `M0..M2`; exact $2^G$ randomization; two-mode shift sensitivity (`n=28`); descriptive `K2` & `STA-3/4 -> STA-2` `PS_3m` transfer. All `20/20` validation checks passed (`0` audit recomputation mismatches; `1,061` files frozen). |
| After L3 audit, before L3b (alternative-physics & estimand reformulation) | Choose which alternative formulations/modalities to preregister and test under the **revised high-resolution hypothesis** (`9 m²` PlanetScope / SR `3 m` cuts same-pixel collisions from `51.4%` `S2 20 m` to `9.9%`, yet `< 3 m` cattail patchiness `578.5 g/m²` local SD + `100%` fallback GPS `Geolocation–Resolution Paradox` cause single-pixel `P0` to trail `C10` `314 m²` -> elevate `C10` site-date composites + `3 m` sub-support texture/cover + `SWIR/SAR` fusion + `67` local `LAI-2200` optical canopy profiles; keep `P0` as diagnostic proof). Organize execution into **Tier A (current resources: Step A1 `L3b-1` offline, Step A2 `L3b-2` free GEE `S2 VSWIR` + `S1 SAR` across expanded `126 PFLUX + MK/CT LAI-2200 + STA34 stage`, Step A3 `L3b-3`/`L3b-4` causal `SR` replication + `3DEP`/local stage + 365-d causal `HLS/S1` integrals + `SAV` bio-optics + regime classes, optional Step A4 `SWIR`-aware SR architecture retraining)** vs **Tier B (additional resources: §14 RTK-GNSS clusters, UAS LiDAR/SWIR, NISAR L-band, spaceborne hyperspectral)**. | Lock sequential **Tier A** execution starting with **Step A1 (`L3b-1`, zero-GEE offline)**, **Step A2 (`L3b-2`)**, and **Step A3 (`L3b-3`)** under fresh `phaseL3b_` prefixes while keeping all pre-existing frozen artifacts immutable; track **Tier B** separately for external funding/agency collaboration. | **STEPS A1, A2 & A3 COMPLETED & INDEPENDENTLY AUDITED (`PASS`, `2026-11-22..23`):** `Step A1` (`phaseL3b1_r2_`, `1,080` files) lifted `CANOPY(L+D)` `LOSO R²` to `+0.5316`–`+0.5389`. `Step A2` (`phaseL3b2a_` + `phaseL3b2b_`, `1,109` files) solved `T4_LIVE_FRAC` (`+0.6781`) and `6 m²` `DEAD_SHOOTS_M2` (`+0.3879`) / `AWD_CM` (`+0.4135`). **`Step A3` (`phaseL3b3a_r2_` `8/8 PASS` + `phaseL3b3b_` `12/12 PASS`, `1,141` files frozen)** proved free causal `SR + S2 SWIR + S1 SAR` replicates or beats paid `PS + SWIR + S1` on `DEAD_SHOOTS_M2` (`+0.4996, p = 0.0203`), `MK2017 C10 T4_LIVE_FRAC` (`+0.4875, p = 0.0187`), `MK_LAI` (`p = 0.0398`), and `REGIME_HIGH_DEAD_SHOOTS` (`bAcc = 0.8082, p = 0.0259`), while `PS C20` leads `MK2017 C20 T4_LIVE_FRAC` (`+0.5798`) & `T2_CANOPY_LD_C` (`+0.1992`); `3DEP`/`SAT_AWD_HAT` remove S1 depth confounding (`p = 0.0335`); causal `365d` `HLS+S1` reaches `AWD_CM +0.4953` (`p = 0.0057`) & `PFLUX +PHENO5 +0.6944`; and operational binary regimes (`bAcc = 0.730–0.808`) succeed while continuous cross-cohort biomass stays weak without external multi-cell SFWMD `DBHYDRO` API stage (`client_id`/`client_secret`) and Tier B 3D/`RTK` upgrades. |
| Before L4 | Decide whether validation supports mapping, and approve the population, dates, map coverage and permitted claims. | No maps, trends or stock estimates unless section 9 is satisfied. | **DO NOT AUTHORIZE PHASE L4 CONTINUOUS CARBON MAPPING (`2026-11-23`); AUTHORIZE ONLY QUALITATIVE MANAGEMENT-REGIME SCREENING AS EXPLORATORY DECISION SUPPORT PENDING EXTERNAL VALIDATION:** Even after `Step A3` (`phaseL3b3b_`), cross-cohort continuous `CANOPY(L+D)` regression remains near zero (`R² <= +0.0769` pooled `C20`) without phenology (`PFLUX`-only `+0.6944`) and canopy biomass terciles (`bAcc <= 0.482`) / `> 1,000 g C/m²` flags (`<= 0.550`) fail `§9` landscape stock mapping gates. Conversely, calibrated binary screening (`REGIME_HIGH_DEAD_SHOOTS` `bAcc = 0.8082`, `REGIME_THATCH_ALERT` `bAcc = 0.7298`, `AWD_CM` `R² = +0.4953`) demonstrates operational decision-support readiness inside `STA-3/4` / `STA-2`, with full landscape `Phase L4` deferred pending SFWMD `DBHYDRO` REST stage (`datarequests@sfwmd.gov`) + Tier B `RTK-GNSS` / UAS-LiDAR / `NISAR` campaigns (`§14`). |

For L2-L3, hand the executor a separate approved protocol with exact inputs,
outputs/headers, validation cases and stop conditions. Phase L1's numerical
constants (`EPSG:32617`, `P0` half-open cell rule, `shapely` `quad_segs=2048`
normalized to `disk_poly.area`, `INDEX_DENOM_TOL = 1e-6`, `SCL in {4, 5, 6}`,
`100%` fine-in-coarse validity, `INVALID_DATA`-first 4-way precedence, fixed
8-unit roster, and cached GEE native patch reads) are now frozen in section 11.
Before L2 lock the full-cohort paired eligibility and diagnostic summaries (and
note `41/42` `K2` `2016-09` S2 `SCL=9/10` rejections); before L3 lock fold
assignments, leakage checks and no-fit criteria. Availability and group counts
may inform these choices; held-out accuracy may not.

## 13. Revision audit and remaining gates

The external audit's key concerns were incorporated: all 42 units are
inventoried, support denominators and effective footprints are explicit,
scenario estimands and chronological policy are separated, and grouping is
tied to the intended transfer claim. The audit's proposed universal strict
coverage, minimum group count and temporal buffer are not adopted as facts;
these remain decisions. Its earlier SR chronology figures were independently
rechecked against the saved H3e records and corrected to section 2. This
revision still requires an independent audit; no analysis is authorized.
The subsequent audits identified L0 schema ambiguities and recommended
pruning the full regression grid. Section 11 closes the four remaining L0
schema issues, preserves the approved provisional Phase F identifier link,
and introduces L0b before SR work. L2 prioritizes direct descriptive
diagnostics; ICC, temporal transfer and regression remain conditional.
Section 12 separates investigator decisions from executor specifications.

| Risk examined | Design response | Residual limitation / gate |
|---|---|---|
| Uncertain quadrat coordinates | Fixed supports plus identical cross-sensor location shifts | No calibrated location distribution or recovered position |
| Mixed 3 m / 6 m SR bands | Native grids, co-supported reflectance and coarser-grid indices | Output spacing is not effective resolution; aggregation cannot recover true fine NIR |
| Mask and footprint bias | Exhaustive intended-weight denominator and explicit category weights | Q delivery provenance and threshold/unknown policies remain unresolved |
| Sampling/date mismatch | Signed lags and separate fixed and optional reselection branches | The 2016-2017 sample has few groups and many late images; lag policy is open |
| Leakage and optimistic validation | Frozen SR checkpoint and estimand-specific grouping proposals | Same-area training and unresolved chronology limit transfer claims; groups not yet chosen |
| Target ambiguity | Separate Typha, SAV, carbon and new-rule branches | Field collection/completeness and raw-weight trace remain unresolved |
| Selection on observed performance | Lock scenarios and selection before modeling; report all | Earlier work is already exploratory; this plan is not blinded to known results |
| Overclaiming maps | Explicit application gate | No present evidence establishes mapping readiness |

**Audit verdict (updated 2026-11-19):** Phases L0, L0b, L1
(`phaseL1_r3_`, `57/57 PASS`, `0` audit discrepancies, `932` files frozen),
L2 (`phaseL2_r3_`, `54/55 PASS` in-script + row 47 verified `12/12` `0.000e+00`
on 3-key `(pixel, target_date, frame_index)` without a redundant `r4` re-run;
`1,025/1,025` pre-run files intact, `0` discrepancies across all `6` tables,
`5` `.npz` archives / `500` physical GEE windows, and `64` summary rows; `1,045`
regular files frozen), and **L3 (`phaseL3_`, `20/20 PASS` in-script, `0`
independent recomputation discrepancies across all `8` analytical CSVs —
`492` `oof_metrics`, `658` `paired_comparisons`, `3,688` `fold_models`, `22,052`
`fold_predictions`, `128` `shift_sensitivity`, `136` `k2_descriptive_and_transfer`,
`306` `summary` — `1,045/1,045` pre-L3 regular files byte-identical, `14/14`
output & `11/11` input manifests exact, `12` `__pycache__` unchanged, `0`
GEE/`Auth`/`torch`/SR-forward calls; `1,061` regular files frozen)** are
completed and independently audited (`PASS`). Because **`0/368`** non-`M0`
`LOCO_C10_CLUSTER`/`LOSO_SITE` spectral configurations outperformed the
training-fold mean baseline out of fold (`max r2_oof_vs_fold_mean = -0.0376`),
`SR_6m_COARSEST` vs `S2_20m_COARSEST` showed no distinguishable difference in
`E1` (`p >= 0.523`), spatial holdout (`L2CO`) and 9-shift refit sensitivity
revealed large extrapolation/shift variance, and cross-year `PS_3m` transfer
achieved at most `+0.0722` `eval_r2_vs_train_mean` (`+0.0329` on `MONO12`
`STA-3/4 -> STA-2`), **Section 9 readiness gates for Phase L4 are not met**.
**Phase L3b-1 (Step A1, `phaseL3b1_r2_`, 100% offline) independent audit closure (`PASS`, 2026-11-22):** `13/13 PASS`, `0` audit discrepancies across `4,428` OOF metrics, `6,699` paired comparisons, `1,710` K2 rows, `450` summary rows, and `1,078/1,078` preservation rows (`1,080` recursive files frozen, `0` GEE/Auth/PyTorch/`.pyc` side effects). Switching target and support to `CANOPY(LIVE+DEAD)` site-date composites with open-water-anchored NIR broke the negative Phase L3 barrier (`LOSO R²_OOF = +0.5316` dry / `+0.5376`–`+0.5389` carbon; `LODO_CAMPAIGN = +0.4323`–`+0.4371`; `PS_3m +0.4992 > S2_10m +0.2972 > S2_20m +0.2642`; `0.25 m²` oracle-normalized `r2_vs_oracle = +0.4445`), while `T4_LIVE_FRAC` (`<= -0.0415`), submerged shootbases (`T3_TOTAL_AG_C = +0.2091`), and `G=8` permutation power (`p = 0.617–0.758`) remain unresolved without SWIR, SAR, water depth, and expanded sample size, so **Phase L4 mapping remains unauthorized**.
**Phase L3b-2 (Step A2, `phaseL3b2a_` + `phaseL3b2b_`) independent audit closure (`PASS`, 2026-11-22):** `phaseL3b2a_` (`14/14 PASS`, `482 computePixels == 482` unique GEE windows, `outcome_reads = 0`, `1,095` files frozen, `736/736` `.npz` rows verified to `<= 4.01e-7`) + `phaseL3b2b_` (`9/9 PASS`, 100% offline, `max_kkt = 1.273e-11`, `0` GEE/Auth/PyTorch/`.pyc` side effects, **`1,109` regular files frozen**, `178/178` targets + `3,587/3,587` OOF metrics + `5,838/5,838` paired comparisons + Ridge/logit/`NNLS` fold solves verified with `0` substantive discrepancies). Multi-sensor `S2 SWIR + PS 3 m + S1 SAR` fusion solved `T4_LIVE_FRAC` (`MK_2017 C20 R²_OOF = +0.6781, rho = 0.832, p = 0.0106`; `24`-site `COORD_TIER_ADJUSTED M_FUSE_PS_S2SWIR = +0.2895, p = 0.0292`), Two-Stage `T1_LIVE` beat 1-stage (`p = 0.0229`), and scale-matched `6 m²` `EXP5` plots reached significant out-of-site skill (`DEAD_SHOOTS_M2 +0.3879, p = 0.0139–0.0234`; `TOTAL_SHOOTS_M2 +0.3750, p = 0.0374`; **`AWD_CM` water depth `+0.4135, RMSE = 12.04 cm, p = 0.0056–0.0068`**). Because measured water depth (`AWD_CM`) strongly confounds `S2 NDSVI` (`partial rho = +0.389` `n=74`, `+0.860` `n=15`) and `S1` biomass residuals (`rho = +0.407`), static `S1` alone fails (`<= +0.010`), and cross-study/cross-STA transfers fail (`<= +0.082` pooled / `<= +0.069` zero-shot), **Phase L4 mapping remains unauthorized**.
**Phase L3b-3 (Step A3, `phaseL3b3a_r2_` + `phaseL3b3b_`) independent audit closure (`PASS`, 2026-11-23):** After Attempt 1 (`phaseL3b3a_`, `2` preserved files -> `1,111` total) halted before any `computePixels` call on dynamic `ee.Image` concatenation, `phaseL3b3a_r2_` (`8/8 PASS`, `elapsed = 186.758 s`, `cuda` RTX 4060, `234 computePixels <= 400`, `outcome_reads = 0`, `1,126` files frozen, `10/10` inputs + `14/14` outputs + `1,111/1,111` pre-existing hashes exact, `234/234` `.npz` SR disk recomputations `<= 5.00e-7`, `openpyxl` cross-checks `<= 1.13e-5 ft` / `0.00e+00 cm`, `178/178` causal `max_img_date <= harvest_date`) and 100% offline `phaseL3b3b_` (`12/12 PASS`, `elapsed = 599.601 s`, `max_kkt = 3.274e-11`, `max_grad_inf = 3.332e-6`, `798/798` `SAT_AWD_HAT_OOF` leak checks `0` breaches, **`1,141` regular files frozen**, `12` `__pycache__` unchanged; `1,657/1,657` OOF metrics `<= 4.24e-6` + `1,783/1,783` paired comparisons `<= 7.58e-7` + `15/15` Ridge folds `<= 4.71e-7` verified) passed with `0` substantive discrepancies. Free causal `SR + SWIR + S1` matched or beat paid `PS + SWIR + S1` and native `S2` on `DEAD_SHOOTS_M2` (`+0.4996`, `p = 0.0203`/`0.0368`), `MK2017 C10 T4_LIVE_FRAC` (`+0.4875, p = 0.0187`), `MK_LAI` (`p = 0.0398`), and `REGIME_HIGH_DEAD_SHOOTS` (`bAcc = 0.8082, p = 0.0259`), while `PS C20` retained an edge on `MK2017 C20 T4_LIVE_FRAC` (`+0.5798`) & `T2_CANOPY_LD_C` (`+0.1992`). `3DEP 1 m`/`SAT_AWD_HAT_OOF` removed `S1`-only depth confounding (`+0.0066 -> +0.2795/+0.2607, p = 0.0335`), causal `365d HLS+S1` lifted `AWD_CM` (`+0.4953, p = 0.0057`) & `PFLUX +PHENO5 T2_CANOPY_LD_C` (`+0.6944`), and binary operational thatch/dead-shoot regimes achieved `bAcc = 0.730–0.808` (`p = 0.0258–0.0259`), whereas pooled continuous carbon (`R² <= +0.0769` `C20`) and canopy terciles (`<= 0.600`) leave continuous **Phase L4** landscape carbon mapping **unauthorized**.
**Phase L3b-3c (Full Multi-Cell SFWMD DBHYDRO NAVD88 Hydrology Closure, `phaseL3b3c_`, 100% offline, `PASS`, 2026-11-23):** Ingesting sfwmd-data-202611231758.csv (SHA-256 `67ac7b0cf93a37d3f80187aa5effd555fdbefd6f68faf5fc8eab90e4f6d418b7`, filtered strictly to the `13` Approved `'A'` `ONEP` `ft - NAVD88` daily `STG DA MEAN` series across `STA-3/4 Cell 2A` `G377B/D_T`–`G378C/E_H`, `STA-3/4 Cell 3A` `G380B/E_T`–`G384C_H`, and `STA-2 Cell 1` `G329B_T`–`G330A..E_H`) expanded gauge stage coverage from `70/142` to **`142/142`** `STA-3/4 + STA-2` units (**`177/178 = 99.4%`** overall emergent with `STA-1W JUMP`, **`181/181`** antecedent days on all `142` units). Verified parallel barrel spread (`0.7–1.2 cm` median) and exact `NAVD88 - NGVD29` datum offsets (`-1.441` to `-1.451 ft`, zero double-shift). Run under `tf_gpu -B` (`elapsed = 99.231 s`, `10/10 PASS`, `max_kkt = 2.638e-11`, `2,727` nested `SAT_AWD` checks `0` breaches, `1,141/1,141` pre-existing files unchanged -> **`1,156` regular files frozen**, `12` `__pycache__` unchanged) and independently audited with `0` discrepancies (`10/10` inputs, `14/14` outputs, `142/142` raw parity `<= 4.97e-07`, `1,556/1,556` OOF metrics `<= 6.53e-06`, `1,349/1,349` paired comparisons, `1,021/1,021` `exact_2G`, `15/15` Ridge folds `max_kkt = 1.27e-11`): (1) **LiDAR 3DEP vs. Pure Stage Discovery:** pure `H_interp_navd88_ft` tracks field `AWD_CM` at `r = +0.9183` (`n=90`; `+0.9069` post-May 2017) and `M_DBHYDRO_STAGE_ONLY` achieves **`R²_OOF = +0.8096` (`RMSE = 7.22 cm, p = 0.000061`)** without satellites, whereas naive `H - DEM_1m` falls to `r = +0.3086` (`+0.0830` post-May 2017; inverted **`-0.6555`** on `MK_THIRD`) with **`+92.7 cm`** LiDAR water/litter elevation bias; (2) **Verified Hydrologic Gains:** on `MK_DENSITY_FULL57_ALL3 DEAD_SHOOTS_M2`, `M_FUSE_SR_S2SWIR_S1` improves from `+0.4996` to **`+0.6197` (`C10`, `RMSE = 1.95, p = 0.0921`)** / **`+0.6629` (`C20`, `RMSE = 1.84, p = 0.0292`)** and `M_S1_DUALPOL_RIDGE` (`n=90`) improves from `+0.0066` to **`+0.2840` (`p = 0.0454`)**; on `MK2017 C20 T1_LIVE_C`, `+HYDROPERIOD` lifts `PS` from `-0.4737` to **`+0.6564` (`57.73 g C/m², p = 0.0220`)** and `S2_NATIVE` `+LEGACY_DEMDEPTH` reaches **`+0.5938` (`p = 0.0385`)**; on `POOLED_ALL3_34 C20`, `+DBHYDRO` lifts `T3_TOTAL_AG_C` (`+0.05..0.07 -> +0.225..+0.235, p = 0.0051–0.0156`) and `SHOOTBASE_C` (`C10 SR: +0.475 -> +0.640, p = 0.0206`; `C20 SR: +0.522 -> +0.689, p = 0.0285` incremental above `is_mk_station`-adjusted `BASE`, while noting within-cohort `SHOOTBASE_C <= -0.125` and pooled standalone `0.655..0.783` reflect `PFLUX 327.8` vs `MK_THIRD 52.7 g C/m²` protocol offset plus hydroperiod); on `POOLED_57_PHENO`, `+DBHYDRO` lifts `T4_LIVE_FRAC` (`+0.221 -> +0.376, p = 0.0190`) and `T1_LIVE_C` (`-0.002 -> +0.133, p = 0.0030`); (3) **Core `SR` vs `PS` Ranking Preserved Under Real Stage:** free causal `SR+SWIR+S1+DBHYDRO` still significantly beats paid `PS+SWIR+S1+DBHYDRO` on `DEAD_SHOOTS_M2` (`C10 p = 0.0173`, `C20 p = 0.0020`), `POOLED_ALL3_34 C10 T2_CANOPY_LD_C` (`p = 0.0332`), and `C20 T4_LIVE_FRAC` (`p = 0.0143`), and beats `S2_NATIVE+DBHYDRO` on `DEAD_SHOOTS_M2` (`C10 p = 0.0156`) and `POOLED C20 T2_CANOPY_LD_C` (`p = 0.0230`), while `PS C20` leads `MK2017 C20 T1_LIVE_C` (`p = 0.0429`); (4) **Honest Negative Bound:** in small `PFLUX_ALL3_19` (`n=19, G=9`), adding 4–6 stage covariates to `SR+PHENO5` overfits and degrades `T2_CANOPY_LD_C` (`+0.6944 -> +0.0646, p = 0.0039`).
**Auditor recommendation for the `Before L4` & Next Gate:** keep continuous `Phase L4` wetland carbon stock mapping **unauthorized**; clear Manuscript 5 to report the physical barriers (`B1–B7`), the `3DEP` vs. `DBHYDRO` marsh LiDAR bias finding, and validated `Step A1–A3c` capabilities (**causal `SR + SWIR + S1` replication of `PS 3 m`, `DBHYDRO`-coupled shoot density `R² = +0.62–+0.66` & `AWD_CM` `R² = +0.81–+0.83`, `365d HLS+S1` `PFLUX` canopy models, and operational standing-dead thatch/shoot regime screening**), while leaving optional `SWIR`-band SR retraining (**Step A4**) and Section 14 `RTK-GNSS` / peat-bed bathymetry / `UAS-LiDAR` / `NISAR` campaigns as the defined forward path.

**Post-L3b-3c Cross-Era Radiometric Audit & Manuscript Framing Guardrail (2026-11-27):** Visual inspection of `MK_MK4_2018-01-22` (scene `20180122_152222_103e`), a 6-site/multi-date diagnostic gallery (`figures/Diagnostic_MultiSite_MultiDate_RGB_NIR_Gallery.png`), and cohort-level radiometric audits on `phaseL3b2a_features_c10_c20.csv` & `phaseL3b3a_r2_sr_features_c10_c20.csv` established the physical mechanism behind free Causal SR outperforming commercial `PS2` in `L3b-3b/3c`: EMO-TSR acts as a **"virtual SuperDove hindcaster"**, transferring `2022–2024` 8-band SuperDove radiometry (`B7` Red-Edge `697–713 nm`, `B8` NIR `845–885 nm`) onto clean `2016–2019` Sentinel-2 while avoiding archival 4-band `PS2` (`B1–B4`) flaws—specifically multi-satellite calibration drift (`MK57`: `16` scenes / `13` satellites, `r(PS_NIR, S2_B8A) = +0.708`, `CV = 0.661` vs `SR +0.971`, `CV = 0.226`; `PFLUX`: `11` scenes / `11` satellites, `r = +0.727` vs `SR +0.911`), unaligned visible bandpasses (`71/83 = 85.5%` matched `C10` units with `PS R/G > S2 R/G`, median `1.189` vs `1.093` and `SR 1.095`), unmasked `UDM2`-clear cloud shadows (`20180122_152222_103e` depressing `MK1/4/5` `PS/S2_B8A` to `0.365–0.446` vs `SR 0.952–1.024`), and missing Red-Edge (`M_SR_RE_PSRI` beating `M_PS_4B_FULL` by `-25.1%`, `p = 0.015` on `MK17 C10 Live Frac`). Crucially, the single-campaign control (`MK17_BIOMASS`, Nov 2017, `3` scenes / `3` satellites dominated by `0f32` `10/15`) restores `PS` NIR stability (`r(PS_NIR, S2_B8) = +0.932`) and allows native `3 m` `PS2` to reclaim the `C20` edge (`Canopy C +14.7% SR penalty, p = 0.008`; `Live Leaf C +Hydroperiod +84.6%, p = 0.043`; `Live Frac +0.580` vs `+0.494`). Against native single-date `S2`, 3-frame causal temporal attention and `6 m` `C10` unmixing yield additional RMSE reductions (`Dead Shoots C10 -10.3% p = 0.037` / `-15.0% +Stage p = 0.016`; `Total Shoots C20 +Stage -1.2% p = 0.009`; `Pooled Canopy C C20 +Stage -7.4% p = 0.023`). Manuscript 5 shall explicitly frame `SR > PS` as cross-era virtual SuperDove hindcasting over pre-2020 `PS2`—never as theoretical superiority over modern `2022+` SuperDove—while retaining the in-basin (`STA-2`/`STA-3/4`) training caveat.

## 14. Agency field-to-satellite co-design protocol for operational biophysical & carbon monitoring

**Purpose & operational transferability:** Environmental agencies increasingly
need remote sensing to quantify continuous biophysical and biogeochemical stocks
(`g dry m⁻²`, `g organic C m⁻²`, nutrient pools) rather than only categorical
cover or species maps. Every major methodological constraint encountered in
Phases `L0–L2` reflects a structural disconnect between legacy field sampling
(designed for quadrat ecology) and satellite radiometry. The eight-point
co-design standard below converts those verified bottlenecks into actionable
agency field SOPs transferable across aquatic vegetation, coastal blue carbon,
forage/agriculture, forestry, and water-quality monitoring:

| # | Verified Legacy Bottleneck (`Phases L0–L2`) | Mandatory Agency Field SOP Upgrade | Operational & Statistical Payoff | Generalizability Beyond Aquatic Macrophytes |
|---|---|---|---|---|
| **1** | `0.25 m²` clip quadrats tied to `10–25 m` fallback coordinates (`15.8%–32.9%` `NDVI` shift-to-between-site IQR). | Collect **sub-metre RTK/PPK GNSS** ($\le 0.3\text{–}0.5\text{ m}$) at plot **centre and corners** of a **nested `4–5`-subplot cluster inside a `10 m` radius (`C10`, `314 m²`) or aligned `20 m` S2 PSU**. | Replaces single-quadrat point-vs-pixel scale mismatch and bounds geolocation registration variance. | Universal for moderate-resolution (`10–30 m` S2/Landsat/NISAR) marsh, crop, rangeland, and forest inventories. |
| **2** | Single-species harvest omitting co-occurring vegetation/water/litter inside the optical footprint (`STA2\|C1\|F3` `q4`; SAV `U-COMPLETE`). | Log **both target pool AND full `10–20 m` optical-footprint inventory** (non-target live biomass or cover $\times$ height allometry, standing dead, exposed water/soil; **record explicit `0.0` for verified absences**). | Explains mixed-species optical bias (`96%` non-target canopy examples) and turns partial community sums into defensible total-stock targets. | Crucial wherever sensors integrate mixed layers (emergent/floating wetlands, savanna trees + grass, submerged seagrass/kelp). |
| **3** | Carbonate vs organic carbon ambiguity (`U-CHEM`: `16/17` *Chara* SAV units using unacidified `TC`) & missing raw tare sheets (`59/60` PF rows). | Mandate **acid-fumigated / HCl-treated `TOC`** (and separate `TIC`) whenever calcifiers, marl, or alkaline substrates exist; preserve immutable digital **wet/tare/lab chain-of-custody UUIDs**. | Prevents inorganic shell/marl carbonate from inflating climate/carbon stock accounting and passes external MRV audits. | Directly transferable to seagrass/shell beds, calcareous soils (`SOC` vs `SIC`), coral rubble, and blue-carbon crediting. |
| **4** | Destructive harvesting *before* satellite passes (`~83%` `PF` PS & `34/34` `H3e` 3rd frames post-harvest; `741/6,839` dec-to-jan circular wraps). | Synchronize harvesting strictly **`0` to `+5 d` AFTER** clear-sky overpass (`lag <= 0`) and restrict operational pipelines to **causal past-only `[t-2, t-1, t0]` image sequences**. | Eliminates plot-disturbance artifacts inside multitemporal windows and upgrades claims from retrospective hindcasting to real-time forecasting. | Required for crop yield forecasting, prescribed fire/mowing fuel monitoring, harvesting compliance, and bloom early warning. |
| **5** | Spatial & scene pseudo-replication (`K2` = `3` sites / `4` `C10` clusters; `PF` collapsing to `2` `(Spatial ∪ S2)` components; missing zero-mass endmembers). | Enforce **cluster-first power allocation**: `>= 12–20` independent sites **`> 150–250 m` apart** across `>= 2–3` distinct scenes/campaigns, spanning the full dynamic range down to `0 g m⁻²` water/bare endmembers. | Achieves defensible $2^G$ permutation power without fragile pseudoreplicates and stabilizes regression intercepts near `0` biomass. | Governs identifiability across ecological, forestry, and water-quality campaigns dominated by spatial/atmospheric correlation. |
| **6** | Destructive plot modification preventing repeat calibration & sensor decoupling. | Pair **non-destructive radiometric/LAI/height anchor plots** at clear-sky overpasses with offset destructive clip plots (`3–5 m` inside a uniform macro-stand) and selective **UAS/proximal spectrometer sweeps**. | Enables repeat temporal monitoring without harvesting the pixel under observation and separates sensor PSF from GPS error. | High value in protected wetlands, slow-growing perennials, rangeland transects, and long-term ecological stations. |
| **7** | Coarser mixed-grid / cloud attrition near parcel edges (`SR_6m` losing `24/60` rows vs `S2_10m` `56/60`; `.unmask(0)` tile-edge pooling; `41/42` `K2` `2016-09` `SCL=9/10`). | Maintain **`>= 20 m` levee/canal edge buffers** during PSU siting, check multi-frame cloud climatology pre-deployment, and never use zero-fill padding inside global-pooling SR architectures. | Maximizes usable multi-sensor intersection (`PS + S2 + SR`) and avoids silent contamination of tile-level temporal attention. | Essential in narrow riparian strips, smallholder aquaculture/farms, and cloudy coastal/tropical regions. |
| **8** | In-basin SR/ML training overlap (`2022–2024` SR trained on `STA-2` & `STA-3/4`; 8-band SuperDove vs 4-band `PS2` target shift, pre-2020 `PS2` multi-flock drift, & unmasked `UDM2` cloud shadows). | Reserve **strict geographic holdout basins/cells** excluded from foundation/SR training and include pseudo-invariant calibration targets for cross-era sensor transfer. | Validates true out-of-domain generalization (`Tier 2/3`) rather than basin-memorized hindcasting before landscape stock mapping (`§9`). | Standardizes external validation for foundation EO models in operational natural-capital and carbon inventories. |

Companion operational playbook and cross-domain blueprint: see `Section 7` of
`METHODOLOGICAL_LEARNINGS_AND_AGENT_PLAYBOOK.md`.
