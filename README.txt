REGRESSION ANALYZER PRO — FINAL VERIFIED RELEASE
================================================

Release: 2026.12.24-all-audit-recommendations
Saved-model format: RAP_MODEL_7
Deployment pipeline: closed_pipeline_gen_v5
Canonical application: RegressionAnalyzerPro.py
Application SHA-256: 88fc23e930289e70476ebf15710d95dd459399d70651689e660985ea42bb0ab4

PACKAGE CONTENTS
----------------
RegressionAnalyzerPro.py                         Standalone Tkinter application
RegressionAnalyzerPro_User_Manual_Final.pdf     Scientific user manual
requirements.txt                                Required Python dependencies
requirements-dev.txt                            Pinned static-analysis development dependencies
.github/workflows/verify.yml                    Ubuntu/Windows/macOS CI workflow
VERIFICATION_REPORT.json                        Enforced 29-suite test and QA report
minimum_dependency_verification.json            Complete suite at declared minimum versions
full_mode_verification.json                     Independent 14-model Full-mode check
shap_verification.json                          Real linear/tree/kernel SHAP PASS
tests/                                          Reproducible verification suites
tools/external_validation_analysis.py           Fixed-prediction external-analysis tool
tools/run_attached_data_validation.py           Reproducible attached-data grouped validation
tools/run_treatment_sensitivity.py               Frozen-prediction treatment/replicate sensitivity
attached_data_validation/                       DATA.xlsx splits, predictions, workbook and JSON reports
treatment_metadata_analysis/                    DATA(1).xlsx identity audit and treatment sensitivity

INSTALLATION AND START
----------------------
Use Python 3.12 or a compatible recent Python 3 release. From this directory:

    python -m pip install -r requirements.txt
    python RegressionAnalyzerPro.py

SHAP is optional and is not required for model fitting, validation, reporting, or
labelled importance outputs. To enable real SHAP integration, install shap separately.
Requirements include tested lower bounds and major-version upper bounds. This release
was tested with NumPy 2.2.5, pandas 2.3.2, scikit-learn 1.7.2, SciPy 1.16.2,
Matplotlib 3.10.3, openpyxl 3.1.5, Pillow 13.0.0, joblib 1.5.2 and threadpoolctl
3.6.0. Saved-model loading warns when the saved/current scikit-learn versions differ.

VERIFICATION STATUS
-------------------
- All 29 packaged non-SHAP suites pass on Linux with Python 3.12.12. The complete
  collection also passes in a separate environment using every declared minimum
  dependency version; see minimum_dependency_verification.json.
- The runner requires a nonempty suite collection and a zero exit status from every
  suite. Packaged tests enforce their internal checks with assertions; a collected
  failure cannot silently produce a green report.
- GUI verification was performed under an Xvfb virtual display.
- A GitHub Actions workflow is supplied for Ubuntu, Windows and macOS. Its minimum-dependency
  job runs the complete suite, not only a smoke test. The same complete minimum-dependency
  suite also passed locally. Native Windows/macOS runs remain CI configuration, not evidence
  that those platforms were executed in this Linux release environment.
- The adversarial suites detect previous fold/rank/diagnostic/selector defects and
  earlier release defects involving Stepwise and adjusted-R2 response-unit dependence,
  Kennard-Stone predictor-unit dependence, tiny-n tree resubstitution mislabelling,
  first-model-only membership, phantom constant-target fits, omitted tiny raw-equation
  terms and duplicated sample-level provenance. The newest suite additionally verifies
  best-first-interval selection, finite-only candidate failure isolation, unequal-group
  kNN feasibility, grouped F-limit suppression, adjusted-R2 df exports, prediction
  source/skipped-row accounting, Excel long-cell protection and lossless normalized
  provenance reconstruction. The final ten-recommendation suite additionally exercises the
  actual grouped residual-plot GUI path, terminal interval coverage, OLS-only rank labels,
  per-repeat adjusted-R2 metadata, exact kNN policy metadata, design-level fold deduplication,
  undefined single-repeat SD, duplicate prediction-column rejection and shared equation/SHAP
  extraction helpers. The comprehensive-remediation suite independently checks known
  Bonferroni/Holm/BH reference values, unsorted/tied and nonfinite p-values, the actual
  Excel Holm export, partial pairwise failure accounting, a borderline Stepwise BIC entry
  decision, full dataset hashing and removal of obsolete prediction assignments. The final
  audit-priority suite forces invalid three-model repeat pairing and requires all three pairs
  to be exported with Undefined significance, checks paired-repeat preflight, proves that
  calibration-only and holdout rankings can disagree, exercises small-cluster warnings,
  verifies Stepwise boundaries 11/12/49/50 and backward state refresh, checks the exact
  documentation contract and dead-code removal, and requires the three-OS CI workflow.
  The statistical-diagnostics suite checks baseline failures, sourced screening conventions,
  user tolerances, Undefined values, actual tuning-grid membership, coefficient alignment and
  numerical equation parity, including adversarial invalid inputs. It exercises the real model-completion GUI handler and confirms
  that the equation widget and Model_Statistical_Checks Excel sheet use identical shared rows.
  The publication-quality adversarial suite additionally proves negative/zero-skill failure
  despite GT pass, finite-but-wrong equation detection, byte-complete overflow recovery,
  prespecified representative selection, actual inner-fold selector calls, independence warnings,
  freeze/final-evaluation protocol behavior and zero-RMSE RPD parity across all production tools.
  The all-12 suite additionally checks representative point/interval identity in a real three-repeat
  run, external-best schema semantics, actual plot-helper wording, dynamic stored seeds, corrected
  inner-fold metadata, Stepwise permutation invariance, enforced core decomposition and native-OS
  CI/external-validation workflow readiness. The final semantic-remediation suite exports an
  actual four-repeat workbook and verifies every prediction value, source-row ID, repeat index,
  seed, split hash and provenance cell against the prespecified representative; it also forces
  a maximum-external-R2 repeat different from the maximum-Q2 repeat and a constant-external-target
  run with no finite external R2. It requires explicit undefined external-best metadata, removal
  of the full_nested result alias, and decomposition of deployment and Stepwise orchestration.
  The all-10 final-audit suite adds adversarial proof of backward removal from a two-predictor
  state, intercept-only constant-response fitting and zero-column fixed-specification scrambling,
  actual GUI acceptance of two external groups versus rejection of two calibration groups,
  selected-versus-actual PLSR components including per-fold caps, partial/all-failed model export
  accounting, prediction-domain flags and legacy-domain status, the 199-permutation default and
  p-value-resolution warnings, application/CLI metric/bootstrap parity, no D/E/F complexity grades,
  exact sample-ID alignment, minimum-dependency/three-OS CI readiness and RAP_MODEL_7 compatibility.
  The expert-audit remediation suite adds 12 executable groups covering nonzero-mean PCR
  equation parity, all-14-model and empty importance workbooks, legal/collision-safe Excel
  titles, multipass Stepwise backward convergence and column-permutation invariance,
  third-repeat failure accounting, grouped two-repeat tree tuning with nested preprocessing,
  feature/hyperparameter stability exports, final GPR/MLP optimization metadata, fixed versus
  full Y-scramble scope, blank-group rejection, application-build warnings, trusted saved-model
  load/predict compatibility and dynamic attached-data group labels.
  Native Windows/macOS execution and independent field validation remain explicit unperformed
  boundaries rather than fabricated PASS claims.
- Production source and command-line tools pass pyflakes 3.4.0. Radon 5.1.0 reports no
  D-, E- or F-grade functions after the final orchestration decomposition. Intentional
  PyInstaller hidden imports are explicitly referenced, and upgrade residue was removed.
- The reproducible Full-mode suite completed all 14 models with finite Q2 values,
  finite external predictions, and closed-pipeline prediction agreement. Maximum
  closed-pipeline error was 3.019806626980426e-14; maximum raw-equation error was
  2.6645352591003757e-15. Corrected standardized importance was checked. Full-mode
  trees now use two-repeat inner CV with every data-driven preprocessing step refitted
  inside each tuning-training fold; Fast mode retains its explicitly labelled holdout.
- Real SHAP integration passed with SHAP 0.54.1 for Ridge (LinearExplainer),
  Random Forest (TreeExplainer), and SVR (KernelExplainer), using seeded actual-row
  explanation/background samples. Five-item legacy render payloads were also checked.
- Gaussian Process optimizer-bound warnings were captured and disclosed rather than
  silently discarded.
- The 21-page PDF manual was rendered page by page and visually inspected, including the
  contents page, tables, code blocks, pagination, and text boundaries. No clipping, overflow,
  blank pages, broken glyphs, or orphaned final-page content remains. The final low-content
  page is the intentional statistical-reference list.

Run the packaged verification again with:

    xvfb-run -a python tests/run_all_tests.py RegressionAnalyzerPro.py \
      --report VERIFICATION_REPORT.json

Run the separate real-SHAP integration with:

    xvfb-run -a python tests/test_shap_real.py RegressionAnalyzerPro.py

On a system with a working graphical display, xvfb-run may be omitted.

Run the same static analysis used by CI with:

    python -m pip install -r requirements-dev.txt
    python -m pyflakes RegressionAnalyzerPro.py tools/external_validation_analysis.py \
      tools/run_attached_data_validation.py tools/run_treatment_sensitivity.py

2026-12-24 COMPREHENSIVE EXPERT-AUDIT REMEDIATION
------------------------------------------------
- Excel worksheet titles are sanitized, limited to 31 characters and made unique without
  case-insensitive collisions. All-model importance export therefore supports "MLP / ANN";
  an explicit Run_Outcome sheet is written when no importance vectors are available.
- Standalone PCR intercept reconstruction now includes the PCA mean offset. Both direct
  nonzero-mean prediction parity and the application's raw-unit equation are tested.
- Stepwise backward removal repeats until all retained eligible predictors satisfy p_remove
  or a numerical stopping condition occurs. Outer forward/backward cycles stop on revisited
  feature states. Deterministic column-permutation invariance remains enforced.
- A model failing after earlier successful repeats exports the true completed, attempted and
  unattempted counts plus strict-JSON partial-repeat provenance. Partial metrics are not
  promoted to completed model results or replaced by zero.
- Full-mode tree hyperparameters are selected by two-repeat pooled out-of-fold inner CV.
  Feature selection, Stepwise, mean handling and scaling are refitted inside every tuning-
  training fold. Candidate scores and repeat memberships are exported. Fast-mode holdouts
  remain explicitly heuristic. This intentional change can alter tree predictions; in the
  refreshed attached-data run only Gradient Boosting predictions changed, while the
  calibration-selected GPR and its held-out metrics remained unchanged.
- Calibration_Model_Selection, Inner_Tuning, Methods and RAP_PROVENANCE_2 now expose
  outer-fit feature-selection frequencies, feature-set variation and tuned-parameter counts.
  No workbook sheet was added. GPR exports the final fitted kernel/amplitude/length/theta,
  distinct from the CV-selected initial length. MLP exports iterations, budget and final loss;
  these optimization diagnostics are not predictive validation.
- Fixed-specification Y-scrambling explicitly freezes observed-y representative features and
  hyperparameters and does not repeat adaptive selection/tuning. Full-pipeline scrambling
  repeats the complete adaptive nested procedure and remains the recommended default. GUI,
  displayed summaries and JSON reports disclose the conditional versus full-pipeline scope.
- Blank or whitespace-only group labels are rejected with zero-based source positions;
  genuinely missing groups retain the existing complete-case policy. Attached-data figures
  use actual held-out group membership rather than hardcoded genotype labels.
- Saved-model loading and prediction metadata compare saved and running application SHA-256
  values and warn on mismatch without blocking trusted backward-compatible loading. A hash
  match identifies source bytes only; it does not certify scientific validity.

CORRECTED STATISTICAL AND REPORTING BEHAVIOR
--------------------------------------------
- Optional X/y sample-ID alignment requires unique, nonmissing IDs and identical ID sets,
  then reorders y to X without intersection or truncation. ID columns are excluded from
  predictors. Positional pairing remains available with explicit confirmation.
- Calibration grouping requires at least three groups. External grouping requires at least
  two groups so that the executable whole-cluster bootstrap can be used; both the actual GUI
  dialog and external-array preparation enforce these role-specific requirements.
- Bonferroni, Holm and Benjamini-Hochberg corrections are centralized in a finite-only
  helper. Holm uses the correct forward cumulative maximum and BH the reverse cumulative
  minimum; independent known-value and actual-workbook tests cover unsorted inputs,
  nonfinite values and significance labels. Model_Pairwise_Tests lists every planned pair
  with valid/skipped/undefined status, error/warning, planned/valid/excluded counts and the
  completed-test multiplicity family. Undefined p-values are never called nonsignificant.
- Stepwise small-n BIC uses a per-predictor extra penalty, so the penalty changes entry
  decisions instead of cancelling between null and candidate models. Forward entry requires
  p-enter, BIC improvement and the applicable quick-CV gate exactly at 12<=n<50. Backward
  removal is p_remove-driven only and repeats to a stable retained state; BIC/CV are refreshed
  afterward and do not veto removal.
  Selection p-values are screening criteria, not confirmatory post-selection inference.
  Null, candidate and backward-refresh calculations share one BIC helper. All eligible forward
  candidates are evaluated before deterministic ranking by entry p-value, BIC, quick-CV and a
  feature-content digest; selection is therefore invariant to predictor enumeration order.
  Backward p_remove applies at every nonempty state, including one and two predictors. If
  backward removal empties the set, forward search may continue while BIC improves. If no
  predictor is supported, Stepwise fits an explicit intercept-only training-mean model with
  zero coefficients; the retired strongest-|r| forced-predictor fallback is never used.
  Boundary, two-predictor backward-removal, 24 ordinary column-permutation and constant-response
  intercept-only cases cover the executable policy.
- Calibration_Model_Selection ranks model families only by calibration nested out-of-fold Q2
  and contains no holdout metrics. Model_Comparison remains an exploratory holdout-RMSEP
  ranking and explicitly warns that using it for model choice makes performance
  selection-contaminated. Freeze the calibration-selected specification before final
  evaluation on untouched external data.
- Regression Equations & Coefficients now leads with averaged predictive quality. Negative or
  zero averaged Q2/R2_Ext explicitly fails the mean-based baseline-skill check, even if a
  representative-repeat Golbraikh-Tropsha screen passes. Q2>=0.5 is labelled as a QSAR screening
  convention (Tropsha et al., 2003), external R2>0.6 as one GT component, and CCC>=0.85 as an
  optional QSAR agreement benchmark (Chirico and Gramatica, 2012), with the CCC limitations
  described by Wadoux and Minasny (2024). RPD bands are explicitly soil/NIR-style heuristics.
  RMSEC/RMSEP use optional user response-unit tolerances; NRMSEC/SD and NRMSEP/SD provide
  unitless but dataset-dependent context. Training/adjusted R2 remain calibration diagnostics.
  The same rows feed Model_Statistical_Checks in a maximum 19-sheet workbook. Representative GT
  is secondary and cannot override failed averaged Q2/R2. Parameter rows check actual evaluated
  grids; linear models require both finite feature-aligned coefficients and numerical raw-equation
  prediction parity. Validation-design rows detect shared groups, exact row matches and duplicates.
  None of these screens is independent biological or field-validity proof.
- Whole-cluster fixed-prediction intervals now include explicit precision metadata and
  warnings: fewer than 10 groups is very coarse, 10-19 is low precision, and 20 or more
  remains exploratory. Intervals are not suppressed, but are never presented as
  confirmatory population intervals. Grouped pairwise tests with fewer than 10 groups
  also receive a low-power exploratory warning.
- Dataset metadata now stores the full 64-character SHA-256 and a separate 16-character
  display prefix. Methods, manifests, scramble JSON and prediction metadata preserve the
  distinction. Redundant prediction-table assignments left by earlier upgrades were removed.
- Requested and actual outer/inner fold counts are separate. Full repeat split and
  Q2 outer-fold memberships are retained in SHA-256 registries shared across models;
  model-repeat records hold references plus model-specific inner tuning, avoiding
  sample-array duplication without losing reproducibility. Repeat_Provenance,
  Split_Membership, Q2_Fold_Membership and Inner_Tuning normalize every reference in
  the workbook. Q2 memberships are design-level rather than repeated per model. The
  RAP_PROVENANCE_2 sidecar stores each unique run-metadata document once under a
  content SHA-256, with lightweight per-model references. A same-basename
  .provenance.json sidecar preserves complete strict-JSON metadata/registries. Every text
  cell above Excel's 32,767-character limit is stored in an RAP_EXCEL_OVERFLOW_1 registry
  with cell ID, sheet, Excel row, column, original length, UTF-8 SHA-256 and the complete
  original string. Excel contains only a hash-bearing pointer. Main reports embed the registry;
  prediction, SHAP and importance workbooks write same-basename overflow JSON companions.
  Q2 text, Methods and Run_Manifest never call a capped run 5-fold when fewer folds were used.
- OLS effective design rank is calculated from the actual standardized fitted design and is
  invariant to predictor units. It is exported only for OLS; non-OLS models report fitted
  predictor count separately and never relabel that count as effective rank. Stepwise
  selection uses training-only standardized X/y and full-rank SVD covariance without
  absolute SE offsets; selected features are invariant to response/predictor units. Ridge
  adjusted-R2 uses p as a descriptive upper-bound proxy; Lasso/ElasticNet count scaled-y
  coefficients with a relative floor, making adjusted R2 response-unit invariant. Model df,
  residual df, proxy type and coefficient floor are exported for every repeat in
  Repeat_Provenance and the JSON sidecar, with representative-repeat fields separately
  identified in Summary, Equations, Methods and saved-model provenance; nonlinear models
  are explicitly not applicable.
- Classical residual s and Fisher F require prespecified, full-rank, independent-row
  OLS with positive residual df and no requested selection. Grouped OLS is explicitly
  descriptive_only_grouped_errors and returns NaN s/F. Post-selection, rank-deficient
  and nonpositive-df cases also remain Undefined.
- Standardized linear importance divides standardized-X coefficients by population
  SD(training y). Zero target variance produces Undefined importance.
- VIP/correlation selectors export threshold-pass counts, score ranges, cap/fallback
  status and an explicit deterministic fallback reason when no feature passes the
  threshold. Interval selection maximizes the finite single-candidate CV score in its
  first round, then requires finite positive gains; stop reasons and final CV score
  are exported. A terminal full-width interval is always added when needed, so every
  predictor—including the final tail predictor—is eligible. Candidate intervals and
  complete-coverage status are exported. No finite candidate causes an explicit failure,
  not an all-True mask.
- Feature selection, optional Stepwise selection, mean handling and StandardScaler are refitted
  inside every inner-tuning training fold as well as every outer-training fold. Inner validation
  therefore cannot influence the selector used for its own transformation. Inner grids isolate
  expected candidate exceptions and reject nonfinite OOF values or scores. Only finite candidates can win; candidate status/error/score, selected
  value, best score and default fallback reason are exported. PLSR/PCR components
  and kNN k are capped by the smallest actual inner-training fold, including
  unequal-group designs. PLSR/PCR exports distinguish the selected candidate count from
  the actual fitted component count after feature/sample caps, both for the representative
  fit and for every outer fold. kNN metadata is generated from the same executable rule as
  tuning: max_k=min(10,max(1,n//3),max(1,min_inner_train)).
- Diagnostic states distinguish complete, insufficient observations, residual-only
  distance failure and procedure failure. Combined n_outliers is NaN unless complete;
  residual/distance/squared-distance counts, errors, covariance rank/condition,
  regularization, dependence design and limit basis are exported. GUI plots suppress
  invalid F limits and NaN percentiles. Labels correctly describe feature-space
  Mahalanobis distances rather than automatically calling them Hotelling inference
  or regression leverage.
- Classical squared-Mahalanobis F limits require full-rank, well-conditioned,
  unregularized covariance, valid df and independent rows. Grouped diagnostics always
  use descriptive robust upper tails with no classical F limit, including the main
  residual-plot path and the separate distance-diagnostics window. Otherwise
  regularization and robust thresholds are explicit. Robust MAD scores use a relative
  numerical floor.
- Model-family failures are isolated: cancellation remains control flow, but another model's
  exception no longer aborts the whole run. Failed rows show Undefined metrics and Failed status;
  Model_Execution_Status records requested/completed repeats, exception, error and traceback tail.
  Run metadata counts requested/completed/failed model families, and partial or all-failed runs
  retain explicit export accounting without fabricated predictions or metrics.
- Requested/completed repeats and per-metric completed/not-NaN/finite counts are
  exported. Repeat SD is a descriptive population SD, not an independent-sample
  standard error. It is Undefined with fewer than two finite repeats or when any
  non-NaN repeat value is infinite; a single repeat is never reported as zero SD.
  The representative is prespecified as the first completed repeat (normally seed 42) without
  inspecting any performance metric. Equations, deployment, plots, GT and intervals use that same
  representative. Highest-external-R2 fields are exploratory only and are stored separately.
  Representative/external-best indices, seeds and full train/test-membership SHA-256 are exported.
  RAP_RESULT_CONTRACT_3 centralizes representative metrics, stored seeds and plot/report wording.
  External_CI_Representative point estimates and intervals use exactly the same representative
  predictions. Calibration_Values and Validation_Values now export the representative repeat
  index, seed, split hash and dynamic provenance text on every row; they never call those rows
  an external-best repeat. Methods reports representative Q2 and averaged Q2 separately and
  does not label external-best-repeat Q2 as the maximum Q2. The Summary schema
  RAP_SUMMARY_3_EXTERNAL_BEST_STATE retains explicit R2/RMSEP/CCC/RPD_External_Best_R2_Repeat
  fields and adds external-best index/seed/split/status. It also exposes selected and actual
  fitted PLSR/PCR component counts, per-outer-fold actual counts and Stepwise intercept-only
  status. If no repeat has finite external R2,
  external-best identity is blank/None, metrics and GT are Undefined, and status is
  undefined_no_finite_external_r2 rather than arbitrarily naming repeat zero. Representative
  and external-best GT undefined reasons remain separate. The misleading full_nested result
  alias was removed; legacy UI snapshots using that key remain readable, while the result and
  Run Manifest use extended_tree_grid. RAP_MODEL_7 deployment compatibility is unchanged.
- SHAP explained/background samples are seeded actual training rows, not first-N or
  synthetic k-means backgrounds. Excel exports seeds, local indices and original
  zero-based source-row IDs, plus row-level SHAP values where dimensions permit.
- Models with undefined RMSEP are placed last and labelled Unranked.
- Grouped designs are preflighted before fitting. Original labels and grouping-column
  names contribute to dataset hashes. Group_Membership identifies every model,
  representative repeat/seed, split hash, source row, role and original group.
- Grouped external intervals resample whole clusters. Grouped Wilcoxon comparisons use
  paired group-mean absolute errors and require more than five validation groups.
- Y-scrambling exposes Auto, Within groups, Whole groups, and Unrestricted designs and
  records the applied exchangeability assumptions. The default is 199 requested permutations.
  Because the corrected Monte Carlo resolution is 1/(n_valid+1), the GUI warns and requests
  confirmation when the valid-count design cannot reach alpha=0.05; reports retain the warning.
  Failed permutations remain excluded and explicitly accounted for.
- Tree tuning uses row/group-disjoint training-only holdouts for n>=10. Below 10
  rows, tuning is disabled and fixed defaults are used without resubstitution.
  Candidate/valid/failure counts, scores, reasons and holdout hashes are exported.
- Kennard-Stone uses unit-invariant StandardScaler coordinates. Linear equation text
  retains every finite nonzero raw coefficient. Constant-target plots label fits
  unavailable instead of inventing a zero line. Nonlinear/tree impurity importance
  is not exported as a raw-unit equation coefficient.
- Saved models include application/source provenance, representative repeat/split,
  actual folds, complete repeat references, tuning/diagnostic status, adjusted-R2
  provenance, inference status, averaged quality, application tolerances and independence checks.
  Training-only raw-feature min/max metadata defines the saved calibration domain. Prediction
  rows report range status and outside-range features; metadata counts affected rows/cells.
  These flags diagnose extrapolation but neither prove nor disprove predictive validity. Legacy
  models without domain metadata report domain_metadata_unavailable rather than a false pass.
  Prediction workbooks include
  Predictions, Skipped_Rows and Prediction_Metadata: original zero-based physical row
  positions, skip reasons/missing predictors, model/run/data/input hashes and
  saved/current environment versions are retained. Duplicate input columns and duplicate
  required saved-model feature names are rejected explicitly as ambiguous. Model/input
  hashing and file reading are guarded by the GUI exception path. Prediction workbooks always
  have a lossless overflow JSON companion. Deployment is separated into trusted-model
  loading/validation, input alignment, numeric cleaning, closed/legacy reconstruction,
  prediction-table construction and workbook writing; these helpers are exercised through
  the actual GUI save/load/predict test and fresh-process joblib reconstruction.

ATTACHED DATA.XLSX GROUP-DISJOINT HELD-OUT VALIDATION
----------------------------------------------------
The uploaded sheet "analsis all" contained 72 rows, Y, X1-X5, NO and six Genotypes.
NO was treated as an identifier, Genotypes as the grouping variable rather than a
predictor, and Y as the response. Complete-case filtering retained 65 rows and removed
original zero-based rows 11, 12, 39, 42, 45, 47 and 57. Before any fitting,
GroupShuffleSplit with seed 2026 and requested test size 0.30 retained 44 calibration
rows from genotypes 1, 2, 3 and 6 and 21 untouched held-out rows from genotypes 4 and 5.
There is no row or genotype overlap. All 14 models ran in Full mode with Raw X, no feature
selection, requested five outer folds capped to the four available calibration groups,
and three requested inner tuning folds.

GPR ranked first by calibration-only nested Q2 and also had the best exploratory held-out
RMSEP: R2=0.99972655, RMSEP=0.08298505, CCC=0.99986231, RPD=61.96623 and nested-CV
Q2=0.99029921. MLP and kNN ranked next by calibration Q2; SVR and MLP were next by
exploratory held-out RMSEP. Independent metric recalculation, closed-pipeline reconstruction
and raw-equation checks are included. These unusually strong nonlinear results require
confirmation on new experimental data; they are not proof of field validity. The final GPR
choice did not use the holdout ranking, but the same-file two-genotype design remains a
major limitation. Grouped Wilcoxon comparisons are explicitly skipped and two-cluster
bootstrap intervals carry a very-coarse warning.

Reproduce with:

    xvfb-run -a python tools/run_attached_data_validation.py \
      attached_data_validation/DATA.xlsx RegressionAnalyzerPro.py \
      attached_data_validation --n-boot 2000

The validation workbook, full JSON summary, fixed-prediction analysis, all-model
predictions, split memberships, GUI-compatible calibration/held-out CSV files and a
predicted-versus-observed figure are in attached_data_validation/.

DATA(1).XLSX TREATMENT/REPLICATE SENSITIVITY
---------------------------------------------
DATA(1).xlsx is not a new independent experiment. Its 72 NO, Genotypes, Y and X1-X5
entries are exactly identical to DATA.xlsx. Its new information is Treatments
(CON/MS/SS) and Replicates (1-4). The new analysis therefore performs no fitting,
retuning, model selection or new split. It verifies that the archived GPR predictions carry
the calibration-only nested-Q2 selection label, then joins treatment metadata to those frozen
held-out predictions and verifies that the original overall metrics reproduce.

Descriptive held-out RMSEP / maximum absolute residual:
- CON (n=7): 0.1342420062 / 0.3248259523.
- MS  (n=6): 0.0407385309 / 0.0716794890.
- SS  (n=8): 0.0326203729 / 0.0442657259.
CON is driven especially by original zero-based source row 15 (Genotype 4, CON,
Replicate 3): actual Y=3.58 and predicted Y=3.9048259523. Replicate 3 also has the
largest replicate-stratified RMSEP (0.1486796447; n=5), mainly because of that row.
These are small same-file subsets with only Genotypes 4 and 5, not treatment-specific
independent validation; no new subset p-values or bootstrap intervals are warranted.

Reproduce:

    python tools/run_treatment_sensitivity.py \
      attached_data_validation/DATA.xlsx \
      treatment_metadata_analysis/DATA_with_Treatments_Replicates.xlsx \
      attached_data_validation/Best_Model_Heldout_Predictions.csv \
      RegressionAnalyzerPro.py treatment_metadata_analysis

The treatment_metadata_analysis/ directory contains the enriched input, identity audit,
JSON report, all-scope CSV metrics, fixed-prediction CSV, figure and formula-driven
Excel workbook. Workbook recalculation/verification passed with 80 formulas, no formula
errors and no missing cached results; independent checks matched every cached metric.

MODEL COMPATIBILITY AND SECURITY
--------------------------------
New models use RAP_MODEL_7 and closed_pipeline_gen_v5. The format remains RAP_MODEL_7
because this release adds metadata without changing the prediction-pipeline structure.
The loader also accepts RAP_MODEL_5 and RAP_MODEL_6, including supported legacy
Mean-Centering prediction references. Required predictors are checked explicitly.

Security: joblib/pickle loading can execute arbitrary code. Load only model files
from sources you trust.

EXTERNAL FIXED-PREDICTION ANALYSIS
----------------------------------
Row-pair bootstrap example:

    python tools/external_validation_analysis.py external_predictions.csv \
      --actual Actual --pred Predicted --n-boot 2000 --seed 2026 \
      --out external_validation.json

Whole-cluster bootstrap example:

    python tools/external_validation_analysis.py external_predictions.csv \
      --actual Actual --pred Predicted --group Plot --n-boot 2000 --seed 2026 \
      --out external_validation_grouped.json

The tool supports CSV/XLSX input, numeric cleaning, nonfinite-row removal,
R2/RMSEP/MAE/bias/CCC/RPD, row-pair or whole-cluster bootstrap intervals, input hashing,
removed original zero-based row positions, group metadata, exclusions, and JSON null
for undefined values. Fixed-prediction point metrics, bootstrap replicates/summaries and
cluster-interval reliability share the application's canonical implementation; numerical
parity tests cover both the external-analysis and treatment-sensitivity tools.

STATISTICAL REFERENCES
----------------------
- Chicco, Warrens and Jurman (2021), PeerJ Computer Science 7:e623.
  DOI: 10.7717/peerj-cs.623 (R2 baseline interpretation and metric limitations).
- Chirico and Gramatica (2012), Journal of Chemical Information and Modeling 52(8):2044-2058.
  DOI: 10.1021/ci300084j (QSAR external-predictivity/CCC screening context).
- Golbraikh and Tropsha (2002), Journal of Molecular Graphics and Modelling 20(4):269-276.
  DOI: 10.1016/S1093-3263(01)00123-1 (GT validation criteria).
- Tropsha, Gramatica and Gombar (2003), QSAR & Combinatorial Science 22(1):69-77.
  DOI: 10.1002/qsar.200390007 (QSAR validation conventions).
- Wadoux and Minasny (2024), Ecological Informatics 83:102820.
  DOI: 10.1016/j.ecoinf.2024.102820 (CCC limitations and threshold warnings).

IMPORTANT SCIENTIFIC LIMITS
---------------------------
- Native Windows and macOS execution was not tested.
- Independent biological or field validation was not performed. The attached DATA.xlsx
  analysis is a same-file genotype-disjoint holdout, not a new independent experiment.
  DATA(1).xlsx adds treatment/replicate labels but repeats exactly the same observations,
  so its sensitivity analysis does not change this limitation. Software tests and these
  holdout analyses do not establish predictive validity for a new site, season, genotype
  collection, or measurement protocol.
- Grouped validation prevents direct group overlap but does not by itself model
  spatial correlation, phylogenetic dependence, or random effects.
- The all-model holdout comparison is exploratory. Final model choice uses calibration-only
  nested Q2; Final_Evaluation_Protocol requires freezing that specification before evaluation
  on new untouched data. A same-file holdout does not become independent confirmation after
  the representative-selection correction.
- Row-pair and whole-cluster intervals resample fixed prespecified-representative predictions
  only. They exclude model-fitting, feature-selection, tuning and family-choice uncertainty.
- Exact-row/group-overlap checks cannot prove experimental independence or eliminate all
  spatial, phylogenetic, treatment or measurement dependence.
- Grouped Wilcoxon tests remain exploratory after model selection.
- Within-group permutation tests within-group association under within-group
  exchangeability; it is not a universal between-group null. Whole-group permutation
  additionally requires equal group sizes and exchangeable clusters.
- Undefined statistics remain Undefined/NaN; they are never replaced with zero.
- Grouped Kennard-Stone splitting is not implemented. Use Random Split with an active
  group column for group-disjoint train/test splitting.

See the PDF manual for model equations, validation boundaries, diagnostic definitions,
deployment instructions, result interpretation, and the publication checklist.
