# Input and output contract

This engine consumes analysis-ready abundance values. It does not read cohort-specific releases, transform abundance values, standardize within visits, impute missing observations, adjust batches, or infer covariates from column names. The same specification should run in discovery and replication.

## Input tables

`pheno` is a data frame with one row per sample:

| Column | Contract |
| --- | --- |
| `SAMPLE_ID` | Nonmissing, nonempty, unique character sample identifier. |
| `SUBJECT_ID` | Nonmissing, nonempty character participant identifier. |
| `TIME_YEARS` | Finite numeric elapsed years from the defined proteomic baseline; nonnegative. Each input participant has a baseline observation at zero. |
| `BASELINE_AGE` | Finite numeric age from 0 to 120 years at that baseline; constant within participant. |
| `FEMALE` | Numeric 0/1 or factor labels `"0"`/`"1"`; observed values constant within participant. Missing values follow covariate exclusions. Internally a factor with reference `"0"`. |
| Declared covariates | Named and typed in the specification. Missing covariate values are handled by the documented exclusion policy. |

Each participant–time pair must be unique. The time origin and baseline age are fixed before analyte-specific filtering: losing a baseline abundance must not reset time or age.

`omics` is a data frame with one row per analyte. The first column is `ANALYTE_NAME`, containing nonmissing, nonempty, unique character stable assay identifiers. Every remaining column is a numeric abundance vector named exactly as one `pheno$SAMPLE_ID`. Both tables must contain exactly the same sample set; input order may differ. Alignment uses names, never column position or a silent intersection. Preserve sample names when reading tables, for example with `check.names = FALSE`.

Keep assay identifiers and explicit protein/platform mappings upstream. Identical gene labels do not establish identical assay targets or comparable abundance scales across cohorts.

## Specification

Construct the versioned specification with:

```r
pwas_time_spec(
  age_center,
  covariates = list(),
  random_effects = "intercept_slope",
  min_subjects = 20L,
  confidence_level = 0.95,
  model = "simple"
)
```

`model` is either `"simple"` (the default) or `"age_interactions"`. Their fixed-effects formulas are:

```r
# simple
RESPONSE ~ AGE_C * FEMALE +
  (TIME_YEARS + I(TIME_YEARS^2)) * FEMALE + additional_covariates

# age_interactions
RESPONSE ~ AGE_C * FEMALE * (TIME_YEARS + I(TIME_YEARS^2)) +
  additional_covariates
```

`AGE_C = BASELINE_AGE - age_center`. Use a shared, prespecified age center rather than a cohort mean. The CARDIA runner uses 40, so `TIME_YEARS` directly estimates men's initial slope at baseline age 40. `FEMALE = 0` is men and `1` is women. Additional covariates enter as main effects; arbitrary caller-supplied formulas are not supported.

Both models adjust baseline protein levels for age separately by sex and allow quadratic follow-up trajectories to differ by sex. The simple model assumes the time and time-squared coefficients do not vary with baseline age within sex. The expanded model adds `TIME_YEARS:AGE_C`, `I(TIME_YEARS^2):AGE_C`, and their interactions with `FEMALE`. No baseline-age squared terms are included. All lower-order terms are retained without requiring significant p-values.

Each covariate is a named list with `type` (`"numeric"`, `"factor"`, or `"logical"`) and `timing` (`"baseline"` or `"time_varying"`). Factors also declare `levels` and `reference`. For example:

```r
covariates = list(
  SITE = list(type = "factor", timing = "baseline",
              levels = c("A", "B", "C"), reference = "A"),
  BASELINE_BMI = list(type = "numeric", timing = "baseline")
)
```

Baseline covariates must be consistent within participants. Logical covariates must be logical vectors and are modeled with explicit `FALSE = 0` and `TRUE = 1` coding. Factor covariates accept factors or character vectors containing the declared labels and use treatment coding with the declared reference. Time-varying adjustment changes the scientific interpretation: estimated time effects then condition on those variables. Covariate selection and timing require substantive justification.

The default random structure is `(1 + TIME_YEARS | SUBJECT_ID)`, with correlated participant intercepts and linear slopes. `random_effects = "intercept"` prespecifies `(1 | SUBJECT_ID)`. The engine does not switch structures after a failed or singular fit. Quadratic time is a fixed effect only. These pooled models estimate sex-specific mean trajectories while sharing residual and random-effect variance assumptions and additional covariate effects.

The default minimum of 20 retained participants is a draft operational threshold, not a power calculation or a guarantee of reliable estimation.

Covariate names cannot be formula operators, reserved fields, or start with `SEX_`, which is reserved for sex-effect output columns. Factor coding must produce unique coefficient names: for example, a factor `SITE` with level `B` cannot coexist with a numeric covariate named `SITEB`. Only declared modeling columns enter the fits.

### Preprocessing declaration

`preprocessing` is a named list of nonempty strings with these required fields:

```r
list(
  abundance_scale = "...",
  normalization = "...",
  batch_handling = "...",
  missing_values = "..."
)
```

Describe what was actually done before calling the engine. Processing must preserve the longitudinal changes being tested; a declaration does not establish measurement comparability. In particular, visit-specific normalization can remove population shifts, and batch perfectly confounded with visit cannot be separated using these measurements alone.

## Missingness and model eligibility

For each analyte, the engine excludes observations with missing abundance or required covariate values, then excludes participants with fewer than two retained observations. It reports aggregate exclusions and retained participant/sample counts. It does not impute observations or reset participant baselines after exclusions.

Models are screened for constant response, insufficient participants, and fixed-effect rank deficiency. Fits are assessed for convergence and singular random-effects structure. Failed models remain in the outputs with explicit status; they do not disappear from the analyte inventory. Numeric infinities are invalid inputs, not ordinary missing observations.

This available-observation policy does not resolve informative dropout, survivor selection, or missing-not-at-random abundances. Interpretation applies to participants contributing eligible repeated measurements under the modeled assumptions.

The random-intercept-and-slope specification also requires more retained observations than its two random effects per participant. If every retained participant has only two observations, that structure is flagged as unsupported; it is not replaced automatically.

Quadratic follow-up trajectories require adequate variation in retained times; two common visit times cannot distinguish time from time squared. Estimating age modification of trajectories also requires baseline-age variation within sex. The fixed-effect rank check detects exact aliasing; passing it does not alone establish adequate precision or support across the age range. Both models use the same retained observations per protein, but identifiability or convergence may differ.

## Inference

Each eligible protein gets one maximum-likelihood mixed-model fit per requested model. The engine reports fixed-effect and sex-specific estimates, standard errors, Satterthwaite degrees of freedom, confidence intervals, and p-values. Sex-specific tests are computed with `lmerTest::contest1D` while the fit is in memory. No likelihood-ratio model comparisons or significance gates are applied.

The `sex_effects` table contains these effects for `SEX = "men"` and `"women"`:

| `EFFECT` | Interpretation |
| --- | --- |
| `time` | Initial follow-up slope at the chosen baseline-age center. |
| `time_squared` | Quadratic follow-up coefficient at the chosen baseline-age center; half the acceleration. |
| `age_time` | Change in the initial slope per additional year of baseline age; expanded model only. |
| `age_time_squared` | Change in the quadratic coefficient per additional year of baseline age; expanded model only. |
| `age` | Difference in fitted protein level per additional year of baseline age at `TIME_YEARS = 0` in both models. |

For men, these are the corresponding reference-sex coefficients. For women, each is the reference-sex coefficient plus its `FEMALE1` interaction, with the covariance between estimates included in its SE. For `age`, men use `AGE_C` and women use `AGE_C + AGE_C:FEMALE1`. The interaction alone tests the sex difference. Women's `age_time_squared` combines `I(TIME_YEARS^2):AGE_C` and `I(TIME_YEARS^2):AGE_C:FEMALE1`.

For a given sex and centered baseline age `a`, write the mean trajectory as `C(a) + L(a) * t + Q(a) * t^2`, holding adjustment covariates fixed. In the expanded model, `L(a) = time + a * age_time` and `Q(a) = time_squared + a * age_time_squared`, using that sex's effects. Acceleration is `2 * Q(a)` and is constant over follow-up for that trajectory. A quadratic has no isolated inflection point or time of maximal acceleration; `-L(a)/(2 * Q(a))` is a possible peak/trough, subject to observed support. This pipeline does not estimate turning points or produce trajectory plots.

BH correction runs across valid proteins separately for each coefficient term and, independently, each sex/effect combination within each model. It does not provide joint FDR control across both models, all effects, or both sexes. Read estimates and uncertainty together: coefficients have different units, p-values do not measure effect importance, and individual term tests are not omnibus tests of age-dependent trajectories.

Converged singular fits retain computed confidence intervals and p-values, including BH adjustment, with `STATUS = "singular"` and `FULL_SINGULAR = TRUE`. `INFERENCE_OK` indicates that coefficient inference was computed successfully; it does not clear the singularity flag. The engine does not refit these proteins with a different random-effects structure.

Other failed fits remain in the results with explicit status. Available estimates, standard errors, and covariance may be retained while confidence intervals and p-values are withheld. A failed sex-specific contrast has its own row status and does not invalidate successfully computed coefficient inference. Use `INFERENCE_OK`, `STATUS`, and `FULL_SINGULAR` when interpreting results; missing inference is not evidence of no association.

## Result object and files

`run_pwas_time(pheno, omics, spec, preprocessing, n_cores = 1L, verbose = TRUE, output_dir = NULL, checkpoint_every = 50L)` returns one result object for `spec$model`. Supplying `output_dir` also enables incremental saving and automatic resume.

`run_pwas_time_models()` accepts the same arguments and runs `simple`, then `age_interactions`, overriding only the specification's model choice. It returns a named list containing the two result objects. With `output_dir` supplied, each model saves and resumes its own checkpoint in a matching subdirectory. Both receive the same input tables, adjustment covariates, age center, and random-effects structure.

Each result object contains:

| Component | Contents |
| --- | --- |
| `coefficients` | One row per protein and fixed-effect term: `ANALYTE_NAME`, `TERM`, `ESTIMATE`, `SE`, `DF`, `CI_LOW`, `CI_HIGH`, `P_VALUE`, `BH_P_VALUE`, `INFERENCE_OK`, `STATUS`. |
| `sex_effects` | One row per protein, `SEX`, and `EFFECT`, with the same estimate/inference/status fields as `coefficients`. Six rows per protein in the simple model and ten in the expanded model. |
| `covariance` | A named list of fixed-effect coefficient covariance matrices, one per protein when available. |
| `model_qc` | One row per protein: retained sample/participant counts, age/time ranges, baseline-age quartiles/mean/SD, rank, convergence, singularity, residual SD, warnings/errors, status, and worker PID. |
| `visit_coverage` | Retained visit-count distributions per protein. |
| `age_distribution` | Five-year baseline-age-band counts for each protein's retained participants. |
| `exclusions` | Sequential, nonoverlapping sample exclusion counts per protein and reason. |
| `multiplicity` | Requested, valid, and withheld p-value counts per coefficient term or sex/effect family. |
| `metadata` | Model specification, preprocessing, input QC, execution settings, source/package versions, checksums, and session information. |

`TERM` holds the exact model coefficient name, such as `TIME_YEARS`, `I(TIME_YEARS^2)`, `TIME_YEARS:AGE_C`, `I(TIME_YEARS^2):AGE_C`, or `FEMALE1`. `ANALYTE_NAME` identifies the protein wherever a protein key applies.

### Baseline-age summaries

Age summaries use one baseline age per unique participant, regardless of visit count. They keep the original `BASELINE_AGE` when an analyte is missing at the baseline visit. Input and retained populations are separate:

- `metadata$input_qc$baseline_age_summary` describes all validated input participants before analyte-specific exclusions. It is a named list with `n_subjects`, `min`, `q1`, `median`, `q3`, `max`, `mean`, and `sd`.
- `metadata$input_qc$baseline_age_distribution` holds input-participant counts in `AGE_LOWER`, `AGE_UPPER`, and `N_SUBJECTS` columns.
- `model_qc` adds `BASELINE_AGE_Q1`, `BASELINE_AGE_MEDIAN`, `BASELINE_AGE_Q3`, `BASELINE_AGE_MEAN`, and `BASELINE_AGE_SD` for each analyte's retained participants, alongside existing `N_SUBJECTS` and age minimum/maximum fields.
- `age_distribution` contains `ANALYTE_NAME`, `AGE_LOWER`, `AGE_UPPER`, and `N_SUBJECTS` for those same retained participants after missing-abundance, missing-covariate and repeated-visit exclusions. These are sample summaries even if the resulting model cannot be fitted.

Quartiles use R's type-7 quantiles. Age bands are left-closed, right-open five-year intervals, starting at 0: `[0,5)`, `[5,10)`, ..., `[120,125)`. Only nonzero bands are stored; an omitted band has zero participants. For an analyte with no retained participants, summary statistics are `NA`, `N_SUBJECTS` is zero, and no distribution rows are stored. SD is `NA` with fewer than two participants. These aggregate summaries are saved in the RDS.

### Coefficient covariance

For one protein, the saved matrix is `Cov(beta_hat)`: its row and column names identify the fixed-effect coefficients. Diagonal entries are squared standard errors; off-diagonal entries describe covariance between coefficient estimates. This is neither covariance between proteins nor the random-intercept/slope variance matrix.

For a future combination with weights `L`, the coefficients give `sum(L * beta_hat)` and the covariance gives `SE = sqrt(t(L) %*% V %*% L)`. Exact Satterthwaite degrees of freedom for an additional combination require fitted-model information that is not saved. The predefined sex-specific effects and their inference are computed during fitting and saved in `sex_effects`; arbitrary later change contrasts are not computed by this version.

### Saved files

`write_pwas_time(result, output_dir)` writes exactly two result files:

| File | Contents |
| --- | --- |
| `result.rds` | The complete result object described above. |
| `results.csv` | One row per protein, with fit status, counts, all fixed-effect coefficients, and sex-specific effect summaries. |

The CSV starts with `ANALYTE_NAME`, `STATUS`, `N_OBS`, `N_SUBJECTS`, `FULL_CONVERGED`, and `FULL_SINGULAR`. It then has `<TERM>__<FIELD>` columns for `ESTIMATE`, `SE`, `DF`, `CI_LOW`, `CI_HIGH`, `P_VALUE`, `BH_P_VALUE`, and `INFERENCE_OK`. For example, `TIME_YEARS__ESTIMATE` is men's initial slope at the chosen baseline-age center.

Sex-specific columns use `SEX_<sex>__<effect>__<FIELD>` with the same fields plus `STATUS`. For example, `SEX_women__age_time_squared__BH_P_VALUE` is the adjusted p-value for women's baseline-age modification of the quadratic coefficient. Read with `check.names = FALSE` in R to preserve these names. Failed proteins remain in the CSV; missing inference is represented by empty cells and explicit flags.

The RDS retains detailed QC and provenance without exporting extra files or storing another copy of the wide CSV table. It contains no input tables, sample/participant identifiers, individual random effects, or fitted-model objects. Declared covariate labels and preprocessing descriptions remain in metadata and must not contain participant identifiers.

`summarize_pwas_time(result)` returns an aggregate console summary, including checkpoint progress when enabled. Its exclusion totals sum across proteins, not unique participants or samples. In a partial checkpoint, model status, exclusions, and multiplicity counts describe completed proteins; input QC describes the entire requested input. It does not write a separate summary file.

The standalone writer accepts a new or empty directory and refuses a nonempty directory. The generic CLI and CARDIA runner use checkpoint mode. The synthetic runner requires a fresh parent directory, runs both models, and additionally saves its generated `synthetic_pheno.rds`, `synthetic_omics.rds`, and `synthetic_truth.csv` in the parent directory for example reuse.

With `output_dir` supplied to `run_pwas_time`, results are saved every `checkpoint_every` proteins and after the final batch. The CARDIA runner enables this by default. Only the parent process writes, replacing each file through a temporary file in the output folder and committing `result.rds` last. This RDS is the authoritative checkpoint; rerunning the same analysis resumes after its completed proteins, including flagged/failed fits. An interruption may require refitting the current unsaved batch. Do not run two processes against the same output folder.

Resume requires an identical hash of the validated inputs, model specification, preprocessing declarations, engine source hashes, and model-package versions. Changing worker count or checkpoint interval is allowed. Old exports without checkpoint metadata and mismatched runs are refused. Data preparation and hashing run again on restart; no extra copy of the inputs is saved. `metadata$checkpoint` records `n_completed`, `n_total`, `complete`, and the signature. A completed checkpoint is returned without fitting again.

Partial files contain completed proteins and available raw p-values/CIs. `BH_P_VALUE` stays missing in both coefficient and sex-effect tables until all requested proteins have finished within that model; final BH correction includes every valid p-value in its respective family. There are no extra checkpoint files beyond each model's `result.rds` and `results.csv`. When checkpointing is enabled, the runner already saves the outputs, so do not call the standalone writer afterward.

Checkpoint messages include completed counts, percentage, elapsed time and an approximate ETA. Elapsed time accumulates active engine time across resumed invocations and excludes the time a run was stopped. The ETA uses completed batches in the current invocation, including batch collection and checkpoint writes, but excluding validation/setup. It can change as fit times or machine load vary. Upstream CSV loading and phenotype/omics preparation are outside the engine timer. Age summaries for completed analytes are retained across checkpoints; input summaries describe the full requested input.

`n_cores` is explicit and defaults to one. Parallel execution uses Unix fork workers. With `output_dir = NULL`, results are collected in memory and returned after fitting, as before.

Version 0.2.0 removes the earlier draft's likelihood-ratio tests, contrast configuration, and individual table exports. Version 0.2.1 retains inference for converged singular fits and flags them. Recreate configurations with the current `pwas_time_spec()` interface and rerun fits to obtain previously withheld inference; existing output directories are not modified.

Pipeline version 0.3.0 added checkpoint/resume. Version 0.4.0 used model specification 0.3.0, with linear time interacting with quadratic baseline age, and added age summaries and progress timing. Pipeline version 0.5.0 introduced model specification 0.4.0 with quadratic time, linear baseline age, sex interactions, the two model choices and sex-specific inference.

Version 0.6.0 keeps model specification 0.4.0 and adds `EFFECT = "age"` to each sex in both models. The CSV adds `SEX_men__age__*` and `SEX_women__age__*`. Each is a separate BH family. Use a fresh output directory for the rerun. The previous checkpoints lack the fitted-model information needed for the women's baseline-age Satterthwaite test.

## Command-line runner

```sh
Rscript scripts/run_pwas.R PHENO.rds OMICS.rds CONFIG.R OUTPUT_DIR N_CORES [MODEL]
```

`MODEL` defaults to `both`, which writes `OUTPUT_DIR/simple/` and `OUTPUT_DIR/age_interactions/`. It may instead be `simple` or `age_interactions`, which selects that model and writes directly to `OUTPUT_DIR`. This argument determines the model choice independently of the configuration's `spec$model`. Matching checkpoints resume automatically.

The configuration is executable R code loaded into a separate environment. It must define `spec` and `preprocessing`; `pwas_time_spec` is made available there. Use a trusted configuration. The CLI adds the two input-file MD5 checksums as `metadata$input_md5` and the configuration-file checksum as `metadata$config_md5`, without recording their filenames. The engine records the specification hash, source hashes, available git state, package versions, and session information. Retain this metadata with each output directory and retain the corresponding git commit in your execution records.

`specs/synthetic.R` demonstrates a configuration. Its values describe synthetic data and must be replaced with a reviewed cohort specification and accurate preprocessing declaration before a cohort run. Keep private configurations and cohort artifacts outside the repository, or in ignored private directories, and inspect the git diff before sharing code.
