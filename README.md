# PWAS of the passage of time

A small R pipeline for testing longitudinal protein abundance trajectories. CARDIA and MESA use the same analysis engine and versioned model specification; cohort preparation runs separately in the secure computing environment.

The paired runner fits two mixed models per protein on the same observations:

```r
# simple
protein ~ AGE_C * FEMALE +
  (TIME_YEARS + I(TIME_YEARS^2)) * FEMALE +
  additional_covariates + (1 + TIME_YEARS | SUBJECT_ID)

# age_interactions
protein ~ AGE_C * FEMALE * (TIME_YEARS + I(TIME_YEARS^2)) +
  additional_covariates +
  (1 + TIME_YEARS | SUBJECT_ID)
```

`AGE_C` is baseline age minus a prespecified constant. `FEMALE = 0` denotes men and `1` denotes women. Both models adjust baseline levels for age separately by sex and allow sex-specific quadratic follow-up trajectories. The expanded model adds four terms allowing baseline age to modify the time and time-squared coefficients separately by sex. Neither model includes baseline age squared or uses significance gates. Pipeline version 0.6.0 uses model specification 0.4.0.

## Run the synthetic example

Install the R packages `lme4` and `lmerTest` in your chosen environment, then run:

```sh
Rscript examples/run_synthetic.R
```

This generates six synthetic proteins measured at four visits, fits both models, and writes results and synthetic inputs under the ignored `outputs/synthetic_two_models/` directory. Results are separated into `simple/` and `age_interactions/` subdirectories. Existing output directories are refused by this example. Supply a new directory and explicit core count if needed:

```sh
Rscript examples/run_synthetic.R outputs/synthetic-review-2 2
```

The example's age center of 50 and its covariate choices are illustrative. Scientific defaults remain subject to review before cohort analysis.

## Use the R interface

```r
source("R/pwas_time.R")

spec <- pwas_time_spec(
  age_center = 50,
  covariates = list(
    SITE = list(type = "factor", timing = "baseline",
                levels = c("A", "B", "C"), reference = "A")
  )
)

preprocessing <- list(
  abundance_scale = "Describe the supplied abundance scale",
  normalization = "Describe upstream normalization",
  batch_handling = "Describe upstream batch handling",
  missing_values = "Describe upstream missing-value handling"
)

results <- run_pwas_time_models(
  pheno, omics, spec, preprocessing, n_cores = 1L,
  output_dir = "outputs/cohort-run"
)
lapply(results, summarize_pwas_time)
```

The paired runner returns a named list with `simple` and `age_interactions` results and saves separate checkpoints in those subdirectories. For one model, set `model = "simple"` or `model = "age_interactions"` in `pwas_time_spec()` and use `run_pwas_time()` with the same arguments.

## Command-line runner

Prepare `pheno` and `omics` as RDS data frames and a private R configuration defining `spec` and `preprocessing`. Run:

```sh
Rscript scripts/run_pwas.R PHENO.rds OMICS.rds CONFIG.R OUTPUT_DIR N_CORES [MODEL]
```

`MODEL` defaults to `both`; it also accepts `simple` or `age_interactions`. The CLI saves checkpoints and resumes matching runs. The command resolves repository code independently of the working directory. Input and output arguments are resolved from the working directory. See `INPUTS_OUTPUTS.md` for the input contract, sex-specific inference, missingness rules, and output interpretation.

Only code, documentation, and synthetic examples belong in this repository. Cohort inputs and results remain on HPC. The ignore rules are a convenience; inspect changes before staging files.

## CARDIA analysis-table runner

`scripts/run_cardia.R` reads the final CARDIA analysis CSV, prepares `pheno`/`omics`, and calls the shared engine. It also requires `dplyr`, `readr`, and `tidyr`. Run from the analysis working directory where `../aging-pwas` is the clone:

```sh
Rscript ../aging-pwas/scripts/run_cardia.R
```

It defaults to all proteins (`n_proteins <- NULL`), two workers, and checkpointing every 50 proteins (also at the end of a shorter run). It runs both models under `../Results/PWAS_Time_quadratic_sex_full_v0.6.0/`. It uses each participant's first `VISIT_AGE_CALC` as baseline, `FEMALE = SEX - 1`, categorical race with reference code 5, and age center 40. `TIME_YEARS` therefore directly estimates men's initial slope at baseline age 40. Sex-specific estimates and Satterthwaite tests are also reported for women. The engine validates the prepared inputs. Each model writes `result.rds` and `results.csv`. The script can also be sourced in R from the same working directory.

The runner explicitly defines `simple_spec` with `model = "simple"` and `age_spec` with `model = "age_interactions"`, then makes two separate `run_pwas_time()` calls. These return `simple_results` and `age_results` and write to the `simple/` and `age_interactions/` subdirectories, respectively.

Version 0.6.0 adds baseline-age tests for each sex to both models. The formulas are unchanged. Update the engine and runner together. If using a local copy of the runner, point it at a fresh output directory for the first run. Checkpoints from 0.5.0 lack the new tests.

Repeat samples at the same participant-time are averaged per protein on the supplied NPX scale, retaining the first sample ID. Their baseline age, sex, and race must agree. Means use available values; proteins missing in all repeats remain `NA`.

### Checkpoints and tmux

The CARDIA runner fits `simple` and then `age_interactions`, updating each model's `result.rds` and `results.csv` after each completed batch. Rerun the same script with the same output folder to resume: preparation runs again, but saved proteins and completed models are not refitted. Each checkpoint must match the prepared inputs, model, preprocessing, engine code, and model-package versions. Core count and checkpoint interval may change. Completed fits include proteins flagged as singular or failed. Use one running process per output folder.

Each file is replaced through a temporary file; `result.rds` is the authoritative checkpoint. An interruption can lose the current unsaved batch, at most 50 proteins with the default setting. Partial CSVs contain completed proteins with raw p-values/CIs; BH values remain blank until all proteins finish within that model. Checkpoint messages show completed counts, elapsed time and an approximate ETA for the current model based on batches completed in the current invocation. The ETA can change as protein fit times or machine load vary; upstream CSV loading and reshaping are outside the engine timer. Earlier outputs without checkpoint metadata require a new folder.

```text
[PWAS_Time] Saved 200/1000 analytes (20.0%); elapsed 2m 00s; ETA ~8m 00s.
```

From your analysis working directory, make a local run script:

```sh
cp ../aging-pwas/scripts/run_cardia.R run_cardia_full.R
```

Check the input path, set your allocated `n_cores`, and check that `output_dir` is fresh or contains a matching checkpoint. Keep `n_proteins <- NULL` for all proteins and `age_center = 40` for this CARDIA run. A small smoke run can set `n_proteins <- 20L` and use a separate output directory. Then start a persistent terminal and run the script inside it:

```sh
tmux new -s pwas
Rscript run_cardia_full.R
```

Detach with **Ctrl-b**, then **d**. Reconnect using `tmux attach -t pwas`. To stop the R process, attach and press **Ctrl-c**; restart with the same `Rscript` command to resume from the last checkpoint. tmux keeps the terminal session running through an SSH disconnect; checkpointing handles an interrupted R process or machine restart.

For a console log as well, replace the `Rscript` line with `Rscript run_cardia_full.R >> ../Results/PWAS_Time_quadratic_sex_full_v0.6.0.log 2>&1` and monitor it from another terminal with `tail -f ../Results/PWAS_Time_quadratic_sex_full_v0.6.0.log`.

## Outputs

Each model writes two result files in its own subdirectory:

- `result.rds`: coefficients, sex-specific effects, coefficient covariance matrices, QC, baseline-age summaries and five-year age-band counts, and run metadata.
- `results.csv`: one row per protein with fixed-effect and sex-specific estimates, SEs, confidence intervals, p-values/BH corrections, counts, and fit status.

Both models report `time`, `time_squared` and `age` for each sex. The expanded model also reports `age_time` and `age_time_squared`. At follow-up year zero, the baseline-age association is `AGE_C` for men and `AGE_C + AGE_C:FEMALE1` for women. In the RDS, select `subset(result$sex_effects, EFFECT == "age")`. In the CSV, the women's adjusted p-value is `SEX_women__age__BH_P_VALUE`.

Women's effects combine the reference-sex coefficient and its sex interaction, with covariance-aware SEs and Satterthwaite inference. BH correction runs separately for each coefficient and each sex/effect within each model. No likelihood-ratio comparisons, significance gates, power study, or trajectory plots are produced. See `INPUTS_OUTPUTS.md` for the exact schema and interpretation.

Age summaries count each participant once. Input summaries describe all input participants; per-protein summaries describe participants retained after abundance, covariate and repeated-visit exclusions. They preserve the original baseline age even when that protein's baseline measurement is missing. The RDS contains aggregate summaries, not participant records.

## Validate the draft

Install `testthat` in addition to the analysis dependencies, then run:

```sh
Rscript tests/run_tests.R
```

Tests compare both models' estimates, covariance, and sex-specific inference against direct R fits; verify one fit per eligible protein per model, known synthetic trajectories, sample ordering, missingness, failed fits, and serial/parallel agreement; and check age summaries, checkpoint/resume, progress output, exports and output preservation. This is implementation validation, not a power study or proof that either cohort's preprocessing supports longitudinal inference.

Development checks used R 4.3.1, lme4 1.1.35.1, and lmerTest 3.1.3. Every run records its actual package versions and code hashes. No package lockfile is supplied in this draft.
