library(dplyr)
library(readr)
library(tidyr)

source("../aging-pwas/R/pwas_time.R")

# Use NULL for all proteins. Rerun with the same settings/folder to resume.
n_proteins <- NULL
n_cores <- 2L
checkpoint_every <- 50L
age_center <- 40
# Keep the earlier checkpoints without sex-specific AGE_C tests intact.
output_dir <- "../Results/PWAS_Time_quadratic_sex_full_v0.6.0"

proteomics <- read_csv(
  "../CARDIA_Proteomics/WTM_CARDIA_Proteomics_analysis_dataset.csv",
  show_col_types = FALSE
)

# One row per sample; baseline is the person's first available proteomic visit.
pheno <- proteomics %>%
  distinct(SAMPLE_ID, SUBJECT_ID, VISIT_AGE_CALC, SEX, RACE) %>%
  mutate(SUBJECT_ID = as.character(SUBJECT_ID),
         FEMALE = SEX - 1, RACE = as.character(RACE)) %>%
  group_by(SUBJECT_ID) %>%
  mutate(BASELINE_AGE = min(VISIT_AGE_CALC),
         TIME_YEARS = VISIT_AGE_CALC - BASELINE_AGE) %>%
  ungroup() %>%
  select(SAMPLE_ID, SUBJECT_ID, TIME_YEARS, BASELINE_AGE, FEMALE, RACE) %>%
  as.data.frame()

# One row per protein, one column per sample. Preserve missing measurements.
stopifnot(!anyDuplicated(proteomics[c("SAMPLE_ID", "OlinkID")]))
omics <- proteomics %>%
  select(ANALYTE_NAME = OlinkID, SAMPLE_ID, PCNormalizedNPX) %>%
  pivot_wider(names_from = SAMPLE_ID, values_from = PCNormalizedNPX,
              values_fill = NA_real_) %>%
  as.data.frame()

# Average repeat samples at the same participant-time, keeping the first ID.
stopifnot(!anyDuplicated(pheno$SAMPLE_ID))
repeat_visits <- pheno %>%
  group_by(SUBJECT_ID, TIME_YEARS) %>%
  filter(n() > 1) %>%
  group_split()

for (visit in repeat_visits) {
  stopifnot(nrow(unique(visit[c("BASELINE_AGE", "FEMALE", "RACE")])) == 1L)
  ids <- visit$SAMPLE_ID
  averaged <- rowMeans(omics[ids], na.rm = TRUE)
  averaged[is.nan(averaged)] <- NA_real_
  omics[[ids[1]]] <- averaged
  omics[ids[-1]] <- NULL
  pheno <- pheno[!pheno$SAMPLE_ID %in% ids[-1], ]
}

# Select proteins only after establishing every participant's baseline.
if (!is.null(n_proteins)) omics <- head(omics, n_proteins)
rm(proteomics)

# Shared adjustment set for both models.
covariates <- list(
  RACE = list(type = "factor", timing = "baseline",
              levels = c("5", "4"), reference = "5")
)

# Add the upstream normalization/QC details when available.
preprocessing <- list(
  abundance_scale = "Supplied PCNormalizedNPX",
  normalization = "Used as supplied; no additional normalization",
  batch_handling = "No additional batch correction or PlateID adjustment",
  replicate_handling = "Arithmetic mean of PCNormalizedNPX within participant-time and protein",
  missing_values = "Replicate means use available values; all-missing means remain NA; no imputation"
)

# Model 1: sex-specific quadratic time, with age adjusting baseline levels.
simple_spec <- pwas_time_spec(
  age_center = age_center,
  covariates = covariates,
  model = "simple"
)
message("[PWAS_Time] Model: simple")
simple_results <- run_pwas_time(
  pheno, omics, simple_spec, preprocessing,
  n_cores = n_cores,
  output_dir = file.path(output_dir, "simple"),
  checkpoint_every = checkpoint_every
)
print(summarize_pwas_time(simple_results))

# Model 2: additionally let baseline age modify time and time squared by sex.
age_spec <- pwas_time_spec(
  age_center = age_center,
  covariates = covariates,
  model = "age_interactions"
)
message("[PWAS_Time] Model: age_interactions")
age_results <- run_pwas_time(
  pheno, omics, age_spec, preprocessing,
  n_cores = n_cores,
  output_dir = file.path(output_dir, "age_interactions"),
  checkpoint_every = checkpoint_every
)
print(summarize_pwas_time(age_results))
