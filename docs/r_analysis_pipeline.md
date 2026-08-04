# R analysis pipeline

This guide describes the public reproduction workflow for the manuscript
analyses. Run all commands from the repository root.

The statistical pipeline uses anonymised, analysis-ready data only.
Questionnaire and Pavlovia preparation are optional provenance workflows and
are not required to reproduce the statistical analyses.

## 1. Prepare the environment

Follow the environment setup instructions in:

```text
docs/environments.md
```

Run the analysis in a clean R process. Do not rely on objects saved in an
existing R workspace.

## 2. Prepare the configuration

Create the local exclusions file:

```bash
cp config/exclusions.example.csv config/exclusions.csv
```

Review the copied file before running the analysis. The local
`config/exclusions.csv` file is intentionally excluded from version control.

## 3. Required processed inputs

Place these anonymised files in `data/processed/`:

```text
DeerghaPraaNa_phase_hrv_resp_summmary.csv
DASS_score.csv
metadata_subject_level_processed.csv
metadata_day_long_processed.csv
```

The expected analytic sample sizes are:

- HRV: 71 participants
- DASS: 76 participants
- HRV-DASS overlap: 69 participants

## 4. Validate the pipeline first

Run the Python repository tests:

```bash
pytest -v
```

Then validate the complete R model configuration:

```bash
Rscript --vanilla analysis/validate_pipeline.R
```

The R validation command checks:

- processed-data loading;
- expected analytic sample sizes;
- the model registry;
- HRV and DASS prior routing;
- all 45 registered model types;
- all 485 model-variable construction paths;
- non-empty model datasets;
- explicit prior assignment.

This validation does not run Bayesian sampling and does not write manuscript
results.

A successful validation ends with:

```text
R pipeline validation passed:
  45 model types
  485 model-variable paths
  no Bayesian sampling performed
```

## 5. Reproduce the complete manuscript analysis

Run:

```bash
Rscript --vanilla analysis/run_all.R
```

On macOS, keep the computer awake during the run with:

```bash
caffeinate -dimsu Rscript --vanilla analysis/run_all.R
```

This is the full publication-reproduction workflow. It performs:

1. Bayesian manuscript and control-model fitting.
2. Prior-sensitivity analyses.
3. ROPE interpretation.
4. Bayesian FDR correction.
5. Manuscript table generation.
6. Manuscript figure generation.
7. Session-information capture.

The complete run evaluates 1,455 prior-specific Bayesian fits:

- HRV models: narrow, medium and wide priors
- DASS models: medium, wide and base priors

This is a computationally intensive workflow and may require many hours,
depending on the computer and Stan configuration.

Completed model files are reused when overwrite settings remain disabled.
An interrupted run can therefore be restarted with the same command.

## 6. Output locations

Generated analysis results are written below:

```text
outputs/
```

Large model objects can be redirected to another local location:

```bash
export DEERGHA_OUTPUT_DIR="/path/to/large/local/output"
```

Set this variable before launching the R process.

Final manuscript artifacts are written to:

```text
manuscript/figures/
manuscript/tables/
```

Session information is written below the configured session-output directory.

## 7. Optional exploratory analyses

The exploratory LMEM and variable-analysis workflows are disabled by default.

Enable them only when explicitly required:

```bash
export DEERGHA_RUN_EXPLORATORY_LMEM=true
export DEERGHA_RUN_VARIABLE_EXPLORATION=true
```

Then run the full pipeline normally.

These exploratory analyses are not required for the confirmatory manuscript
reproduction.
