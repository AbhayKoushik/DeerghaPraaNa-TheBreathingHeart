# R analysis pipeline

## Public reproduction path

1. Place anonymised analysis-ready files in `data/processed/`.
2. Copy `config/exclusions.example.csv` to `config/exclusions.csv`.
3. Restore the R environment.
4. Run `source("analysis/run_all.R")`.

The statistical pipeline reads processed data only. Questionnaire/Pavlovia
preparation remains an optional provenance workflow and is not required here.

## Inputs

- `DeerghaPraaNa_phase_hrv_resp_summmary.csv`
- `DASS_score.csv`
- `metadata_subject_level_processed.csv`
- `metadata_day_long_processed.csv`

## Outputs

Generated results are written below `outputs/`. Large model objects can be
redirected with:

```bash
export DEERGHA_OUTPUT_DIR="/path/to/large/local/output"
```

Final manuscript artifacts are written to `manuscript/figures/` and
`manuscript/tables/`. Exploratory LMEM and variable-analysis scripts are disabled
by default.
