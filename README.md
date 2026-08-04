# DeerghaPraaNa-TheBreathingHeart
DeerghaPraaNa: Investigating the Effects of Deep Coherent Breathing on HRV, Respiratory–Cardiac Coupling, and Perceived Affective State Compared to an Active Control Condition

## Workflow

The notebooks are organised by function. The recommended workflow is:

1. [`experiment_protocol.ipynb`](notebooks/experiment_protocol.ipynb)  
   Documents the experimental protocol and task implementation.

2. [`physiological_preprocessing.ipynb`](notebooks/physiological_preprocessing.ipynb)  
   Preprocesses ECG and respiration recordings and generates physiological
   summary measures.

3. [`signal_quality_control.ipynb`](notebooks/signal_quality_control.ipynb)  
   Performs signal-quality inspection and applies the documented physiological
   exclusions.

4. [`behavioral_metadata_preparation.ipynb`](notebooks/behavioral_metadata_preparation.ipynb)  
   Optionally rebuilds analysis-ready questionnaire scores and participant
   metadata from authorised raw exports.

The manuscript analyses use the anonymised, analysis-ready files directly.
The behavioural preparation notebook is therefore not required unless those
processed files are being reconstructed from the source questionnaire exports.

## Reproduce the R analysis

The complete R analysis workflow is documented in:

```text
docs/r_analysis_pipeline.md
```

Run the safe, no-sampling validation first:

```bash
Rscript --vanilla analysis/validate_pipeline.R
```

To reproduce the complete manuscript analysis, including all prior-sensitivity
models, ROPE analyses, Bayesian FDR correction, tables, and figures:

```bash
Rscript --vanilla analysis/run_all.R
```

The complete workflow evaluates 1,455 prior-specific Bayesian fits and may
require many hours. Completed model files are reused when overwrite settings
remain disabled.
