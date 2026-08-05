# Structural refactor audit

Source: `DeerghaPraaNa_BreathingHeart(2).R` (18,842 lines).

## Confirmed structural problems

- 281 top-level function definitions were detected.
- Repeated function names included data builders, metadata cleaners, p-value
  formatters, and association-summary helpers. Identical duplicates were removed.
- Different LMEM-specific data builders were retained with `_lmem` suffixes so
  they cannot overwrite Bayesian builders.
- `standardize_prepost_label()` appeared twice identically.
- Raw metadata and date parsing appeared again in the later LMEM section. The
  public R pipeline now reads validated processed metadata directly.
- `input_file` was used near the start of the monolith but assigned much later,
  preventing reliable top-to-bottom execution.
- Multiple absolute `/Volumes/...` and `~/Documents/...` paths were embedded.
  They are replaced by project-relative paths and environment-variable overrides.
- `overwrite <- TRUE` was set inside the model loop. The public default is now
  non-destructive; overwriting requires `DEERGHA_OVERWRITE_MODELS=true`.

## Result-affecting corrections requiring verification

1. **DASS control-model metadata sample**: the original exclusion block filtered
   `meta_order` and `meta_day_long` to HRV-valid participants before c2a/c2b DASS
   models were fitted. The refactor maintains separate HRV and DASS metadata
   views, so DASS models use the complete DASS-eligible sample. Refit and compare
   c2a/c2b DASS results.
2. **c2a registry term**: the registry used `conditiondeep:order`, whereas the
   fitted coefficient is `conditiondeep:order_groupDB_first`. The registry is
   corrected so sensitivity and ROPE collectors target the actual interaction.
3. **Model registry completeness**: `delta_hrvbr` had a runner and registry row
   but was omitted from the original `model_types_all`. It is included in the
   refactored complete registry; confirm whether it belongs in the reported model
   family before final release.

## Validation status

This environment does not contain R/CmdStan, so the modular files were checked
structurally but not statistically executed. Before replacing the authoritative
script, run the pipeline locally and compare model data, formulas, priors, fixed
effects, Bayes factors, ROPE summaries, FDR decisions, and final figures against
the validated outputs.
