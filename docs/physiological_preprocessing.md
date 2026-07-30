# Physiological preprocessing

## Public workflow

The public physiological workflow is divided into:

- `notebooks/02_physiological_preprocessing.ipynb`: deterministic batch processing;
- `notebooks/03_signal_quality_control.ipynb`: visual review and manual R-peak correction;
- `src/deerghapraana_breathing_heart/preprocessing.py`: reusable processing functions;
- `src/deerghapraana_breathing_heart/quality_control.py`: interactive QC tools;
- `src/deerghapraana_breathing_heart/saipai.py`: browser adapter and output validation for the external SAI/PAI service.

## Canonical processing chain

1. Read BrainVision recordings.
2. Apply the recorded 0.05–40 Hz filter and 50 Hz notch.
3. Downsample by a factor of ten and save FIF files.
4. Decode phase intervals from BrainVision annotations.
5. Select the better respiration belt channel.
6. Detect and quality-control respiratory cycles.
7. Detect ECG R-peaks with NeuroKit.
8. Apply the authoritative cell-46 R-peak QC implementation.
9. Review and correct R-peaks manually when required.
10. Export valid phasewise R-event files.
11. Process those files through the external SAI/PAI service.
12. Merge SAI/PAI values with corrected R-peaks.
13. Label corrected peaks by respiratory cycle and phase.
14. Compute conventional HRV and respiration-linked HRV.
15. Write `DeerghaPraaNa_phase_hrv_resp_summmary.csv`.

## R-peak QC provenance

The public implementation preserves the code from cell 46 of the original
notebook. The following values were passed in the execution that generated the
final QC files:

```python
{
    "use_impulse_mask": True,
    "impulse_amp_k_mad": 25.0,
    "impulse_diff_k_mad": 25.0,
    "artifact_expand_s": 0.0,
    "impulse_nearby_s": 0.005,
    "impulse_fail": True,
    "impulse_fail_requires_morphology": True,
    "impulse_fail_template_corr_thr": 0.55,
    "impulse_fail_promz_thr": 1.5,
    "low_prom_fail": False,
    "jump_ratio_warn": 1.50,
    "jump_ratio_fail": 2.00,
    "jump_fail_requires_morphology": True,
    "jump_fail_template_corr_thr": 0.55,
    "jump_fail_promz_thr": 1.5,
}
```

The alternative cell-48 implementation is not included. The final manual QC
files do not contain its `artifact_nearby` or `jump_ratio_next` columns.

## Manual QC

Manual correction is not a hidden batch operation. The automatic QC file and
the manual derivative must both be retained. Downstream code prefers the
manual file when it exists.

## External SAI/PAI service

The original analysis used `saipai-hrv.com`. Reproduction therefore requires
the exact corrected phasewise R-event inputs and the downloaded service
outputs. The repository adapter records SHA-256 checksums and validates that
each returned table has three numeric columns and `N - 2` rows.

## Canonical versus exploratory phase windows

The canonical table uses the full recorded phases. The historical
`post_2_mins` branch, which truncated only control `rs3`, is excluded from the
main public pipeline.

## Confirmatory physiology family

The confirmatory family contains 13 outcomes:

`mean_hr`, `rmssd`, `sdnn`, `cvrmssd`, `lf_power`, `hf_power`,
`lf_hf_ratio`, `SAI`, `PAI`, `SAI_PAI`, `RSA_pv_phase_s`,
`HF_resp_power_phase`, and `PLV_resp_phase`.

`mean_ibi` remains available in the intermediate table but is not part of the
confirmatory family.

## Numerical validation

The cleaned downstream preprocessing pipeline was rerun from the finalized
corrected R-peak and SAI/PAI inputs. The regenerated phase-level table contained
1,192 rows and 25 columns and matched the canonical manuscript table at a
numerical tolerance of `1e-12`.

This validates numerical equivalence for conventional HRV, breathing rate,
peak–valley RSA, respiration-centred HF power, respiration–cardiac
phase-locking value, and final phase-level table assembly. Manual R-peak
corrections and SAI/PAI website outputs were treated as finalized provenance
inputs and were not regenerated.
