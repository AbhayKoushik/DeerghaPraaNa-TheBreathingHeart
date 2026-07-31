# Behavioural and metadata preparation

## Scope

`src/deerghapraana_breathing_heart/behavioral.py` reproduces the private
participant-level inputs required by the statistical analysis:

- `DASS_score.csv`;
- `metadata_subject_level_processed.csv`;
- `metadata_day_long_processed.csv`.

The module contains no participant data and uses no hard-coded private paths.

## Privacy boundary

These outputs are **private analysis data**. They may contain participant IDs,
exact experiment dates, demographic characteristics, and repeated observations.
They must not be committed to Git, attached to issues, copied into notebooks, or
uploaded publicly.

Only code, documentation, and synthetic tests belong in the repository. A
separate public-data export and disclosure-risk audit must be developed and
reviewed before any study data are released.

## Canonical behavioural corrections

The preparation preserves the historical source corrections:

1. German-export participant 21 deep-post is reassigned to participant 25.
2. Participant 53 control-post and participant 41 control-pre are changed from
   `pilot` to `main`.
3. Pilot rows are retained only for participant numbers 31–40.
4. Participant 4 deep-pre at `Time_rt = 24.594` is changed to post.
5. Participant 81 deep-pre at `Time_rt = 13.779` is changed to post.
6. Duplicate subject-condition-time rows are removed by retaining the first row.

DASS-21 depression, anxiety, and stress scores are each the sum of their seven
items multiplied by two.

The historical severity-range columns are retained solely to reproduce the
canonical CSV. Confirmatory models use the numeric subscale scores.

## Metadata preparation

The metadata preparation requires:

- `subject`;
- `group`;
- `date_of_experiment`;
- `age`;
- `gender`;
- `height_cm`;
- `weight_kg`;
- `bmi_kgm2`.

It standardises condition labels, derives condition order, assigns Day1 and Day2
from the within-participant experiment dates, and creates subject-level
demographic and order metadata.

## Running privately

Set local paths through environment variables or provide `Path` objects directly
to the functions. Do not add private paths to the notebook or source module.

```python
from deerghapraana_breathing_heart.behavioral import (
    write_dass_output,
    write_metadata_outputs,
)

write_dass_output(
    english_csv=english_csv,
    german_csv=german_csv,
    output_dir=private_behavioural_output_dir,
)

write_metadata_outputs(
    metadata_csv=metadata_csv,
    output_dir=private_metadata_output_dir,
)
```

## Equivalence validation

Generate candidates into an ignored temporary directory and compare them with
the canonical private files using `scripts/compare_csv_outputs.py`.

The intended analytical DASS sample contains 76 participants with all four
condition-by-time observations. The completeness check must be performed after
the canonical score table is regenerated.
