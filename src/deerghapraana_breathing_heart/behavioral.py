"""Private behavioural and participant-metadata preparation.

This module reproduces the canonical DASS-21 and metadata tables used by the
DeerghaPraaNa analysis. It does not anonymise data and must only be run against
private local source files. Generated participant-level tables must not be
committed to Git or uploaded publicly.
"""

from pathlib import Path
from typing import Dict, Optional, Tuple, Union

import numpy as np
import pandas as pd


PathLike = Union[str, Path]

PARTICIPANT_COL = "block_1/Participant_Number"
SESSION_COL = "block_1/Session"
TIME_COL = "block_1/Time"
PHASE_COL = "block_1/Experiment_phase"
TIME_RT_COL = "block_1/Time_rt"

DASS_DEPRESSION_ITEMS = (
    "block_1/DASS21_03d",
    "block_1/DASS21_05d",
    "block_1/DASS21_10d",
    "block_1/DASS21_13d",
    "block_1/DASS21_16d",
    "block_1/DASS21_17d",
    "block_1/DASS21_21d",
)
DASS_ANXIETY_ITEMS = (
    "block_1/DASS21_02a",
    "block_1/DASS21_04a",
    "block_1/DASS21_07a",
    "block_1/DASS21_09a",
    "block_1/DASS21_15a",
    "block_1/DASS21_19a",
    "block_1/DASS21_20a",
)
DASS_STRESS_ITEMS = (
    "block_1/DASS21_01s",
    "block_1/DASS21_06s",
    "block_1/DASS21_08s",
    "block_1/DASS21_11s",
    "block_1/DASS21_12s",
    "block_1/DASS21_14s",
    "block_1/DASS21_18s",
)

DASS_SCORE_COLUMNS = (
    "experiment",
    "subject",
    "condition",
    "time",
    "depression_score",
    "depression_range",
    "anxiety_score",
    "anxiety_range",
    "stress_score",
    "stress_range",
)

REQUIRED_METADATA_COLUMNS = (
    "subject",
    "group",
    "date_of_experiment",
    "age",
    "gender",
    "height_cm",
    "weight_kg",
    "bmi_kgm2",
)


def _normalise_list_response(value: object) -> object:
    """Convert Gorilla-style values such as '["Deep"]' to lowercase text."""
    if pd.isna(value):
        return np.nan
    return (
        str(value)
        .strip()
        .replace("[", "")
        .replace("]", "")
        .replace('"', "")
        .strip()
        .lower()
    )

def _parse_experiment_dates(values: pd.Series) -> pd.Series:
    """Parse metadata dates with either four-digit or two-digit years."""
    text = values.astype("string").str.strip()

    parsed = pd.to_datetime(
        text,
        format="%d.%m.%Y",
        errors="coerce",
    )

    unresolved = parsed.isna() & text.notna()

    if unresolved.any():
        parsed.loc[unresolved] = pd.to_datetime(
            text.loc[unresolved],
            format="%d.%m.%y",
            errors="coerce",
        )

    return parsed

def _require_columns(data: pd.DataFrame, required: Tuple[str, ...], label: str) -> None:
    missing = [column for column in required if column not in data.columns]
    if missing:
        raise ValueError(f"{label} is missing required columns: {', '.join(missing)}")


def _score_dass_items(data: pd.DataFrame, columns: Tuple[str, ...]) -> pd.Series:
    """Double a seven-item DASS-21 subscale without silently skipping missing items."""
    numeric = data.loc[:, list(columns)].apply(pd.to_numeric, errors="coerce")
    return 2 * numeric.sum(axis=1, skipna=False)


def _depression_category(score: float) -> object:
    if pd.isna(score):
        return np.nan
    if score <= 9:
        return "Normal"
    if score <= 12:
        return "Mild"
    if score <= 20:
        return "Moderate"
    if score <= 27:
        return "Severe"
    return "Extremely severe"


def _anxiety_category(score: float) -> object:
    if pd.isna(score):
        return np.nan
    if score <= 6:
        return "Normal"
    if score <= 9:
        return "Mild"
    if score <= 14:
        return "Moderate"
    if score <= 19:
        return "Severe"
    return "Extremely severe"


def _stress_category(score: float) -> object:
    if pd.isna(score):
        return np.nan
    if score <= 10:
        return "Normal"
    if score <= 18:
        return "Mild"
    if score <= 26:
        return "Moderate"
    if score <= 34:
        return "Severe"
    return "Extremely severe"


def prepare_dass_score(
    english_csv: PathLike,
    german_csv: PathLike,
    *,
    strict_corrections: bool = True,
) -> Tuple[pd.DataFrame, Dict[str, int]]:
    """Reproduce the canonical private ``DASS_score.csv`` table.

    The correction rules are intentionally study-specific and preserve the
    historical preparation notebook exactly. Severity-range columns are retained
    for output equivalence but are not used by the confirmatory DASS models.
    """
    english = pd.read_csv(english_csv)
    german = pd.read_csv(german_csv)

    required_raw = (
        PARTICIPANT_COL,
        SESSION_COL,
        TIME_COL,
        PHASE_COL,
        TIME_RT_COL,
        *DASS_DEPRESSION_ITEMS,
        *DASS_ANXIETY_ITEMS,
        *DASS_STRESS_ITEMS,
    )
    _require_columns(english, required_raw, "English behavioural export")
    _require_columns(german, required_raw, "German behavioural export")

    # Historical input correction: the German-export row entered as participant
    # 21, deep, post belongs to participant 25.
    german_session = german[SESSION_COL].map(_normalise_list_response)
    german_time = german[TIME_COL].map(_normalise_list_response)
    german_subject = pd.to_numeric(german[PARTICIPANT_COL], errors="coerce")
    correction_21_to_25 = (
        german_subject.eq(21)
        & german_session.eq("deep")
        & german_time.eq("post")
    )
    n_21_to_25 = int(correction_21_to_25.sum())
    german.loc[correction_21_to_25, PARTICIPANT_COL] = 25

    nonempty_exports = [frame for frame in (english, german) if not frame.empty]
    if not nonempty_exports:
        raise ValueError("Both behavioural exports are empty.")
    data = pd.concat(nonempty_exports, ignore_index=True)

    for column in (PHASE_COL, SESSION_COL, TIME_COL):
        data[column] = data[column].map(_normalise_list_response)

    data[PARTICIPANT_COL] = pd.to_numeric(
        data[PARTICIPANT_COL], errors="coerce"
    ).astype("Int64")
    data[TIME_RT_COL] = pd.to_numeric(data[TIME_RT_COL], errors="coerce")

    correction_53_phase = (
        data[PARTICIPANT_COL].eq(53)
        & data[SESSION_COL].eq("control")
        & data[TIME_COL].eq("post")
        & data[PHASE_COL].eq("pilot")
    )
    correction_41_phase = (
        data[PARTICIPANT_COL].eq(41)
        & data[SESSION_COL].eq("control")
        & data[TIME_COL].eq("pre")
        & data[PHASE_COL].eq("pilot")
    )
    n_53_phase = int(correction_53_phase.sum())
    n_41_phase = int(correction_41_phase.sum())
    data.loc[correction_53_phase | correction_41_phase, PHASE_COL] = "main"

    retained_pilot_subjects = set(range(31, 41))
    keep = ~data[PHASE_COL].eq("pilot") | (
        data[PHASE_COL].eq("pilot")
        & data[PARTICIPANT_COL].isin(retained_pilot_subjects)
    )
    data = data.loc[keep].copy()

    correction_4_time = (
        data[PARTICIPANT_COL].eq(4)
        & data[SESSION_COL].eq("deep")
        & data[TIME_COL].eq("pre")
        & data[TIME_RT_COL].eq(24.594)
    )
    correction_81_time = (
        data[PARTICIPANT_COL].eq(81)
        & data[SESSION_COL].eq("deep")
        & data[TIME_COL].eq("pre")
        & data[TIME_RT_COL].eq(13.779)
    )
    n_4_time = int(correction_4_time.sum())
    n_81_time = int(correction_81_time.sum())
    data.loc[correction_4_time | correction_81_time, TIME_COL] = "post"

    duplicate_mask = data.duplicated(
        subset=[PARTICIPANT_COL, SESSION_COL, TIME_COL],
        keep="first",
    )
    n_duplicates_removed = int(duplicate_mask.sum())
    data = data.loc[~duplicate_mask].copy()

    data = data.sort_values(
        by=[PARTICIPANT_COL, SESSION_COL, TIME_COL],
        kind="stable",
    )

    data["depression_score"] = _score_dass_items(data, DASS_DEPRESSION_ITEMS)
    data["anxiety_score"] = _score_dass_items(data, DASS_ANXIETY_ITEMS)
    data["stress_score"] = _score_dass_items(data, DASS_STRESS_ITEMS)

    data["depression_range"] = data["depression_score"].map(
        _depression_category
    )
    data["anxiety_range"] = data["anxiety_score"].map(_anxiety_category)
    data["stress_range"] = data["stress_score"].map(_stress_category)

    score = data[
        [
            PHASE_COL,
            PARTICIPANT_COL,
            SESSION_COL,
            TIME_COL,
            "depression_score",
            "depression_range",
            "anxiety_score",
            "anxiety_range",
            "stress_score",
            "stress_range",
        ]
    ].copy()
    score.columns = list(DASS_SCORE_COLUMNS)

    correction_counts = {
        "participant_21_to_25": n_21_to_25,
        "participant_53_phase_to_main": n_53_phase,
        "participant_41_phase_to_main": n_41_phase,
        "participant_4_deep_time_to_post": n_4_time,
        "participant_81_deep_time_to_post": n_81_time,
        "duplicate_rows_removed": n_duplicates_removed,
    }

    if strict_corrections:
        expected = {
            "participant_21_to_25": 1,
            "participant_53_phase_to_main": 1,
            "participant_41_phase_to_main": 1,
            "participant_4_deep_time_to_post": 1,
            "participant_81_deep_time_to_post": 1,
            "duplicate_rows_removed": 2,
        }
        mismatches = {
            key: (correction_counts[key], expected_value)
            for key, expected_value in expected.items()
            if correction_counts[key] != expected_value
        }
        if mismatches:
            detail = "; ".join(
                f"{key}: observed {observed}, expected {expected_value}"
                for key, (observed, expected_value) in mismatches.items()
            )
            raise ValueError(
                "Behavioural source files do not match the canonical correction "
                f"contract: {detail}"
            )

    return score, correction_counts



def write_dass_output(
    english_csv: PathLike,
    german_csv: PathLike,
    output_dir: PathLike,
    *,
    strict_corrections: bool = True,
) -> Tuple[Path, pd.DataFrame, Dict[str, int]]:
    """Prepare and write the canonical private DASS score table."""
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)

    score, correction_counts = prepare_dass_score(
        english_csv,
        german_csv,
        strict_corrections=strict_corrections,
    )

    score_path = output / "DASS_score.csv"
    score.to_csv(score_path, index=False)

    return score_path, score, correction_counts


def _clean_subject_id(values: pd.Series) -> pd.Series:
    numeric = pd.to_numeric(values, errors="coerce")
    return numeric.round().astype("Int64").astype("string")


def _clean_group(values: pd.Series) -> pd.Series:
    clean = values.astype("string").str.strip().str.lower()
    return clean.map(
        {
            "control": "control",
            "cb": "control",
            "deep": "deep",
            "db": "deep",
        }
    )


def _first_nonmissing(values: pd.Series) -> object:
    nonmissing = values.dropna()
    return nonmissing.iloc[0] if not nonmissing.empty else np.nan


def prepare_metadata_tables(
    metadata_csv: PathLike,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Reproduce the canonical private subject-level and day-level metadata."""
    raw = pd.read_csv(metadata_csv)
    _require_columns(raw, REQUIRED_METADATA_COLUMNS, "Raw metadata table")

    metadata = pd.DataFrame(
        {
            "subject": _clean_subject_id(raw["subject"]),
            "group": _clean_group(raw["group"]),
            "date_of_experiment": _parse_experiment_dates(
                raw["date_of_experiment"]
                ),
            "age": pd.to_numeric(raw["age"], errors="coerce"),
            "gender": raw["gender"].astype("string").str.strip().str.lower(),
            "height_cm": pd.to_numeric(raw["height_cm"], errors="coerce"),
            "weight_kg": pd.to_numeric(raw["weight_kg"], errors="coerce"),
            "bmi_kgm2": pd.to_numeric(raw["bmi_kgm2"], errors="coerce"),
        }
    )

    subject_demo = (
        metadata.groupby("subject", sort=False, dropna=False)
        .agg(
            age=("age", _first_nonmissing),
            gender=("gender", _first_nonmissing),
            height_cm=("height_cm", _first_nonmissing),
            weight_kg=("weight_kg", _first_nonmissing),
            bmi_kgm2=("bmi_kgm2", _first_nonmissing),
        )
        .reset_index()
    )
    subject_demo["Sex"] = subject_demo["gender"].where(
        subject_demo["gender"].isin(["female", "male"])
    )
    subject_demo["BMI"] = subject_demo["bmi_kgm2"]
    subject_demo["Age"] = subject_demo["age"]
    subject_demo = subject_demo[["subject", "Age", "Sex", "BMI"]]

    valid = metadata.dropna(
        subset=["subject", "group", "date_of_experiment"]
    ).copy()
    valid = valid.sort_values(
        ["subject", "date_of_experiment"],
        kind="stable",
    )

    first_sessions = (
        valid.groupby("subject", sort=False, as_index=False)
        .first()[["subject", "group"]]
        .rename(columns={"group": "first_group"})
    )
    first_sessions["order_group"] = first_sessions["first_group"].map(
        {
            "control": "CB_first",
            "deep": "DB_first",
        }
    )

    day_rows = valid.copy()
    day_rows["_row_number"] = (
        day_rows.groupby("subject", sort=False).cumcount() + 1
    )
    day_rows["day"] = day_rows["_row_number"].map({1: "Day1", 2: "Day2"})
    day_long = (
        day_rows.dropna(subset=["day"])
        .rename(columns={"group": "condition"})
        [["subject", "condition", "day"]]
        .drop_duplicates(
            subset=["subject", "condition"],
            keep="first",
        )
    )

    def summarise_day_subject(group: pd.DataFrame) -> pd.Series:
        earliest_index = group["date_of_experiment"].idxmin()
        latest_index = group["date_of_experiment"].idxmax()
        day1_group = group.loc[earliest_index, "group"]
        day2_group = group.loc[latest_index, "group"]
        day_group = np.nan
        if day1_group == "control" and day2_group == "deep":
            day_group = "CB1_DB2"
        elif day1_group == "deep" and day2_group == "control":
            day_group = "DB1_CB2"
        return pd.Series(
            {
                "day1_group": day1_group,
                "day2_group": day2_group,
                "day1_date": group["date_of_experiment"].min(),
                "day2_date": group["date_of_experiment"].max(),
                "day_group": day_group,
            }
        )

    day_subject_records = []
    for subject, group in valid.groupby("subject", sort=False):
        summary = summarise_day_subject(group).to_dict()
        summary["subject"] = subject
        day_subject_records.append(summary)
    day_subject = pd.DataFrame.from_records(
        day_subject_records,
        columns=[
            "subject",
            "day1_group",
            "day2_group",
            "day1_date",
            "day2_date",
            "day_group",
        ],
    )

    subject_all = subject_demo.merge(
        first_sessions,
        on="subject",
        how="outer",
        sort=False,
    ).merge(
        day_subject,
        on="subject",
        how="outer",
        sort=False,
    )

    for column in ("day1_date", "day2_date"):
        subject_all[column] = pd.to_datetime(
            subject_all[column], errors="coerce"
        ).dt.strftime("%Y-%m-%d")

    return subject_all, day_long


def write_metadata_outputs(
    metadata_csv: PathLike,
    output_dir: PathLike,
) -> Tuple[Path, Path, pd.DataFrame, pd.DataFrame]:
    """Prepare and write the two canonical private metadata tables."""
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)

    subject_all, day_long = prepare_metadata_tables(metadata_csv)

    subject_path = output / "metadata_subject_level_processed.csv"
    day_path = output / "metadata_day_long_processed.csv"

    subject_all.to_csv(subject_path, index=False)
    day_long.to_csv(day_path, index=False)

    return subject_path, day_path, subject_all, day_long


def validate_dass_analysis_contract(
    score: pd.DataFrame,
    *,
    expected_complete_subjects: Optional[int] = None,
) -> pd.DataFrame:
    """Return participant-level completeness for the 2-condition × 2-time grid."""
    required = (
        "subject",
        "condition",
        "time",
        "depression_score",
        "anxiety_score",
        "stress_score",
    )
    _require_columns(score, required, "DASS score table")

    duplicates = score.duplicated(
        subset=["subject", "condition", "time"],
        keep=False,
    )
    if duplicates.any():
        duplicate_rows = score.loc[
            duplicates, ["subject", "condition", "time"]
        ].drop_duplicates()
        raise ValueError(
            "Duplicate subject-condition-time rows remain:\n"
            + duplicate_rows.to_string(index=False)
        )

    required_pairs = {
        ("control", "pre"),
        ("control", "post"),
        ("deep", "pre"),
        ("deep", "post"),
    }

    records = []
    for subject, group in score.groupby("subject", sort=True):
        present = set(zip(group["condition"], group["time"]))
        missing = sorted(required_pairs - present)
        records.append(
            {
                "subject": subject,
                "has_all_4": len(missing) == 0,
                "n_present": len(present),
                "missing_combinations": (
                    np.nan
                    if not missing
                    else "; ".join(
                        f"{condition}_{time}"
                        for condition, time in missing
                    )
                ),
            }
        )

    completeness = pd.DataFrame.from_records(records)
    n_complete = int(completeness["has_all_4"].sum())

    if (
        expected_complete_subjects is not None
        and n_complete != expected_complete_subjects
    ):
        raise ValueError(
            f"Expected {expected_complete_subjects} complete DASS participants, "
            f"but found {n_complete}."
        )

    return completeness


def validate_metadata_contract(
    subject_metadata: pd.DataFrame,
    day_metadata: pd.DataFrame,
) -> None:
    """Validate keys and expected values in the two processed metadata tables."""
    subject_required = (
        "subject",
        "Age",
        "Sex",
        "BMI",
        "first_group",
        "order_group",
        "day1_group",
        "day2_group",
        "day1_date",
        "day2_date",
        "day_group",
    )
    day_required = ("subject", "condition", "day")
    _require_columns(
        subject_metadata,
        subject_required,
        "Subject-level metadata",
    )
    _require_columns(day_metadata, day_required, "Day-level metadata")

    if subject_metadata["subject"].duplicated().any():
        raise ValueError("Subject-level metadata contains duplicate subjects.")

    if day_metadata.duplicated(["subject", "condition"]).any():
        raise ValueError(
            "Day-level metadata contains duplicate subject-condition rows."
        )

    invalid_condition = set(day_metadata["condition"].dropna()) - {
        "control",
        "deep",
    }
    invalid_day = set(day_metadata["day"].dropna()) - {"Day1", "Day2"}
    if invalid_condition:
        raise ValueError(
            f"Unexpected metadata conditions: {sorted(invalid_condition)}"
        )
    if invalid_day:
        raise ValueError(f"Unexpected metadata day labels: {sorted(invalid_day)}")
