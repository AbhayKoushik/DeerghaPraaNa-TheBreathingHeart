"""Synthetic tests for private behavioural and metadata preparation."""

from pathlib import Path

import pandas as pd

from deerghapraana_breathing_heart.behavioral import (
    DASS_ANXIETY_ITEMS,
    DASS_DEPRESSION_ITEMS,
    DASS_STRESS_ITEMS,
    prepare_dass_score,
    prepare_metadata_tables,
    validate_dass_analysis_contract,
    validate_metadata_contract,
)


def _survey_row(subject: int, condition: str, time: str, value: int) -> dict:
    row = {
        "block_1/Participant_Number": subject,
        "block_1/Session": f'["{condition.title()}"]',
        "block_1/Time": f'["{time.title()}"]',
        "block_1/Experiment_phase": '["Main"]',
        "block_1/Time_rt": 1.0,
    }
    for column in (
        *DASS_DEPRESSION_ITEMS,
        *DASS_ANXIETY_ITEMS,
        *DASS_STRESS_ITEMS,
    ):
        row[column] = value
    return row


def test_dass_scoring_and_difference(tmp_path: Path) -> None:
    rows = []
    for subject in (101, 102):
        for condition in ("control", "deep"):
            rows.append(_survey_row(subject, condition, "pre", 1))
            rows.append(_survey_row(subject, condition, "post", 2))

    english = pd.DataFrame(rows)
    german = english.iloc[0:0].copy()

    english_path = tmp_path / "english.csv"
    german_path = tmp_path / "german.csv"
    english.to_csv(english_path, index=False)
    german.to_csv(german_path, index=False)

    score, corrections = prepare_dass_score(
        english_path,
        german_path,
        strict_corrections=False,
    )

    assert corrections["duplicate_rows_removed"] == 0
    assert set(score["depression_score"]) == {14, 28}
    assert set(score["anxiety_score"]) == {14, 28}
    assert set(score["stress_score"]) == {14, 28}

    completeness = validate_dass_analysis_contract(
        score,
        expected_complete_subjects=2,
    )
    assert completeness["has_all_4"].all()


def test_metadata_order_and_day(tmp_path: Path) -> None:
    metadata = pd.DataFrame(
        [
            {
                "subject": 101,
                "group": "CB",
                "date_of_experiment": "01.02.2026",
                "age": 30,
                "gender": "female",
                "height_cm": 165,
                "weight_kg": 60,
                "bmi_kgm2": 22.0,
            },
            {
                "subject": 101,
                "group": "DB",
                "date_of_experiment": "08.02.2026",
                "age": 30,
                "gender": "female",
                "height_cm": 165,
                "weight_kg": 60,
                "bmi_kgm2": 22.0,
            },
            {
                "subject": 102,
                "group": "deep",
                "date_of_experiment": "03.02.2026",
                "age": 28,
                "gender": "male",
                "height_cm": 180,
                "weight_kg": 75,
                "bmi_kgm2": 23.1,
            },
            {
                "subject": 102,
                "group": "control",
                "date_of_experiment": "10.02.26",
                "age": 28,
                "gender": "male",
                "height_cm": 180,
                "weight_kg": 75,
                "bmi_kgm2": 23.1,
            },
        ]
    )
    path = tmp_path / "metadata.csv"
    metadata.to_csv(path, index=False)

    subject, day = prepare_metadata_tables(path)
    validate_metadata_contract(subject, day)

    subject = subject.set_index("subject")
    assert subject.loc["101", "order_group"] == "CB_first"
    assert subject.loc["101", "day_group"] == "CB1_DB2"
    assert subject.loc["102", "order_group"] == "DB_first"
    assert subject.loc["102", "day_group"] == "DB1_CB2"

    day_lookup = day.set_index(["subject", "condition"])["day"].to_dict()
    assert day_lookup[("101", "control")] == "Day1"
    assert day_lookup[("101", "deep")] == "Day2"
    assert day_lookup[("102", "deep")] == "Day1"
    assert day_lookup[("102", "control")] == "Day2"
