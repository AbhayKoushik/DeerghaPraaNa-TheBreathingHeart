"""Prepare the pseudonymised OSF analysis-data release.

This is a maintainer utility. It reads locally generated equivalence outputs,
applies a stable private subject-ID mapping, and creates an OSF-ready package
outside the Git repository.

The private mapping must never be uploaded or committed.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import secrets
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd


ROOT = Path.cwd().resolve()

SOURCE_FILES = {
    "physiology": (
        ROOT
        / "outputs"
        / "tmp"
        / "preprocessing_equivalence"
        / "03_final_table_fully_recomputed_downstream.csv"
    ),
    "dass": (
        ROOT
        / "outputs"
        / "tmp"
        / "behavioral_metadata_equivalence"
        / "dass"
        / "DASS_score.csv"
    ),
    "metadata_subject": (
        ROOT
        / "outputs"
        / "tmp"
        / "behavioral_metadata_equivalence"
        / "metadata"
        / "metadata_subject_level_processed.csv"
    ),
    "metadata_day": (
        ROOT
        / "outputs"
        / "tmp"
        / "behavioral_metadata_equivalence"
        / "metadata"
        / "metadata_day_long_processed.csv"
    ),
    "exclusions": ROOT / "config" / "exclusions.csv",
}

PRIVATE_DIR = (
    ROOT.parent
    / "DeerghaPraaNa_private_release_keys"
)

RELEASE_DIR = (
    ROOT.parent
    / "DeerghaPraaNa_OSF_analysis_release_v1"
)

MAPPING_FILE = (
    PRIVATE_DIR
    / "deerghapraana_public_id_mapping.csv"
)


def clean_subject_id(value: object) -> str | None:
    """Convert internal identifiers to canonical numeric strings."""

    if pd.isna(value):
        return None

    text = str(value).strip()

    if not text or text.lower() in {
        "nan",
        "none",
        "na",
    }:
        return None

    if re.fullmatch(r"\d+(?:\.0+)?", text):
        return str(int(float(text)))

    trailing_digits = re.search(r"(\d+)$", text)

    if trailing_digits:
        return str(
            int(trailing_digits.group(1))
        )

    raise ValueError(
        f"Unrecognised subject identifier: {value!r}"
    )


def sha256_file(file_path: Path) -> str:
    digest = hashlib.sha256()

    with file_path.open("rb") as file_handle:
        for block in iter(
            lambda: file_handle.read(1024 * 1024),
            b"",
        ):
            digest.update(block)

    return digest.hexdigest()


def git_commit() -> str:
    try:
        return subprocess.check_output(
            [
                "git",
                "rev-parse",
                "HEAD",
            ],
            cwd=ROOT,
            text=True,
        ).strip()
    except Exception:
        return "unknown"


def read_source(
    label: str,
    file_path: Path,
) -> pd.DataFrame:
    if not file_path.exists():
        raise FileNotFoundError(
            f"Missing {label} source: {file_path}"
        )

    data = pd.read_csv(file_path)

    if "subject" not in data.columns:
        raise ValueError(
            f"{label} has no subject column."
        )

    data = data.copy()

    data["_internal_subject"] = (
        data["subject"]
        .map(clean_subject_id)
    )

    return data


def create_or_load_mapping(
    internal_subjects: set[str],
) -> pd.DataFrame:
    PRIVATE_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    if MAPPING_FILE.exists():
        mapping = pd.read_csv(
            MAPPING_FILE,
            dtype=str,
        )

        required_columns = {
            "internal_subject",
            "public_subject",
        }

        if not required_columns.issubset(
            mapping.columns
        ):
            raise ValueError(
                "Existing private mapping has "
                "unexpected columns."
            )

        mapped_internal = set(
            mapping["internal_subject"]
        )

        if mapped_internal != internal_subjects:
            missing = sorted(
                internal_subjects
                - mapped_internal,
                key=int,
            )

            extra = sorted(
                mapped_internal
                - internal_subjects,
                key=int,
            )

            raise ValueError(
                "Existing mapping does not match "
                "the participant set.\n"
                f"Missing from mapping: {missing}\n"
                f"Extra in mapping: {extra}"
            )

        return mapping

    ordered_internal = sorted(
        internal_subjects,
        key=int,
    )

    public_ids = [
        f"P{index:03d}"
        for index in range(
            1,
            len(ordered_internal) + 1,
        )
    ]

    secrets.SystemRandom().shuffle(
        public_ids
    )

    mapping = pd.DataFrame(
        {
            "internal_subject": (
                ordered_internal
            ),
            "public_subject": public_ids,
        }
    )

    mapping.to_csv(
        MAPPING_FILE,
        index=False,
    )

    os.chmod(
        MAPPING_FILE,
        0o600,
    )

    return mapping


def apply_mapping(
    data: pd.DataFrame,
    mapping_dict: dict[str, str],
    allowed_subjects: set[str],
) -> pd.DataFrame:
    output = data.loc[
        data["_internal_subject"].isin(
            allowed_subjects
        )
    ].copy()

    output["subject"] = (
        output["_internal_subject"]
        .map(mapping_dict)
    )

    if output["subject"].isna().any():
        raise ValueError(
            "Unmapped participant found."
        )

    output = output.drop(
        columns=["_internal_subject"]
    )

    return output


def write_csv(
    data: pd.DataFrame,
    file_name: str,
) -> Path:
    destination = (
        RELEASE_DIR
        / file_name
    )

    data.to_csv(
        destination,
        index=False,
        lineterminator="\n",
    )

    return destination


for label, source_file in SOURCE_FILES.items():
    if not source_file.exists():
        raise FileNotFoundError(
            f"Missing {label}: {source_file}"
        )


physiology = read_source(
    "physiology",
    SOURCE_FILES["physiology"],
)

dass = read_source(
    "DASS",
    SOURCE_FILES["dass"],
)

metadata_subject = read_source(
    "subject metadata",
    SOURCE_FILES["metadata_subject"],
)

metadata_day = read_source(
    "day metadata",
    SOURCE_FILES["metadata_day"],
)


# The day metadata identifies the 79 people who completed
# at least one experimental condition/day record.
participating_subjects = set(
    metadata_day[
        "_internal_subject"
    ].dropna()
)

if len(participating_subjects) != 79:
    raise ValueError(
        "Expected 79 participating subjects; "
        f"found {len(participating_subjects)}."
    )


mapping = create_or_load_mapping(
    participating_subjects
)

mapping_dict = dict(
    zip(
        mapping["internal_subject"],
        mapping["public_subject"],
    )
)


physiology_public = apply_mapping(
    physiology,
    mapping_dict,
    participating_subjects,
)

dass_public = apply_mapping(
    dass,
    mapping_dict,
    participating_subjects,
)

metadata_subject_public = apply_mapping(
    metadata_subject,
    mapping_dict,
    participating_subjects,
)

metadata_day_public = apply_mapping(
    metadata_day,
    mapping_dict,
    participating_subjects,
)


# Retain only scientifically required subject-level
# variables. Exact visit dates are intentionally excluded.
metadata_subject_public = (
    metadata_subject_public[
        [
            "subject",
            "Age",
            "Sex",
            "BMI",
            "order_group",
        ]
    ]
    .drop_duplicates(
        subset=["subject"]
    )
)


metadata_day_public = (
    metadata_day_public[
        [
            "subject",
            "condition",
            "day",
        ]
    ]
    .drop_duplicates()
)


# The experiment label is not required by the R analysis.
if "experiment" in dass_public.columns:
    dass_public = dass_public.drop(
        columns=["experiment"]
    )


# Pseudonymise the analysis exclusion configuration.
exclusions = pd.read_csv(
    SOURCE_FILES["exclusions"]
)

subject_columns = [
    column
    for column in exclusions.columns
    if column.lower() in {
        "subject",
        "subject_id",
        "participant",
        "participant_id",
    }
]

if len(subject_columns) != 1:
    raise ValueError(
        "Expected exactly one subject column "
        "in config/exclusions.csv; found "
        f"{subject_columns}."
    )

exclusion_subject_column = (
    subject_columns[0]
)

exclusions = exclusions.copy()

exclusions["_internal_subject"] = (
    exclusions[
        exclusion_subject_column
    ].map(clean_subject_id)
)

unmapped_exclusions = sorted(
    set(
        exclusions[
            "_internal_subject"
        ].dropna()
    )
    - participating_subjects,
    key=int,
)

if unmapped_exclusions:
    raise ValueError(
        "Exclusion file contains IDs outside "
        "the participating-subject set: "
        f"{unmapped_exclusions}"
    )

exclusions[
    exclusion_subject_column
] = (
    exclusions["_internal_subject"]
    .map(mapping_dict)
)

exclusions_public = exclusions.drop(
    columns=[
        "_internal_subject",
        "source_record",
    ],
    errors="ignore",
)


# Stable row ordering.
physiology_public = (
    physiology_public
    .sort_values(
        [
            "subject",
            "condition",
            "phase",
        ]
    )
    .reset_index(drop=True)
)

dass_public = (
    dass_public
    .sort_values(
        [
            "subject",
            "condition",
            "time",
        ]
    )
    .reset_index(drop=True)
)

metadata_subject_public = (
    metadata_subject_public
    .sort_values("subject")
    .reset_index(drop=True)
)

metadata_day_public = (
    metadata_day_public
    .sort_values(
        [
            "subject",
            "condition",
        ]
    )
    .reset_index(drop=True)
)

exclusions_public = (
    exclusions_public
    .sort_values(
        exclusion_subject_column
    )
    .reset_index(drop=True)
)


# Structural validation.
expected_shapes = {
    "physiology_rows": 1192,
    "physiology_subjects": 75,
    "dass_rows": 312,
    "dass_subjects": 79,
    "metadata_subject_rows": 79,
    "metadata_day_rows": 158,
}

observed_shapes = {
    "physiology_rows": len(
        physiology_public
    ),
    "physiology_subjects": (
        physiology_public[
            "subject"
        ].nunique()
    ),
    "dass_rows": len(
        dass_public
    ),
    "dass_subjects": (
        dass_public[
            "subject"
        ].nunique()
    ),
    "metadata_subject_rows": len(
        metadata_subject_public
    ),
    "metadata_day_rows": len(
        metadata_day_public
    ),
}

if observed_shapes != expected_shapes:
    raise ValueError(
        "Unexpected public dataset dimensions.\n"
        f"Expected: {expected_shapes}\n"
        f"Observed: {observed_shapes}"
    )


for label, data in {
    "physiology": physiology_public,
    "DASS": dass_public,
    "metadata_subject": metadata_subject_public,
    "metadata_day": metadata_day_public,
}.items():
    subjects = (
        data["subject"]
        .dropna()
        .astype(str)
    )

    if not subjects.str.fullmatch(
        r"P\d{3}"
    ).all():
        raise ValueError(
            f"{label} contains invalid public IDs."
        )


for forbidden_column in {
    "day1_date",
    "day2_date",
    "birth_date",
    "birthdate",
    "date_of_birth",
}:
    if forbidden_column in (
        metadata_subject_public.columns
    ):
        raise ValueError(
            "Forbidden date column retained: "
            f"{forbidden_column}"
        )


if RELEASE_DIR.exists():
    for existing_file in RELEASE_DIR.iterdir():
        if existing_file.is_file():
            existing_file.unlink()
else:
    RELEASE_DIR.mkdir(
        parents=True,
    )


written_files = [
    write_csv(
        physiology_public,
        "DeerghaPraaNa_phase_hrv_resp_summmary.csv",
    ),
    write_csv(
        dass_public,
        "DASS_score.csv",
    ),
    write_csv(
        metadata_subject_public,
        "metadata_subject_level_processed.csv",
    ),
    write_csv(
        metadata_day_public,
        "metadata_day_long_processed.csv",
    ),
    write_csv(
        exclusions_public,
        "exclusions.csv",
    ),
]


dictionary_rows: list[dict[str, object]] = []

for file_path, data in [
    (
        written_files[0],
        physiology_public,
    ),
    (
        written_files[1],
        dass_public,
    ),
    (
        written_files[2],
        metadata_subject_public,
    ),
    (
        written_files[3],
        metadata_day_public,
    ),
    (
        written_files[4],
        exclusions_public,
    ),
]:
    for column in data.columns:
        dictionary_rows.append(
            {
                "file": file_path.name,
                "column": column,
                "data_type": str(
                    data[column].dtype
                ),
                "non_missing": int(
                    data[column]
                    .notna()
                    .sum()
                ),
                "unique_values": int(
                    data[column]
                    .nunique(
                        dropna=True
                    )
                ),
            }
        )


dictionary_path = write_csv(
    pd.DataFrame(
        dictionary_rows
    ),
    "data_dictionary.csv",
)

written_files.append(
    dictionary_path
)


manifest_rows = []

for file_path in written_files:
    table = pd.read_csv(file_path)

    manifest_rows.append(
        {
            "file": file_path.name,
            "sha256": sha256_file(
                file_path
            ),
            "rows": len(table),
            "columns": len(
                table.columns
            ),
        }
    )


manifest_path = write_csv(
    pd.DataFrame(
        manifest_rows
    ),
    "manifest.csv",
)

written_files.append(
    manifest_path
)


checksums_path = (
    RELEASE_DIR
    / "checksums.sha256"
)

with checksums_path.open(
    "w",
    encoding="utf-8",
) as file_handle:
    for file_path in written_files:
        file_handle.write(
            f"{sha256_file(file_path)}  "
            f"{file_path.name}\n"
        )


release_metadata = {
    "release": (
        "DeerghaPraaNa public "
        "analysis data v1"
    ),
    "created_utc": (
        datetime.now(timezone.utc)
        .isoformat()
    ),
    "source_git_commit": git_commit(),
    "public_subjects": 79,
    "hrv_summary_subjects": 75,
    "expected_analytic_hrv_n": 71,
    "expected_analytic_dass_n": 76,
    "expected_hrv_dass_overlap_n": 69,
    "private_mapping_included": False,
}

metadata_path = (
    RELEASE_DIR
    / "release_metadata.json"
)

metadata_path.write_text(
    json.dumps(
        release_metadata,
        indent=2,
    )
    + "\n",
    encoding="utf-8",
)


readme_text = """# DeerghaPraaNa public analysis data

This package contains the pseudonymised, analysis-ready data required to
reproduce the DeerghaPraaNa HRV, respiration and DASS manuscript analyses.

## Public identifiers

The `subject` column contains randomly assigned public identifiers. The private
mapping between original study identifiers and public identifiers is not
included in this package and must remain within the responsible institution.

## Files

- `DeerghaPraaNa_phase_hrv_resp_summmary.csv`: phase-level derived HRV and
  respiration outcomes.
- `DASS_score.csv`: condition- and time-specific DASS-21 scale scores.
- `metadata_subject_level_processed.csv`: Age, Sex, BMI and condition-order
  metadata required for the demographic and sensitivity analyses.
- `metadata_day_long_processed.csv`: condition-to-session-day mapping.
- `exclusions.csv`: pseudonymised analysis exclusion configuration.
- `data_dictionary.csv`: structural description of all released columns.
- `manifest.csv`: file dimensions and SHA-256 checksums.
- `checksums.sha256`: machine-readable SHA-256 checksums.
- `release_metadata.json`: release provenance and expected analytic samples.

Exact birth dates, visit dates, names, contact details, original study
identifiers, private mapping keys and source filenames are not included.

## Expected analytic samples

- HRV: 71 participants
- DASS: 76 participants
- HRV-DASS overlap: 69 participants

## Code

The analysis code and computational environments are maintained in the
DeerghaPraaNa-TheBreathingHeart GitHub repository.
"""

readme_path = (
    RELEASE_DIR
    / "README.md"
)

readme_path.write_text(
    readme_text,
    encoding="utf-8",
)

# Rebuild the checksum file after every public release
# file has been written. The checksum file itself is
# excluded because a file cannot contain its own stable hash.
checksum_targets = sorted(
    file_path
    for file_path in RELEASE_DIR.iterdir()
    if (
        file_path.is_file()
        and file_path.name != "checksums.sha256"
    )
)

with checksums_path.open(
    "w",
    encoding="utf-8",
) as file_handle:
    for file_path in checksum_targets:
        file_handle.write(
            f"{sha256_file(file_path)}  "
            f"{file_path.name}\n"
        )


print(
    "\nOSF analysis release created successfully."
)

print(
    "\nPublic release directory:"
)

print(
    RELEASE_DIR
)

print(
    "\nPRIVATE mapping file — never upload:"
)

print(
    MAPPING_FILE
)

print(
    "\nObserved dimensions:"
)

for name, value in observed_shapes.items():
    print(
        f"  {name}: {value}"
    )

print(
    "\nFiles:"
)

for file_path in sorted(
    RELEASE_DIR.iterdir()
):
    print(
        f"  {file_path.name}"
    )
