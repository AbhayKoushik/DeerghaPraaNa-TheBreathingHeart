#!/usr/bin/env python3
"""Compare an existing manuscript CSV with a candidate regenerated CSV."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("reference_csv", type=Path)
    parser.add_argument("candidate_csv", type=Path)
    parser.add_argument("--atol", type=float, default=1e-12)
    parser.add_argument("--rtol", type=float, default=1e-12)
    return parser.parse_args()


def normalize_rows(dataframe):
    keys = [
        key
        for key in ("subject", "condition", "phase")
        if key in dataframe.columns
    ]
    if keys:
        dataframe = dataframe.sort_values(keys, kind="stable")
    return dataframe.reset_index(drop=True)


def main():
    args = parse_args()
    reference = normalize_rows(pd.read_csv(args.reference_csv))
    candidate = normalize_rows(pd.read_csv(args.candidate_csv))

    if list(reference.columns) != list(candidate.columns):
        missing = sorted(set(reference.columns) - set(candidate.columns))
        extra = sorted(set(candidate.columns) - set(reference.columns))
        raise SystemExit(
            "Column mismatch\n"
            f"Missing from candidate: {missing}\n"
            f"Extra in candidate: {extra}"
        )

    if reference.shape != candidate.shape:
        raise SystemExit(
            f"Shape mismatch: reference={reference.shape}, "
            f"candidate={candidate.shape}"
        )

    failures = []
    for column in reference.columns:
        ref = reference[column]
        cand = candidate[column]

        if pd.api.types.is_numeric_dtype(ref):
            ref_values = pd.to_numeric(ref, errors="coerce").to_numpy(float)
            cand_values = pd.to_numeric(cand, errors="coerce").to_numpy(float)
            equal = np.isclose(
                ref_values,
                cand_values,
                atol=args.atol,
                rtol=args.rtol,
                equal_nan=True,
            )
            if not equal.all():
                diff = np.abs(ref_values - cand_values)
                failures.append(
                    (
                        column,
                        int((~equal).sum()),
                        float(np.nanmax(diff)),
                    )
                )
        else:
            ref_values = ref.fillna("<NA>").astype(str)
            cand_values = cand.fillna("<NA>").astype(str)
            unequal = ref_values != cand_values
            if unequal.any():
                failures.append((column, int(unequal.sum()), None))

    if failures:
        for column, count, max_difference in failures:
            if max_difference is None:
                print(f"{column}: {count} unequal values")
            else:
                print(
                    f"{column}: {count} unequal values; "
                    f"maximum absolute difference={max_difference:.12g}"
                )
        raise SystemExit("CSV equivalence check failed.")

    print("CSV equivalence check passed.")
    print(f"Rows: {len(reference)}")
    print(f"Columns: {len(reference.columns)}")


if __name__ == "__main__":
    main()
