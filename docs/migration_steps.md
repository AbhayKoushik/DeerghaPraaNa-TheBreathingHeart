# Migration into the repository

1. Copy `R/`, `analysis/`, `docs/`, `outputs/`, and `manuscript/` into the
   repository root.
2. Review `config/exclusions.csv`; it contains only anonymised analysis IDs and
   is required for exact physiology-sample reproduction.
3. Merge `.gitignore.analysis` into the repository `.gitignore` rather than
   replacing the existing file.
4. Place only anonymised analysis-ready inputs in `data/processed/`.
5. Run `pytest -q tests/test_r_structure.py`.
6. Restore the R environment and run the model-data validation first.
7. Run the medium HRV and wide DASS primary models before the full prior grid.
8. Compare c2a/c2b DASS models against the previous outputs because the original
   script applied HRV-filtered metadata to these DASS control analyses.
9. Compare the corrected c2a interaction collection using
   `conditiondeep:order_groupDB_first`.
10. Commit the refactor only after numerical and figure equivalence checks pass.
