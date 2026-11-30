# Final manuscript figures (2, 3, 3S and 4)

Run from the repository root in the existing R/renv environment. This figure-only workflow reads existing model files and analysis-ready data. It does not sample models, infer transformations, or replace the Bayesian summary/FDR tables. The original component builders in `R/functions_manuscript.R` remain unchanged; their observed-data summaries and paired Wilcoxon annotations are retained.

## Files

- `R/functions_publication_figures.R`: shared styling, component preparation, fit checks, panel assembly and export.
- `analysis/publication_figures.R`: standalone Figure 2–4 runner, including Figure 3S.
- `analysis/manuscript_figures.R`: retains Figure 1b and sources the new runner. The full `analysis/run_all.R` workflow therefore also uses the new layout.

## Exact manuscript-release figures

Use the released CSV `Supplementary_Data_1_complete_Bayesian_ROPE_FDR_model_summary_v5_MAP_corrected_with_BF_ROPE.csv` from the study's supplementary data release. Download the matching analysis-ready input data and configure the exclusions as described in `docs/r_analysis_pipeline.md`. Do not add these data or fitted model objects to Git.

```bash
export DEERGHA_PUBLICATION_RESULTS="/path/to/Supplementary_Data_1_complete_Bayesian_ROPE_FDR_model_summary_v5_MAP_corrected_with_BF_ROPE.csv"
# Choose ONE fit layout. For an original legacy archive:
export DEERGHA_LEGACY_FIT_ROOT="/path/to/resp_hrv_excluded"
# OR for the refactored layout, unset the legacy setting and optionally set
# DEERGHA_PUBLICATION_MODEL_ROOT to the directory containing prior_medium/prior_wide.
# unset DEERGHA_LEGACY_FIT_ROOT
# export DEERGHA_PUBLICATION_MODEL_ROOT="/path/to/outputs/models"

# First check a lightweight preview (written outside manuscript/figures):
DEERGHA_FIGURE_DPI=150 DEERGHA_FIGURE_FORMATS=png \
  DEERGHA_FIGURE_DIR=outputs/figures/publication_preview \
  Rscript analysis/publication_figures.R

# Production figures: 600-dpi PNG + vector PDF.
Rscript analysis/publication_figures.R
```

If `DEERGHA_PUBLICATION_RESULTS` is unset, the runner uses the generated `outputs/summaries/rope_bayesian_fdr_table_long_auto_family.csv` (or its configured output location) and explicitly reports that the source is not the pinned manuscript release. This preserves the full pipeline's behavior for newly generated results. For the manuscript release, do not mix the released CSV with another run's fitted models.

For TIFF as an additional submission format:

```bash
DEERGHA_FIGURE_FORMATS=png,pdf,tiff Rscript analysis/publication_figures.R
```

Raster output uses `ragg` when installed in the existing environment, otherwise the available native PNG/TIFF device (Cairo when available). The PDF is rendered directly from the ggplot/patchwork objects; TIFF uses lossless LZW compression. No raster upscaling or PNG stitching is used. Export dimensions (600 dpi): Figure 2, 7.2 × 10 in (4320 × 6000 px); Figure 3, 8.8 × 10.2 in (5280 × 6120 px); Figure 3S, 8.8 × 5.5 in (5280 × 3300 px); Figure 4, 8.8 × 13 in (5280 × 7800 px). These are master-export dimensions, not journal page dimensions. Check the actual submission-size rendering; the taller Figure 4 may need scaling or splitting for final typesetting.

## Data and posterior provenance

The release CSV supplies both summary statistics and FDR decisions. `BF_ROPE` is mapped to the legacy `rope_inside` name, without changing its value. HRV uses the medium prior; DASS uses the wide prior. The family and filename are determined from the selected table and model registry, not inferred again from raw values. The specified model root is used exclusively; the runner never searches other prior directories or silently changes families.

Before exporting final panels, each required saved fit is checked against its selected row's family and reported HDI using the existing posterior draws. The HDI calculation is a diagnostic only; it is not written back to the statistical results. A mismatch stops the run, including when a temporary raw-scaled RSA fit does not match the released log-transformed result. Locate the corresponding archived fit rather than overwriting a label or fitting a replacement. Small package-version differences in HDI calculation may also need investigation. This is a consistency check, not a cryptographic proof of the complete fit provenance.

Audit files in the configured session-output directory:

- `publication_fit_audit.csv`: one row per required fit (37 expected), selected prior/family, saved fit filename, matching HDI, BF, ROPE, FDR decision, results filename and checksum.
- `publication_figure_selection.csv`: exact selected outcomes and evidence categories.
- `sessionInfo_publication_figures.txt`: software environment.

Do not commit these local audit artifacts or plot-object caches.

## Figure selection and display

- Figure 2: fixed order SDNN, LF/HF, DASS-21 stress and respiration–cardiac PLV in matched Deep/Control columns. Bold means and original Wilcoxon stars are retained. The LF/HF observed-value panels have a common coordinate-only display range of −5 to 18; all observations remain in the distribution estimates and analyses. The caption should identify the restricted display range.
- Figure 3: baseline-adjusted post-condition effects with nine outcomes favouring practical equivalence (BF_ROPE ≥ 3, subject to the existing category hierarchy) and two inconclusive contrasts in v5. Figure 3S includes the other five outcomes. Direct comparison violin plots show unadjusted paired change scores, not the adjusted coefficient plotted in the posterior density.
- Figure 4: baseline-adjusted intervention-condition effects. Uses the existing `make_intervention_test_avg_raw()` function and the `rs3` intervention alias. The v5 file yields eight FDR-retained effects with BF ≥ 3, four outcomes favouring practical equivalence, and one weaker-BF result (HF power, BF ≈ 2.08 despite FDR retention). The explicit BF criterion in the first heading avoids implying there were only eight FDR discoveries. This preserves the manuscript's existing display categories; no new inferential rule is applied to the data.

The shared comparison assembler uses a 22-pt annotation band, 1-pt within-pair margin, 16-pt between-pair margin, 12% density headroom, approximately three numerical y ticks in both subpanels, and compact single-line BF/ROPE/BF_ROPE annotations (5.8 pt). Only repeated y-axis **titles** are suppressed in columns 2–3; numeric ticks remain visible because each outcome has a different scale. Very small nonzero observed means use significant digits instead of rounding to 0.000. Stars sit close to their bracket in the separate annotation band. The approved Figure 2 layout is retained. Shared helper functions and deterministic point jitter are used for consistent exports. The updated assembler was reconstructed from the supplied working code and subsequent edits; compare the exported figures against the locally approved versions before committing. Inspect the PDF and the PNG at the final manuscript size. The current workflow generates only the eight necessary within-condition component plots, sixteen post-condition component plots and thirteen intervention component plots, and retains no fitted model in the returned batch list.

## Output files

Default location: `manuscript/figures/`.

- `FIG2_Deep_Control_publication_v3.{png,pdf}`
- `FIG3_Post_Intervention_publication.{png,pdf}`
- `FIG3S_Remaining_Outcomes_publication.{png,pdf}`
- `FIG4_Intervention_publication.{png,pdf}`

The old PNG-assembly helpers remain available in `R/functions_manuscript.R` for legacy callers. Do not remove the historical images before checking references in the manuscript and documentation.

## Release checksum

The supplied v5 release CSV has SHA-256 `526a171cdde3b71378d28cecb091dc2e0cb8d8f7e64ba873685245e78c07a18e`. Compare your downloaded release with `shasum -a 256 "$DEERGHA_PUBLICATION_RESULTS"` before rendering. The source CSV is not included in this code update.
