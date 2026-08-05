# Software environments

The repository uses separate environments for experiment acquisition,
physiological preprocessing, and statistical analysis.

Run all commands from the repository root.

## 1. Experiment acquisition

The experiment protocol in:

```text
notebooks/experiment_protocol.ipynb
```

is Windows-specific and requires the original laboratory acquisition setup:

- PsychoPy;
- BrainVision Recorder with the RDA stream enabled;
- the `inpoutx64` parallel-port driver;
- the original parallel-port trigger interface;
- two configured displays;
- the notification beep in `assets/audio/`.

The acquisition notebook is provided as an archival and methodological record.
It is not included in the installable physiological-preprocessing environment.

The exact historical acquisition environment should be exported from the
original Windows experiment computer when available. PsychoPy is intentionally
not installed as a dependency of the preprocessing package.

## 2. Physiological preprocessing

Physiological preprocessing uses a separate Conda environment without
PsychoPy. It contains the packages required for ECG, respiration, HRV,
quality control, and SAI/PAI processing.

Create the environment with:

```bash
conda env create -f environment.yml
```

Activate it with:

```bash
conda activate deerghapraana-preprocessing
```

The environment specification installs Python 3.9.19 and the repository
package in editable mode with the preprocessing, SAI/PAI, quality-control,
and development dependencies.

Validate the Python environment with:

```bash
pytest -v
```

To update an existing environment after `environment.yml` changes, run:

```bash
conda env update \
  --name deerghapraana-preprocessing \
  --file environment.yml \
  --prune
```

Then reactivate the environment:

```bash
conda activate deerghapraana-preprocessing
```

## 3. Statistical analysis

The manuscript statistical analyses are implemented in R and use `renv` for
package-version management.

The recorded analysis environment uses:

```text
R 4.5.3
```

The exact R package versions and package sources are stored in:

```text
renv.lock
```

### Restore the R package library

Install `renv` if it is not already available:

```bash
Rscript -e 'if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv", repos = "https://cloud.r-project.org")'
```

Restore the project package library:

```bash
Rscript -e 'renv::restore(prompt = FALSE)'
```

Check that the library and lockfile are consistent:

```bash
Rscript -e 'renv::status()'
```

Run repository R commands without `--vanilla`. The project `.Rprofile`
activates the `renv` library automatically.

## 4. CmdStan

The Bayesian models use the CmdStanR backend. Restoring `renv.lock` installs
the recorded `cmdstanr` R package, but the compiled CmdStan toolchain must be
installed separately.

The recorded analysis environment uses:

```text
CmdStan 2.38.0
```

Check the local C++ toolchain:

```bash
Rscript -e 'cmdstanr::check_cmdstan_toolchain()'
```

If CmdStan 2.38.0 is not already installed, install it with:

```bash
Rscript -e 'cmdstanr::install_cmdstan(version = "2.38.0", cores = 2)'
```

Confirm the active installation:

```bash
Rscript -e 'cat("CmdStan path:", cmdstanr::cmdstan_path(), "\n"); cat("CmdStan version:", as.character(cmdstanr::cmdstan_version()), "\n")'
```

## 5. Validate the analysis environment

After restoring the R library and installing CmdStan, run:

```bash
Rscript analysis/validate_pipeline.R
```

This validates:

- processed-data loading;
- expected analytic sample sizes;
- all registered model configurations;
- HRV and DASS prior routing;
- all model-variable construction paths;
- non-empty datasets;
- explicit prior assignment.

It does not perform Bayesian sampling.

A successful run ends with:

```text
R pipeline validation passed:
  45 model types
  485 model-variable paths
  no Bayesian sampling performed
```

## 6. Complete reproduction

The complete manuscript-reproduction workflow is documented in:

```text
docs/r_analysis_pipeline.md
```

Run it with:

```bash
Rscript analysis/run_all.R
```

On macOS, keep the computer awake with:

```bash
caffeinate -dimsu Rscript analysis/run_all.R
```

The full workflow is computationally intensive and evaluates all intended
primary and prior-sensitivity models.
