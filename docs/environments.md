# Software environments

The study used separate software environments for experiment acquisition and
physiological preprocessing.

## Experiment acquisition

The experiment protocol in
`notebooks/01_experiment_protocol.ipynb` is Windows-specific and requires the
original laboratory acquisition setup:

- PsychoPy;
- BrainVision Recorder with the RDA stream enabled;
- the `inpoutx64` parallel-port driver;
- the original parallel-port trigger interface;
- two configured displays;
- the notification beep in `assets/audio/`.

The acquisition notebook is provided as an archival and methodological record.
It is not included in the installable physiological-preprocessing environment.

The exact acquisition environment should be exported from the original Windows
computer when available. PsychoPy is intentionally not installed as a
dependency of the preprocessing package.

## Physiological preprocessing

Physiological preprocessing uses a separate Python environment without
PsychoPy. This environment contains the packages required for ECG,
respiration, HRV, quality control, and SAI/PAI processing.

The separation prevents the historical PsychoPy dependency stack from
conflicting with the versions used for physiological preprocessing.

## Statistical analysis

The manuscript statistical analyses are implemented separately in R and do not
require PsychoPy.
