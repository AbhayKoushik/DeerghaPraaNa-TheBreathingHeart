# Notebooks

This directory contains documented notebooks for the DeerghaPraaNa Breathing Heart study.

## `01_experiment_protocol.ipynb`

This notebook contains the acquisition and experiment-control code used for the within-subject deep-breathing and active-control sessions.

It includes:

- connection to the BrainVision Recorder RDA stream;
- respiration-signal acquisition;
- PsychoPy displays for the participant and experimenter;
- visual breathing guidance;
- event-trigger delivery through the parallel port;
- participant sleepiness and comfort ratings;
- phase-level respiration diagnostics;
- execution of the complete experimental sequence.

### System requirements

**Windows is required to run this notebook.**

The experiment depends on Windows-specific parallel-port access through the `inpoutx64` driver, together with the original BrainVision Recorder RDA setup and laboratory trigger hardware. It is therefore not expected to run on macOS or Linux without replacing the hardware-interface components.

Running the full protocol additionally requires:

- BrainVision Recorder with the RDA stream enabled;
- the `inpoutx64` parallel-port driver;
- two displays configured through PsychoPy;
- the original parallel-port trigger interface;
- the notification beep file in `assets/audio/`.

The notebook is provided primarily as an archival and methodological record of the acquisition protocol.

The breathing task used visual pacing. The only active audio component was the notification beep played after specified study blocks.

Participant data, private local paths, and automatic session-launch commands are not included in the public notebook.
## Physiological preprocessing notebooks

- `02_physiological_preprocessing.ipynb` documents the deterministic ECG and
  respiration pipeline used to generate the phase-level manuscript table.
- `03_signal_quality_control.ipynb` contains visual inspection and manual
  R-peak correction tools.

Reusable functions are stored in
`src/deerghapraana_breathing_heart/`. Participant data and local paths are not
included in the repository.

## Environment separation

The experiment-acquisition and physiological-preprocessing workflows use
separate environments. PsychoPy is required only for the Windows acquisition
notebook and is intentionally excluded from the preprocessing package.

See [`docs/environments.md`](../docs/environments.md).
