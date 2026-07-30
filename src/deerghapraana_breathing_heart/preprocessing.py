"""Physiological preprocessing used for the DeerghaPraaNa Breathing Heart study.

The functions in this module were extracted from the analysis notebook that
generated the manuscript input table. Signal-processing thresholds and the
executed R-peak QC parameters are preserved. Participant data and machine-
specific paths are intentionally excluded.
"""

from __future__ import annotations

import datetime
import glob
import json
import os
import re
import shutil
import time
from collections import defaultdict
from pathlib import Path

import mne
import neurokit2 as nk
import numpy as np
import pandas as pd
from scipy import signal
from scipy.integrate import simpson
from scipy.interpolate import interp1d
from scipy.signal import (
    butter,
    filtfilt,
    find_peaks,
    hilbert,
    medfilt,
    sosfiltfilt,
    welch,
)

PHASES = ["rs1", "rs2", "train1", "test1", "train2", "test2", "rs3", "rs4"]
VALID_PHASES = PHASES

TRIGGER_CODES = {
    "check_trigger": [2],
    "precal_ex_start": [5, 3],
    "precal_ex_end": [6, 4],
    "precal_start": [10, 8],
    "precal_end": [20, 18, 16, 14, 12],
    "cal_start": [30, 28, 26, 24, 22],
    "cal_end": [40, 38, 36, 34, 32],
    "rs1_start": [50, 48, 46, 44, 42],
    "rs1_end": [60, 58, 56, 54, 52],
    "rs2_start": [70, 68, 66, 64, 62],
    "rs2_end": [80, 78, 76, 74, 72],
    "rs3_start": [90, 88, 86, 84, 82],
    "rs3_end": [100, 98, 96, 94, 92],
    "rs4_start": [110, 108, 106, 104, 102],
    "rs4_end": [120, 118, 116, 114, 112],
    "train1_start": [130, 128, 126, 124, 122],
    "train1_end": [140, 138, 136, 134, 132],
    "train2_start": [150, 148, 146, 144, 142],
    "train2_end": [160, 158, 156, 154, 152],
    "c_train1_start": [170, 168, 166, 164, 162],
    "c_train1_end": [180, 178, 176, 174, 172],
    "c_train2_start": [190, 188, 186, 184, 182],
    "c_train2_end": [200, 198, 196, 194, 192],
    "test1_start": [210, 208, 206, 204, 202],
    "test1_end": [220, 218, 216, 214, 212],
    "test2_start": [230, 228, 226, 224, 222],
    "test2_end": [240, 238, 236, 234, 232],
}

# Alias retained because the historical functions refer to this name.
trigger_dict = TRIGGER_CODES

RESP_FILTER_BAND = (0.05, 0.40)
RESP_FILTER_ORDER = 4

# Parameters passed in the cell-46 execution that generated the final QC files.
RPEAK_QC_PARAMETERS = {
    "use_impulse_mask": True,
    "impulse_amp_k_mad": 25.0,
    "impulse_diff_k_mad": 25.0,
    "artifact_expand_s": 0.0,
    "impulse_nearby_s": 0.005,
    "impulse_fail": True,
    "impulse_fail_requires_morphology": True,
    "impulse_fail_template_corr_thr": 0.55,
    "impulse_fail_promz_thr": 1.5,
    "low_prom_fail": False,
    "jump_ratio_warn": 1.50,
    "jump_ratio_fail": 2.00,
    "jump_fail_requires_morphology": True,
    "jump_fail_template_corr_thr": 0.55,
    "jump_fail_promz_thr": 1.5,
}

CONFIRMATORY_PHYSIOLOGY_VARIABLES = [
    "mean_hr",
    "rmssd",
    "sdnn",
    "cvrmssd",
    "lf_power",
    "hf_power",
    "lf_hf_ratio",
    "SAI",
    "PAI",
    "SAI_PAI",
    "RSA_pv_phase_s",
    "HF_resp_power_phase",
    "PLV_resp_phase",
]



def seconds_to_mmss(seconds):
    """Convert seconds to a rounded HH:MM:SS-style duration string."""
    return str(datetime.timedelta(seconds=round(seconds)))


def subject_id_from_path(fif_path: str) -> str:
    """Extract the three-digit participant identifier from a FIF filename."""
    return os.path.basename(fif_path).split("_")[1]


def condition_from_path(fif_path: str) -> str:
    """Infer the deep or control condition from a FIF filename."""
    name = os.path.basename(fif_path).lower()
    if "deep" in name:
        return "Deep"
    if "control" in name or "ctrl" in name or "_con" in name:
        return "Control"
    return "Unknown"


def pair_control_deep(fif_paths):
    """Return complete control/deep FIF pairs grouped by participant."""
    groups = {}
    for path in fif_paths:
        participant = subject_id_from_path(path)
        condition = condition_from_path(path)
        groups.setdefault(participant, {})[condition] = path

    pairs = []
    for participant, files in groups.items():
        if "Control" in files and "Deep" in files:
            pairs.append((participant, files["Control"], files["Deep"]))
    return sorted(pairs, key=lambda item: item[0])


def discover_fif_files(fif_dir, subjects=None, suffix="_fd.fif"):
    """Find processed FIF files, optionally restricted to participant IDs."""
    fif_dir = Path(fif_dir)
    paths = sorted(str(path) for path in fif_dir.rglob(f"*{suffix}"))
    if subjects is None:
        return paths
    subject_set = {str(subject).zfill(3) for subject in subjects}
    return [
        path for path in paths
        if subject_id_from_path(path) in subject_set
    ]


def convert_brainvision_tree(
    source_dir,
    destination_dir,
    subjects,
    low_freq=0.05,
    high_freq=40.0,
    notch_freq=50.0,
):
    """Convert eligible BrainVision recordings to filtered/downsampled FIF."""
    source_dir = Path(source_dir)
    destination_dir = Path(destination_dir) / f"l{low_freq}_h{high_freq}_fd"
    destination_dir.mkdir(parents=True, exist_ok=True)

    subject_set = {str(subject).zfill(3) for subject in subjects}
    written = []

    for vhdr_path in sorted(source_dir.rglob("*.vhdr")):
        if not any(subject in vhdr_path.name for subject in subject_set):
            continue

        vmrk_path = vhdr_path.with_suffix(".vmrk")
        eeg_path = vhdr_path.with_suffix(".eeg")
        if not (vmrk_path.exists() and eeg_path.exists()):
            print(f"Skipping {vhdr_path}: missing .vmrk or .eeg file.")
            continue

        local_fif = vhdr_path.with_name(
            f"{vhdr_path.stem}_l{low_freq}_h{high_freq}_fd.fif"
        )
        if not local_fif.exists():
            vhdr2raw(
                str(vhdr_path),
                low_freq=low_freq,
                high_freq=high_freq,
                notch_freq=notch_freq,
            )

        relative_parent = vhdr_path.parent.relative_to(source_dir)
        target_dir = destination_dir / relative_parent
        target_dir.mkdir(parents=True, exist_ok=True)
        target_path = target_dir / local_fif.name
        shutil.copy2(local_fif, target_path)
        written.append(str(target_path))

    return written


def vhdr2raw(vhdr_path, low_freq, high_freq, notch_freq=50):
    print()
    print()
    print("################## Processing raw to fif ##################")
    print()
    print(f"Raw file: {vhdr_path} loading...")

    ##################### loading data #####################
    raw = mne.io.read_raw_brainvision(vhdr_path, preload=True)

    print("Filtering...")
    ##################### filtering #####################
    # plot PSD
    # raw.compute_psd(fmax=60).plot()  # Limit the PSD plot to 60 Hz for clarity

    # Apply bandpass filter (0.05–40 Hz)
    raw = raw.filter(l_freq=low_freq, h_freq=high_freq, # Optimized transition bandwidth
    fir_design='firwin',
    phase='zero-double'      # Minimize phase distortion
    )


    # Apply notch filter around 50 Hz
    raw = raw.notch_filter(freqs=[notch_freq], notch_widths=4)

    # Plot PSD after filtering
    # raw.compute_psd(fmax=60).plot() 
    # notch 50 (48 - 52)

    # plot PSD

    # Apply bandpass filtering (e.g., 0.5–40 Hz)
    sfreq = raw.info["sfreq"]  # Sampling frequency
    print("Filtering done.")
 
    ##################### downsampling #####################
    sampling_freqency = raw.info['sfreq']
    downsampled_freqency = raw.info['sfreq']/10

    print(f"Downsampling from {sampling_freqency} Hz to {downsampled_freqency} Hz...")


    raw = raw.resample(sfreq = downsampled_freqency)
    # plot signal
    # plot PSD
    raw.compute_psd(fmax=60).plot()  # Limit the PSD plot to 60 Hz for clarity
    print(f"Raw downsampled and saved {vhdr_path}.")
    # Save the updated RAW to a fif
    fif_path = vhdr_path.replace(".vhdr", f"_l{low_freq}_h{high_freq}_fd.fif")

    # print raw info and annotations
    print(raw.info)
    print("Annotations:")
    # Print annotations
    for ann in raw.annotations:
        print(f"Description: {ann['description']}, Onset: {ann['onset']}, Duration: {ann['duration']}")

    # Save the filtered and downsampled raw data
    raw.save(fif_path, overwrite=True)

    print(f"Processed raw EEG data saved as {fif_path}")
    return fif_path

def fif2phaseintervals(fif_path):

    print()
    print()
    print("################## Annotating and processing phase annotations ##################")
    print()

    ##################### loading data #####################
    raw = mne.io.read_raw_fif(fif_path, preload=True)

    print(raw.info)

    # Extract annotations
    annotations = raw.annotations

    '''
    # Print annotations
    print("Annotations:")
    for ann in annotations:
        print(f"Description: {ann['description']}, Onset: {ann['onset']}, Duration: {ann['duration']}")

    print(f"Trigger dictionary: {trigger_dict}")
    '''
    ##################### base annotations #####################
    # print(raw.info["bads"])

    channel_types = raw.get_channel_types()
    '''
    for ch_name, ch_type in zip(raw.ch_names, channel_types):
        print(f"{ch_name}: {ch_type}")
    '''
    mapping = {
        'EKG1': 'ecg',          # Replace 'EKG' with the actual name of your EKG channel
        'RESP1': 'resp',       # Replace 'RESP1' with the actual name of your RESP1 channel
        'RESP2': 'resp',       # Replace 'RESP2' with the actual name of your RESP2 channel
        'TP10':'eog'
    }

    raw.set_channel_types(mapping)
    print("Remapping channels: ECG, RESP1, RESP2 and EOG")
    # print(f"{ch_name}: {ch_type}")


    #####################  Create epochs for each phase ##################### 
    # Extract events from annotations
    expected_durations = {
        'rs': 300,
        'train': 90,
        'test': 300
    }

    ordered_labels = [
        'rs1_start', 'rs1_end',
        'rs2_start', 'rs2_end',
        'train1_start', 'train1_end',
        'test1_start', 'test1_end',
        'train2_start', 'train2_end',
        'test2_start', 'test2_end',
        'rs3_start', 'rs3_end',
        'rs4_start', 'rs4_end',
    ]

    tolerance = 0.35

    # Filter out unwanted phases like precal and precal_ex
    ignored_prefixes = ('precal', 'precal_ex', 'cal', 'check')
    filtered_trigger_dict = {k: v for k, v in trigger_dict.items()
                         if not k.startswith(ignored_prefixes)}
    
    # print(f"Filtered trigger dictionary: {filtered_trigger_dict}")

    label_to_index = {label: i for i, label in enumerate(ordered_labels)}
    last_label_idx = -1  # Track index in ordered_labels

    # Step 1: Reverse map trigger codes to possible labels
    code_to_labels = defaultdict(list)
    for label, codes in filtered_trigger_dict.items():
        for code in codes:
            code_to_labels[code].append(label)

    # Step 2: Extract stimulus annotations
    # stim_annot = [(a['onset'], a['description']) for a in raw.annotations if a['description'].startswith('Stimulus/S')]

    decoded = []
    used_labels = set()
    code_seen = set()

    # Only keep annotations with codes in filtered_trigger_dict
    valid_codes = {code for codes in filtered_trigger_dict.values() for code in codes}
    # print("valid_codes: ", valid_codes)

    # This index tracks which trigger we expect next
    current_expected_index = 0

    stim_annot = []
    for ann in raw.annotations:
        if ann['description'].startswith('Stimulus/S'):
            try:
                code = int(ann['description'].split('S')[2].strip())
                # print(f"code: {code}")
                
            except Exception as e:
                print("Error parsing code:", e)
                continue

            if code not in valid_codes:
                continue # Skip invalid codes

            if code not in code_seen:
                # First time → try trigger_dict
                possible_labels = code_to_labels.get(code, [])
                possible_labels = [lbl for lbl in possible_labels if lbl not in [l for _, l in decoded]]

                if possible_labels:
                    label = possible_labels[0]
                    last_label_idx = label_to_index[label]  # MODIFIED: update last_label_idx only on successful match
                else:
                    # fallback to next available label
                    while last_label_idx + 1 < len(ordered_labels) and ordered_labels[last_label_idx + 1] in [l for _, l in decoded]:
                        last_label_idx += 1
                    last_label_idx += 1
                    label = ordered_labels[last_label_idx] if last_label_idx < len(ordered_labels) else f"Unknown({code})"
                code_seen.add(code)

            else:
                # Repeated code → skip trigger_dict, use next label only
                while last_label_idx + 1 < len(ordered_labels) and ordered_labels[last_label_idx + 1] in [l for _, l in decoded]:
                    last_label_idx += 1
                last_label_idx += 1
                label = ordered_labels[last_label_idx] if last_label_idx < len(ordered_labels) else f"Unknown({code})"

            # print(f"Accepted trigger for {label} at onset {ann['onset']}")
            decoded.append((ann['onset'], label))

    ##################### Validate phase durations #####################
    print("\n📏 Validating phase durations (±{:.0f}% tolerance):".format(tolerance * 100))
    phase_events = []
    phase_times = defaultdict(list)
    phase_intervals = {}

    for onset, label in decoded:
        if label.startswith(ignored_prefixes):
            continue
        # print(f'onset: {onset}, label: {label}')
        phase = label.split('_')[0]
        phase_times[phase].append((label, onset))

    for phase, events in phase_times.items():
        events.sort(key=lambda x: x[1])
        for i in range(0, len(events) - 1, 2):
            label_start, onset_start = events[i]
            label_end, onset_end = events[i + 1]
            duration = onset_end - onset_start

            category = (
                'train' if 'train' in phase else
                'test' if 'test' in phase else
                'rs'
            )
            expected = expected_durations.get(category)

            if expected:
                lower = expected * (1 - tolerance)
                upper = expected * (1 + tolerance)
                if lower <= duration <= upper:
                    print(f"✅ {label_start} ➝ {label_end}: {duration:.1f}s (expected ~{expected}s)")
                    phase_events.extend([(onset_start, label_start), (onset_end, label_end)])
                    phase_intervals[phase] = (onset_start, onset_end)
                else:
                    print(f"⚠️  {label_start} ➝ {label_end}: {duration:.1f}s (INVALID, expected ~{expected}s)")
            else:
                print(f"⚠️  {label_start} ➝ {label_end}: {duration:.1f}s (no expected duration)")

    print('############## PRINTING PHASE EVENTS BELOW ##############')
    #print(phase_events)

    print("Phase Intervals:")
    #print(json.dumps(phase_intervals, indent=4))

    return raw, phase_intervals

def choose_polarity_by_width(x_smooth, fs, min_width_s=0.25, min_dist_s=0.50):
    """
    Choose polarity so that expiration peaks (maxima) are broader on average.
    Returns +1 or -1.
    """
    x_smooth = np.asarray(x_smooth, float)
    min_width = int(max(1, round(min_width_s * fs)))
    min_dist  = int(max(1, round(min_dist_s  * fs)))

    # maxima on x
    p1, props1 = find_peaks(x_smooth,  width=min_width, distance=min_dist)
    # maxima on -x (i.e., minima on x)
    p2, props2 = find_peaks(-x_smooth, width=min_width, distance=min_dist)

    w1 = np.median(props1["widths"]) if (p1.size and "widths" in props1 and len(props1["widths"])) else -np.inf
    w2 = np.median(props2["widths"]) if (p2.size and "widths" in props2 and len(props2["widths"])) else -np.inf

    # If both fail (very flat/noisy), default to +1
    if not np.isfinite(w1) and not np.isfinite(w2):
        return +1.0
    return +1.0 if w1 >= w2 else -1.0

def _nan_fill_1d(x):
    """Linear-interpolate NaNs; edge NaNs are forward/back-filled."""
    x = np.asarray(x, dtype=float)
    if x.size == 0:
        return x
    nans = ~np.isfinite(x)
    if not nans.any():
        return x
    idx = np.arange(x.size)
    good = np.isfinite(x)
    if good.sum() < 2:
        # all/mostly NaN: return zeros to avoid crashing; will QC-fail later
        return np.zeros_like(x)
    x[nans] = np.interp(idx[nans], idx[good], x[good])
    return x

def _rolling_robust_z(x, win_samp: int):
    """
    Rolling robust z-score using median and MAD (scaled).
    Much less sensitive to amplitude bursts.
    """
    x = np.asarray(x, dtype=float)
    s = pd.Series(x)

    med = s.rolling(win_samp, center=True, min_periods=max(5, win_samp // 5)).median()

    # MAD = median(|x - med|)
    mad = (s - med).abs().rolling(win_samp, center=True, min_periods=max(5, win_samp // 5)).median()

    # scale MAD to std-equivalent (~1.4826)
    scale = 1.4826 * mad.to_numpy(dtype=float)
    med = med.to_numpy(dtype=float)

    # floor the scale to prevent huge z in flat segments
    finite_scale = np.isfinite(scale)
    if finite_scale.any():
        floor = 0.30 * np.nanmedian(scale[finite_scale])   # tune 0.15–0.30
    else:
        floor = 1.0
    scale = np.where(np.isfinite(scale), np.maximum(scale, floor), floor)

    z = (x - med) / (scale + 1e-12)

    # fill edges
    finite = np.isfinite(z)
    if finite.any():
        z[~finite] = np.nanmedian(z[finite])
    else:
        z[:] = 0.0

    return z, scale

def local_ptp(x, fs, center_idx, win_s=12.0):
    """
    Local peak-to-peak amplitude (95-5 percentile) around each peak.
    """
    x = np.asarray(x, dtype=float)
    n = x.size
    half = int((win_s * fs) / 2)
    out = np.zeros(len(center_idx), dtype=float)
    for i, c in enumerate(center_idx):
        a = max(int(c) - half, 0)
        b = min(int(c) + half, n)
        seg = x[a:b]
        if seg.size < 10:
            out[i] = np.nan
        else:
            out[i] = float(np.nanpercentile(seg, 95) - np.nanpercentile(seg, 5))
    return out

def consolidate_peaks_by_refractory(cand_idx, score, refractory_samp):
    """
    Given sorted candidate peak indices and a score per peak,
    enforce that successive kept peaks are at least refractory_samp apart
    by keeping the max-score peak within each refractory cluster.
    """
    cand_idx = np.asarray(cand_idx, dtype=int)
    score = np.asarray(score, dtype=float)
    if cand_idx.size == 0:
        return cand_idx

    order = np.argsort(cand_idx)
    cand_idx = cand_idx[order]
    score = score[order]

    kept = []
    cluster_start = 0

    for i in range(1, cand_idx.size):
        if cand_idx[i] - cand_idx[cluster_start] < refractory_samp:
            continue
        # close previous cluster
        j = cluster_start + int(np.argmax(score[cluster_start:i]))
        kept.append(cand_idx[j])
        cluster_start = i

    # last cluster
    j = cluster_start + int(np.argmax(score[cluster_start:]))
    kept.append(cand_idx[j])

    return np.asarray(kept, dtype=int)

def consolidate_peaks_by_refractory_with_labels(cand_idx, score, refractory_samp, *,
                                               prune_reason="exp_pruned_nested_in_lobe",
                                               keep_reason="exp_kept_cluster_best"):
    """
    Like consolidate_peaks_by_refractory, but also returns a per-candidate labeling DF.
    """
    cand_idx = np.asarray(cand_idx, dtype=int)
    score = np.asarray(score, dtype=float)

    if cand_idx.size == 0:
        return cand_idx, pd.DataFrame(columns=["peak_type","samp","valid","invalid_reason","score","note","cluster_id"])

    order = np.argsort(cand_idx)
    cand_idx = cand_idx[order]
    score = score[order]

    kept = []
    rows = []
    cluster_id = 0
    cluster_start = 0

    def _close_cluster(a, b, cid):
        # cluster candidates are [a:b) in cand_idx/score
        j_local = int(np.argmax(score[a:b]))
        j = a + j_local
        winner = int(cand_idx[j])
        kept.append(winner)

        for k in range(a, b):
            samp = int(cand_idx[k])
            sc = float(score[k])
            is_win = (k == j)
            rows.append({
                "peak_type": "exp",
                "samp": samp,
                "valid": bool(is_win),
                "invalid_reason": "" if is_win else prune_reason,
                "score": sc,
                "note": keep_reason if is_win else "",
                "cluster_id": int(cid),
            })

    for i in range(1, cand_idx.size):
        # still same cluster if within refractory window from cluster_start anchor
        if cand_idx[i] - cand_idx[cluster_start] < refractory_samp:
            continue
        _close_cluster(cluster_start, i, cluster_id)
        cluster_id += 1
        cluster_start = i

    # last cluster
    _close_cluster(cluster_start, cand_idx.size, cluster_id)

    kept = np.asarray(kept, dtype=int)
    df = pd.DataFrame(rows).sort_values("samp", ignore_index=True)
    return kept, df

def estimate_breath_freq_hz(x, fs, band=(0.05, 0.8)):
    """
    Estimate dominant breathing frequency in Hz from Welch PSD.
    Returns fallback 0.25 Hz (~15 bpm) if unclear.
    """
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if x.size < int(fs * 10):
        return 0.25

    f, Pxx = welch(x, fs=fs, nperseg=min(len(x), int(fs * 30)), detrend="constant")
    m = (f >= band[0]) & (f <= band[1])
    if not np.any(m):
        return 0.25
    f0 = float(f[m][np.argmax(Pxx[m])])
    if not np.isfinite(f0) or f0 <= 0:
        return 0.25
    return f0

def _butter_bandpass_filtfilt(x, fs, low, high, order=4):
    """Zero-phase Butterworth bandpass using SOS (stable)."""
    x = np.asarray(x, dtype=float)
    if x.size == 0:
        return x

    x = _nan_fill_1d(x)

    # safe demean (no nanmean warnings)
    xf = x[np.isfinite(x)]
    m = float(np.mean(xf)) if xf.size else 0.0
    x = x - m

    # If flat or too short, return as-is (don’t create NaNs)
    if (not np.isfinite(x).all()) or (x.size < int(fs * 3)) or (np.std(xf) < 1e-10):
        return x

    nyq = 0.5 * fs
    lowc = max(low / nyq, 1e-6)
    highc = min(high / nyq, 0.999999)
    if not (lowc < highc):
        return x

    sos = butter(order, [lowc, highc], btype="bandpass", output="sos")
    y = sosfiltfilt(sos, x)

    # If filter produced junk, return original demeaned signal
    if (not np.isfinite(y).all()) or (np.std(y[np.isfinite(y)]) < 1e-10):
        return x
    return y

def _resp_quality_score(resp_filt, fs, band=(0.05, 0.8)):

    x = np.asarray(resp_filt, dtype=float)
    finite = np.isfinite(x)

    if finite.sum() < int(fs * 5):
        return -1000.0

    x = x[finite]
    x = x - np.mean(x)

    std = np.std(x)
    if not np.isfinite(std) or std < 1e-10:
        return -1000.0

    # Estimate dominant breathing frequency
    f0 = estimate_breath_freq_hz(x, fs, band=band)

    # Penalize if dominant frequency outside band
    if not (band[0] <= f0 <= band[1]):
        freq_score = 0.2
    else:
        freq_score = 1.0

    # Count peaks
    min_dist = int(0.5 * fs)
    peaks, _ = find_peaks(x, distance=min_dist, prominence=0.2 * std)
    peak_rate = len(peaks) / (len(x) / fs / 60.0 + 1e-12)

    if peak_rate < 2 or peak_rate > 40:
        rate_score = 0.5
    else:
        rate_score = 1.0

    return float(freq_score * rate_score * std)

def choose_best_resp_channel(resp_chest, resp_abdomen, fs, band=(0.05, 0.8), order=4):
    """
    Filter both signals in 0.05–0.8 Hz and return the best one (plus metadata).
    """
    chest_raw = _nan_fill_1d(np.asarray(resp_chest, dtype=float))
    abd_raw   = _nan_fill_1d(np.asarray(resp_abdomen, dtype=float))

    chest_raw = chest_raw - np.mean(chest_raw)
    abd_raw   = abd_raw - np.mean(abd_raw)

    raw_std_chest = float(np.std(chest_raw))
    raw_std_abd   = float(np.std(abd_raw))

    # First try: requested band
    chest_f = _butter_bandpass_filtfilt(chest_raw, fs, band[0], band[1], order=order)
    abd_f   = _butter_bandpass_filtfilt(abd_raw,   fs, band[0], band[1], order=order)

    s_chest = _resp_quality_score(chest_f, fs, band=band)
    s_abd   = _resp_quality_score(abd_f, fs, band=band)

    # If both -inf, retry with a wider band (often rescues slow belts / drift-heavy recordings)
    used_band = band
    fallback = None

    if not np.isfinite(s_chest) and not np.isfinite(s_abd):
        chest_f2 = _butter_bandpass_filtfilt(chest_raw, fs, used_band[0], used_band[1], order=order)
        abd_f2   = _butter_bandpass_filtfilt(abd_raw,   fs, used_band[0], used_band[1], order=order)
        s_chest2 = _resp_quality_score(chest_f2, fs, band=band)
        s_abd2   = _resp_quality_score(abd_f2,   fs, band=band)

        if np.isfinite(s_chest2) or np.isfinite(s_abd2):
            chest_f, abd_f, s_chest, s_abd = chest_f2, abd_f2, s_chest2, s_abd2
            fallback = "widened_band"
        else:
            # Final fallback: use raw (demeaned) with a light moving-average smoothing later
            fallback = "raw_demeaned"
            # pick by raw variability
            if raw_std_abd > raw_std_chest:
                return abd_raw, {
                    "chosen": "RESP2_abdomen",
                    "score_chest": float(s_chest),
                    "score_abdomen": float(s_abd),
                    "raw_std_chest": raw_std_chest,
                    "raw_std_abdomen": raw_std_abd,
                    "band_used": None,
                    "fallback": fallback
                }
            else:
                return chest_raw, {
                    "chosen": "RESP1_chest",
                    "score_chest": float(s_chest),
                    "score_abdomen": float(s_abd),
                    "raw_std_chest": raw_std_chest,
                    "raw_std_abdomen": raw_std_abd,
                    "band_used": None,
                    "fallback": fallback
                }

    # Normal selection (filtered)
    if s_abd > s_chest:
        chosen = abd_f
        meta = {"chosen": "RESP2_abdomen", "score_chest": s_chest, "score_abdomen": s_abd}
    else:
        chosen = chest_f
        meta = {"chosen": "RESP1_chest", "score_chest": s_chest, "score_abdomen": s_abd}

    meta.update({
        "raw_std_chest": raw_std_chest,
        "raw_std_abdomen": raw_std_abd,
        "band_used": used_band,
        "fallback": fallback
    })
    return chosen, meta

def _bandpass_ecg(ecg, fs, low=0.5, high=40.0, order=4):
    """ECG bandpass for R-peak detection (baseline wander removal + anti-noise)."""
    return _butter_bandpass_filtfilt(ecg, fs, low, high, order=order)

def compute_resp_phase_peaks(resp_signal, fs):
    """
    Resp phase (robust, amplitude-domain peak detection):
      - Detect expiration peaks on resp_smooth (NOT on z), which prevents "z blow-up" on flat plateaus.
      - Use rolling robust-z ONLY for the trapezoid/inspiration onset logic.
      - Handles polarity by trying both resp_smooth and -resp_smooth and choosing the better set.

    Returns:
      phase_hilb, phase_trap, exp_onsets, insp_onsets
    """
    resp_signal = np.asarray(resp_signal, dtype=float)
    Nsig = resp_signal.size
    if Nsig < int(5 * fs):
        phase_trap = np.full(Nsig, np.nan, dtype=float)
        return None, phase_trap, np.array([], dtype=int), np.array([], dtype=float), None, np.array([], dtype=int)

    # ----------------------------
    # 1) smoothing (slightly stronger than before, but not too strong)
    # ----------------------------
    win_sm = max(int(0.35 * fs), 1)
    resp_smooth = np.convolve(resp_signal, np.ones(win_sm) / win_sm, mode="same")
    
    # ----------------------------
    # 1b) LOCK POLARITY (Rule A) BEFORE ANY FURTHER PROCESSING
    # ----------------------------
    polarity_sign = choose_polarity_by_width(resp_smooth, fs, min_width_s=0.25, min_dist_s=0.50)
    print("Chosen polarity sign for respiration signal:", polarity_sign)
    print("********************************************************************")

    resp_signal = polarity_sign * resp_signal
    resp_smooth = polarity_sign * resp_smooth

    # ----------------------------
    # 2) rolling robust z (for insp onset / trapezoid only)
    #    + scale-floor to avoid z blow-up (applied via rescaling z)
    # ----------------------------
    win_z = max(int(8 * fs), int(5 * fs))
    zr0, scale0 = _rolling_robust_z(resp_smooth, win_z)

    # floor the rolling scale and attenuate z accordingly
    finite_scale = np.isfinite(scale0)
    if finite_scale.any():
        floor = 0.30 * float(np.nanmedian(scale0[finite_scale]))  # tune 0.20–0.40 if needed
    else:
        floor = 1.0
    scale = np.where(np.isfinite(scale0), np.maximum(scale0, floor), floor)
    zr = zr0 * (scale0 / (scale + 1e-12))  # attenuate z where scale was floored
    zr[~np.isfinite(zr)] = 0.0

    der = np.diff(zr, prepend=zr[0])
    der_smooth = np.convolve(der, np.ones(win_sm) / win_sm, mode="same")

    # ----------------------------
    # helper: robust period ignoring bursty short diffs
    # ----------------------------
    def _robust_period_from_candidates(cand, short_diff_s=0.45, long_diff_s=8.0):
        cand = np.asarray(cand, dtype=int)
        if cand.size < 3:
            return int(2.0 * fs)
        d = np.diff(np.sort(cand)).astype(float)
        d = d[(d >= short_diff_s * fs) & (d <= long_diff_s * fs)]
        if d.size == 0:
            return int(2.0 * fs)
        return int(np.median(d))

    # ----------------------------
    # Peak detection in amplitude domain (key change)
    # ----------------------------
    def _detect_exp_peaks_amp(x_smooth):
        """
        Returns (exp_onsets, score_prominence, qc_meta)
        """
        x_smooth = np.asarray(x_smooth, dtype=float)

        # Noise proxy (robust)
        dx = np.diff(x_smooth)
        noise = 1.4826 * float(np.nanmedian(np.abs(dx[np.isfinite(dx)]))) if dx.size else float(np.nanstd(x_smooth))
        if not np.isfinite(noise) or noise < 1e-12:
            noise = float(np.nanstd(x_smooth) + 1e-12)

        # Candidate constraints
        min_dist0  = int(0.30 * fs)   # initial, permissive
        min_width0 = int(0.35 * fs)   # initial, permissive
        #min_dist = int(0.25 * fs)           # permissive; consolidation enforces one-per-breath
        #min_width = int(0.25 * fs)          # width kills many "burst/ringing" peaks

        # Prominence for candidate stage in RAW units (not z)
        prom_abs = max(3 * noise, 1e-6)   # tune 2.0–4.0*noise if needed

        cand, props = find_peaks(
            x_smooth,
            distance=min_dist0,
            width=min_width0,
            prominence=prom_abs
        )
        cand = np.asarray(cand, dtype=int)
        if cand.size == 0:
            return np.array([], dtype=int), np.array([], dtype=float), {"noise": noise, "prom_abs": prom_abs}, pd.DataFrame(
                columns=["peak_type","samp","valid","invalid_reason","score","note","cluster_id"]
            )

        raw_prom = np.asarray(props.get("prominences", np.zeros(cand.size, dtype=float)), dtype=float)

        # Local ptp gate (use shorter window to avoid inflation by big distant events)
        ptp = local_ptp(x_smooth, fs, cand, win_s=6.0)

        # Main amplitude gate: relative OR absolute (prevents losing real low breaths when ptp is inflated)
        min_frac = 0.10                     # tune 0.08–0.14
        min_abs_prom = 2.0 * noise          # tune 1.5–3.0*noise

        thr = np.maximum(min_abs_prom, min_frac * ptp)
        keep = np.isfinite(ptp) & np.isfinite(raw_prom) & (raw_prom >= (thr + 1e-12))

        cand = cand[keep]
        raw_prom = raw_prom[keep]
        if cand.size == 0:
            return np.array([], dtype=int), np.array([], dtype=float), {"noise": noise, "prom_abs": prom_abs}, pd.DataFrame(
                columns=["peak_type","samp","valid","invalid_reason","score","note","cluster_id"]
            )

        # Consolidation window derived from robust period (NOT from median(diff(cand)) polluted by bursts)
        period = _robust_period_from_candidates(cand, short_diff_s=0.45, long_diff_s=8.0)
        period_s = period / fs
        min_dist  = int(max(0.8 * fs, 0.30 * period_s * fs))
        min_width = int(max(0.6 * fs, 0.25 * period_s * fs))

        # IMPORTANT: keep this moderate so you don't merge real adjacent breaths
        refrac_period_frac = 0.4           # tune 0.55–0.75
        refrac_floor_s = 0.9               # tune 0.40–0.80
        refractory = int(max(refrac_period_frac * period, refrac_floor_s * fs))

        '''
        exp = consolidate_peaks_by_refractory(cand, raw_prom, refractory)
        xp = np.asarray(exp, dtype=int)

        meta = {
            "noise": noise,
            "prom_abs": prom_abs,
            "min_frac": min_frac,
            "min_abs_prom": min_abs_prom,
            "min_width_s": min_width / fs,
            "refractory_s": refractory / fs,
            "period_s": period / fs,
        }
        return exp, raw_prom, meta
        '''

        exp, exp_df = consolidate_peaks_by_refractory_with_labels(
            cand, raw_prom, refractory,
            prune_reason="exp_pruned_nested_in_lobe",
            keep_reason="exp_kept_best_in_refractory_cluster",
        )
        exp = np.asarray(exp, dtype=int)

        meta = {
            "noise": noise,
            "prom_abs": prom_abs,
            "min_frac": min_frac,
            "min_abs_prom": min_abs_prom,
            "min_width_s": min_width / fs,
            "refractory_s": refractory / fs,
            "period_s": period / fs,
        }
        return exp, raw_prom, meta, exp_df

    # now detect only once
    exp_onsets, prom, chosen_meta, exp_peaks_df  = _detect_exp_peaks_amp(resp_smooth)

    zr_use = zr
    der_use = der_smooth
    resp_smooth_use = resp_smooth

    exp_onsets = np.asarray(exp_onsets, dtype=int)
    exp_onsets = exp_onsets[(exp_onsets >= 0) & (exp_onsets < Nsig)]

    # Final guard
    if exp_onsets.size == 0:
        phase_trap = np.full(Nsig, np.nan, dtype=float)
        return None, phase_trap, np.array([], dtype=int), np.array([], dtype=float), None, pd.DataFrame(
                columns=["peak_type","samp","valid","invalid_reason","score","note","cluster_id"]
            )

    # ----------------------------
    # Inspiration onsets via trapezoid method (uses zr_use/der_use)
    # ----------------------------
    insp_onsets = np.full(exp_onsets.shape, np.nan, dtype=float)

    for i in range(1, len(exp_onsets)):
        e_cur = int(exp_onsets[i])
        e_prev = int(exp_onsets[i - 1])
        cycle_len = e_cur - e_prev
        if cycle_len < 3:
            continue

        wb = int(e_cur - 0.7 * cycle_len)
        wb = max(wb, 0)

        segment = der_use[wb:e_cur]
        if segment.size == 0:
            continue

        xm_rel = int(np.argmax(segment))
        xm = wb + xm_rel
        ym = zr_use[xm]
        xr = wb
        width = xm - xr
        if width < 3:
            continue

        areas, xis = [], []
        for kk in range(1, width - 1):
            xi = xm - kk
            yi = zr_use[xi]
            if yi > ym:
                break
            area = abs(0.5 * (ym - yi) * (2 * xr - xi - xm))
            areas.append(area)
            xis.append(xi)

        if areas:
            insp_onsets[i] = xis[int(np.argmax(areas))]

    # ----------------------------
    # Build phase_trap (0→2π)
    # ----------------------------
    phase_trap = np.full(Nsig, np.nan, dtype=float)

    for i in range(len(exp_onsets) - 1):
        si, se, sn = insp_onsets[i], exp_onsets[i], insp_onsets[i + 1]
        if np.isnan(si) or np.isnan(sn):
            continue

        si, se, sn = int(si), int(se), int(sn)
        if se <= si or sn <= se:
            continue

        t1 = np.arange(si, se)
        phase_trap[t1] = np.pi * (t1 - si) / (se - si)

        t2 = np.arange(se, sn)
        phase_trap[t2] = np.pi + np.pi * (t2 - se) / (sn - se)

    # Hilbert phase (optional comparison) on the chosen polarity
    analytic = hilbert(resp_smooth_use)
    phase_hilb = np.angle(analytic)

    # (Optional) uncomment for quick debug prints
    # print(f"[resp] polarity={chosen_pol} peaks={len(exp_onsets)} meta={chosen_meta}")

    return phase_hilb, phase_trap, exp_onsets, insp_onsets, polarity_sign, exp_peaks_df, resp_smooth_use

def compute_resp_peaks_for_one_raw(raw, fif_path, sfreq, resp_filter_band, resp_filter_order=4):
    """Compute chosen resp + peaks + phase for ONE raw and return plot-ready data."""
    resp_chest = raw.get_data(picks="RESP1")[0]
    resp_abdomen = raw.get_data(picks="RESP2")[0]

    resp_signal, resp_meta = choose_best_resp_channel(
        resp_chest, resp_abdomen, fs=sfreq, band = resp_filter_band, order=resp_filter_order
    )

    phase_hilb, phase_trap, exp_onsets, insp_onsets, polarity_sign, exp_peaks_df, resp_smooth_use = compute_resp_phase_peaks(resp_signal, sfreq)
    print(f"Resp peaks: exp={len(exp_onsets)}, insp_finite={np.isfinite(insp_onsets).sum()}, "
      f"phase_finite_frac={np.isfinite(phase_trap).mean():.3f}")

    return {
        "fif_path": fif_path,
        "fs": sfreq,
        "resp_signal": resp_smooth_use,
        "phase_trap": phase_trap,
        "exp_onsets": np.asarray(exp_onsets, dtype=int),
        "insp_onsets": np.asarray(insp_onsets, dtype=float),
        "resp_meta": resp_meta,
        "polarity_sign": polarity_sign,
        "exp_peaks_df": exp_peaks_df,
    }

def prune_peaks_one_per_cycle(
    signal: np.ndarray,
    peaks: np.ndarray,
    cycle_bounds: np.ndarray,
    *,
    score="prominence",          # "amplitude" or "prominence"
    prom: np.ndarray,
    rel_keep: float = 0.0,       # keep additional peaks only if >= rel_keep*best (usually 0)
    min_sep_s: float,
    sfreq: float,
):
    """
    Keep only the best peak inside each [cycle_bounds[i], cycle_bounds[i+1]) interval.
    - cycle_bounds: e.g., expiratory trough indices (sorted).
    - peaks: initial detected maxima indices (sorted).
    - score: choose winner by amplitude or by provided prominence array.
    - rel_keep: if >0, allows multiple peaks if they are close to best (generally keep 0).
    - min_sep_s: optional extra refractory pass after cycle pruning.
    """
    peaks = np.asarray(peaks, dtype=int)
    bounds = np.asarray(cycle_bounds, dtype=int)
    if peaks.size == 0 or bounds.size < 2:
        return peaks

    # Assign peaks to cycle intervals
    kept = []
    for i in range(bounds.size - 1):
        a, b = bounds[i], bounds[i + 1]
        in_bin = peaks[(peaks >= a) & (peaks < b)]
        if in_bin.size == 0:
            continue

        if score == "prominence":
            if prom is None:
                raise ValueError("prom must be provided when score='prominence'")
            s = prom[np.searchsorted(peaks, in_bin)]
        else:  # amplitude
            s = signal[in_bin]

        best_j = int(np.argmax(s))
        best_peak = int(in_bin[best_j])
        best_score = float(s[best_j])

        # Usually keep ONLY best
        kept.append(best_peak)

        # Optionally keep other “nearly as good” peaks (normally OFF)
        if rel_keep > 0:
            for p, sc in zip(in_bin, s):
                if p != best_peak and sc >= rel_keep * best_score:
                    kept.append(int(p))

    kept = np.unique(np.array(kept, dtype=int))

    # Optional final refractory cleanup: if two kept peaks are too close, keep the better one
    if min_sep_s is not None:
        if sfreq is None:
            raise ValueError("sfreq required when min_sep_s is set")
        min_sep = int(round(min_sep_s * sfreq))
        if kept.size >= 2:
            kept = _refractory_prune(signal, kept, min_sep)

    return kept

def _refractory_prune(signal: np.ndarray, peaks: np.ndarray, min_sep: int):
    """If peaks closer than min_sep, keep only the larger-amplitude one."""
    peaks = np.sort(np.asarray(peaks, dtype=int))
    out = [int(peaks[0])]
    for p in peaks[1:]:
        if p - out[-1] < min_sep:
            # conflict: keep higher amplitude
            if signal[p] > signal[out[-1]]:
                out[-1] = int(p)
        else:
            out.append(int(p))
    return np.array(out, dtype=int)

def resp_cycle_qc(resp_signal, resp_smooth, zr, der_smooth, fs, exp_onsets, insp_onsets, phase_trap):
    """
    Build per-cycle QC based on exp_onsets and insp_onsets returned by compute_resp_phase_peaks().

    Adds:
      - median_cycle_s
      - min_interval_s = max(1.2, 0.35 * median_cycle_s)
      - too_close cycle flag
      - invalid_reason for each cycle
      - valid_lenient / valid_strict

    Notes:
      - We do NOT change peak detection. We only QC cycles and later map QC to peaks.
    """
    exp_onsets = np.asarray(exp_onsets, dtype=int)
    insp_onsets = np.asarray(insp_onsets, dtype=float)  # contains NaNs

    N = len(resp_signal)

    rows = []
    if exp_onsets.size < 2:
        summary = {
            "n_samples": int(N),
            "n_exp_peaks": int(exp_onsets.size),
            "n_insp_finite": int(np.isfinite(insp_onsets).sum()),
            "n_cycles": 0,
            "median_cycle_s": np.nan,
            "min_interval_s": np.nan,
            "phase_trap_finite_frac": float(np.isfinite(phase_trap).mean()) if phase_trap is not None else 0.0,
            "status": "fail_insufficient_exp_peaks",
        }
        return pd.DataFrame(rows), summary

    # -----------------------------
    # Global robust cycle stats
    # -----------------------------
    exp_diff_s = np.diff(exp_onsets) / float(fs)
    # robust median (ignore absurdly tiny/huge that are almost surely artifacts)
    good = (exp_diff_s >= 0.6) & (exp_diff_s <= 20.0)
    if np.any(good):
        median_cycle_s = float(np.median(exp_diff_s[good]))
    else:
        median_cycle_s = float(np.median(exp_diff_s)) if exp_diff_s.size else np.nan

    # Your requested rule (with safety if median_cycle_s is NaN)
    if np.isfinite(median_cycle_s):
        min_interval_s = float(max(1.2, 0.35 * median_cycle_s))
    else:
        min_interval_s = 1.2

    # Additional sanity bounds (optional but recommended)
    min_cycle_s = 0.8
    max_cycle_s = 20.0

    # global amplitude reference
    global_pp = float(np.nanpercentile(resp_smooth, 95) - np.nanpercentile(resp_smooth, 5) + 1e-12)

    for i in range(exp_onsets.size - 1):
        e0 = int(exp_onsets[i])
        e1 = int(exp_onsets[i + 1])
        if e1 <= e0 + 3:
            continue

        cyc_s = float((e1 - e0) / float(fs))

        # expected insp onset roughly within cycle
        si = insp_onsets[i] if i < len(insp_onsets) else np.nan
        sn = insp_onsets[i + 1] if (i + 1) < len(insp_onsets) else np.nan

        seg = slice(e0, e1)

        # per-cycle features (safe)
        amp_pp = float(np.nanpercentile(resp_smooth[seg], 95) - np.nanpercentile(resp_smooth[seg], 5))
        zr_std = float(np.nanstd(zr[seg])) if zr is not None else np.nan
        der_std = float(np.nanstd(der_smooth[seg])) if der_smooth is not None else np.nan
        amp_rel = float(amp_pp / global_pp)

        # phase coverage inside this cycle
        if phase_trap is not None:
            ph = phase_trap[seg]
            ph_finite_frac = float(np.isfinite(ph).mean()) if ph.size else 0.0
        else:
            ph_finite_frac = 0.0

        # -----------------------------
        # Rules
        # -----------------------------
        has_insp = bool(np.isfinite(si) and (e0 < int(si) < e1))
        cyc_len_ok = bool(min_cycle_s <= cyc_s <= max_cycle_s)
        too_close = bool(cyc_s < min_interval_s)

        amp_ok = bool(np.isfinite(amp_pp) and amp_pp > 1e-6)
        der_ok = bool(np.isfinite(der_std) and der_std > 1e-6)

        weak_cycle = bool(np.isfinite(amp_rel) and (amp_rel < 0.10))

        # Lenient: basic plausibility + NOT too close
        valid_lenient = bool(cyc_len_ok and amp_ok and der_ok and (not too_close))

        # Strict: adds insp, phase coverage, not weak, not too close
        valid_strict = bool(
            has_insp and cyc_len_ok and amp_ok and der_ok and
            (ph_finite_frac > 0.50) and (not weak_cycle) and (not too_close)
        )

        # -----------------------------
        # Reason (cycle-level)
        # Priority order matters: we want the most interpretable "primary" failure.
        # -----------------------------
        reason = ""
        if not cyc_len_ok:
            reason = "cycle_len_out_of_range"
        elif too_close:
            reason = "too_close"
        elif not amp_ok:
            reason = "flat_or_low_amp"
        elif not der_ok:
            reason = "flat_derivative"
        elif not has_insp:
            reason = "no_insp"
        elif ph_finite_frac <= 0.50:
            reason = "low_phase_coverage"
        elif weak_cycle:
            reason = "weak_cycle"

        rows.append({
            "cycle_idx": int(i + 1),         # 1-based; cycle i is exp[i] -> exp[i+1]
            "exp0_samp": e0,
            "exp1_samp": e1,
            "exp0_time_s": float(e0 / fs),
            "exp1_time_s": float(e1 / fs),
            "cycle_len_s": cyc_s,

            "insp_samp": (int(si) if np.isfinite(si) else -1),
            "insp_time_s": (float(si / fs) if np.isfinite(si) else np.nan),

            "median_cycle_s": float(median_cycle_s) if np.isfinite(median_cycle_s) else np.nan,
            "min_interval_s": float(min_interval_s),

            "amp_pp": amp_pp,
            "amp_rel": amp_rel,
            "zr_std": zr_std,
            "der_std": der_std,
            "phase_finite_frac": float(ph_finite_frac),

            "has_insp": has_insp,
            "cycle_len_ok": cyc_len_ok,
            "too_close": too_close,
            "weak_cycle": weak_cycle,

            "valid": valid_strict,
            "valid_lenient": valid_lenient,

            "invalid_reason": reason,
        })

    cyc_df = pd.DataFrame(rows)

    n_cycles = int(len(cyc_df))
    n_valid = int(cyc_df["valid"].sum()) if n_cycles else 0

    summary = {
        "n_samples": int(N),
        "n_exp_peaks": int(exp_onsets.size),
        "n_insp_finite": int(np.isfinite(insp_onsets).sum()),
        "n_cycles": n_cycles,
        "valid_cycles": n_valid,
        "valid_cycle_frac": float(n_valid / n_cycles) if n_cycles else 0.0,
        "median_cycle_s": float(cyc_df["cycle_len_s"].median()) if n_cycles else np.nan,
        "min_interval_s": float(min_interval_s),
        "phase_trap_finite_frac": float(np.isfinite(phase_trap).mean()) if phase_trap is not None else 0.0,
        "status": "ok" if (n_cycles >= 3 and (n_valid / max(n_cycles, 1)) >= 0.5) else "warn_low_valid_cycles",
    }
    return cyc_df, summary

def exp_peak_validity_from_cycles(exp_onsets, fs, cyc_df, use_lenient=True):
    """
    Map cycle validity + reason to exp peaks.

    Convention:
      - cycle i (cycle_idx==i) corresponds to exp interval exp[i-1] -> exp[i]
      - We assign cycle i validity to the ENDING peak exp_onsets[i]
      - exp_onsets[0] has no preceding cycle -> unknown/False

    Adds peak-level reasons:
      - unknown_or_first_peak
      - invalid_cycle:<cycle_reason>
      - exp_too_close (more specific alias when cycle_reason == "too_close")
    """
    exp_onsets = np.asarray(exp_onsets, dtype=int)
    exp_t = exp_onsets / float(fs)

    valid = np.zeros(exp_t.shape, dtype=bool)
    reason = np.array(["unknown_or_first_peak"] * exp_t.size, dtype=object)

    if exp_t.size < 2 or cyc_df is None or len(cyc_df) == 0:
        return exp_t, valid, reason

    valid_col = "valid_lenient" if (use_lenient and "valid_lenient" in cyc_df.columns) else "valid"
    cyc_valid = cyc_df[valid_col].astype(bool).to_numpy()
    cyc_idx = cyc_df["cycle_idx"].astype(int).to_numpy()

    cyc_reason = None
    if "invalid_reason" in cyc_df.columns:
        cyc_reason = cyc_df["invalid_reason"].astype(str).to_numpy()

    for j, ci in enumerate(cyc_idx):
        k = int(ci)  # ending exp peak index
        if 0 <= k < valid.size:
            ok = bool(cyc_valid[j])
            valid[k] = ok
            if ok:
                reason[k] = ""
            else:
                r = cyc_reason[j] if cyc_reason is not None else "invalid_cycle"
                # make "too_close" a first-class peak reason
                if r == "too_close":
                    reason[k] = "exp_too_close"
                else:
                    reason[k] = f"invalid_cycle:{r}" if r else "invalid_cycle"

    # exp_onsets[0] stays unknown/False
    return exp_t, valid, reason

def _stem_from_fif(fif_path: str) -> str:
    """
    Consistent filename stem.
    """
    bn = os.path.basename(fif_path)
    # keep your convention but be robust
    if bn.endswith(".fif"):
        bn = bn[:-4]
    return bn.replace("_fd", "")

def run_resp_qc_and_save(resp_signal, fs, fif_path, phase_trap, exp_onsets, insp_onsets, out_dir):
    """
    Per-FIF respiration QC:
      - cycles CSV
      - summary JSON
    Saved into the already-existing top-level sai_pai_rpeaks folder (NOT inside numbered folders).
    """
    stem = _stem_from_fif(fif_path)

    # Reconstruct intermediate signals consistent with compute_resp_phase_peaks()
    win_sm = max(int(0.25 * fs), 1)
    resp_signal = np.asarray(resp_signal, dtype=float)

    resp_smooth = np.convolve(resp_signal, np.ones(win_sm) / win_sm, mode="same")
    zr = (resp_smooth - np.mean(resp_smooth)) / (np.std(resp_smooth) + 1e-12)
    der = np.diff(zr, prepend=zr[0])
    der_smooth = np.convolve(der, np.ones(win_sm) / win_sm, mode="same")

    # Cycle QC table + summary
    cyc_df, summary = resp_cycle_qc(
        resp_signal=resp_signal,
        resp_smooth=resp_smooth,
        zr=zr,
        der_smooth=der_smooth,
        fs=fs,
        exp_onsets=exp_onsets,
        insp_onsets=insp_onsets,
        phase_trap=phase_trap
    )

    # Write outputs
    cycles_csv = os.path.join(out_dir, f"{stem}_resp_qc_cycles.csv")
    summary_json = os.path.join(out_dir, f"{stem}_resp_qc_summary.json")

    cyc_df.to_csv(cycles_csv, index=False)
    with open(summary_json, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    return {
        "out_dir": out_dir,
        "cycles_csv": cycles_csv,
        "summary_json": summary_json,
        "summary": summary,
        "cycles_df": cyc_df,  # handy for mapping cycle validity onto rpeaks immediately
    }

def qc_csv_path_for_fif(fif_path: str, sai_pai_dir: str, signal_type: str) -> str:
    """
    Your earlier naming: basename(fif).replace("_fd.fif","_rpeaks_qc.csv")
    Falls back to replacing ".fif" if needed.
    """
    base = os.path.basename(fif_path)
    rpeak_qc_name = base.replace("_fd.fif", "_rpeaks_qc.csv")
    resp_qc_name = base.replace("_fd.fif", "_resp_qc_cycles.csv")
    
    qc_name = "rpeaks"
    if signal_type == "rpeaks":
        qc_name = rpeak_qc_name
    elif signal_type == "resp":
        qc_name = resp_qc_name
    return os.path.join(sai_pai_dir, qc_name)

def _phase_for_time(t_s: float, phase_intervals: dict) -> str:
    for ph, (st, et) in phase_intervals.items():
        if st <= t_s <= et:
            return ph
    return "Unknown"

def resp_cycles_summary_by_phase(qc_csv_path: str, phase_intervals: dict, phases=PHASES, use_lenient=True):
    """
    qc_csv_path: per-FIF respiratory cycles QC CSV (from run_resp_qc_and_save)
    Returns a flat dict with per-phase aggregates + totals.
    """

    cyc = pd.read_csv(qc_csv_path)
    cyc["insp_in_cycle_time_s"] = cyc["insp_time_s"].shift(-1)

    # validity column (handles your older typo)
    if use_lenient and "valid_lenient" in cyc.columns:
        vcol = "valid_lenient"
    elif use_lenient and "valid_linient" in cyc.columns:
        vcol = "valid_linient"
    elif "valid" in cyc.columns:
        vcol = "valid"
    else:
        raise ValueError(f"No validity column found in {qc_csv_path}")

    # required timing columns
    for c in ["exp0_time_s", "exp1_time_s", "insp_time_s"]:
        if c not in cyc.columns:
            raise ValueError(f"Missing '{c}' in {qc_csv_path}")

    cyc[vcol] = cyc[vcol].astype(bool)

    # durations
    exp0 = cyc["exp0_time_s"].to_numpy(float)
    exp1 = cyc["exp1_time_s"].to_numpy(float)
    insp = cyc["insp_in_cycle_time_s"].to_numpy(float)

    ok = np.isfinite(insp) & (insp > exp0) & (insp < exp1)

    cyc["exhale_s"] = np.where(ok, insp - exp0, np.nan)
    cyc["inhale_s"] = np.where(ok, exp1 - insp, np.nan)

    # invalidate nonsensical durations
    for col in ["cycle_len_s", "exhale_s", "inhale_s"]:
        bad = (~np.isfinite(cyc[col])) | (cyc[col] <= 0)
        cyc.loc[bad, col] = np.nan

    # assign phase using cycle midpoint
    mid = 0.5 * (exp0 + exp1)
    cyc["phase"] = [_phase_for_time(float(t), phase_intervals) for t in mid]

    # keep only requested phases
    cyc = cyc[cyc["phase"].isin(phases)].copy()

    out = {}

    # totals across phases (i.e., cycles that fall into any of rs1..rs8)
    n_total_any = int(len(cyc))
    n_invalid_any = int((~cyc[vcol]).sum()) if n_total_any else 0
    out["cycles_in_any_phase_n"] = n_total_any
    out["invalid_in_any_phase_n"] = n_invalid_any
    out["invalid_in_any_phase_pct"] = (100.0 * n_invalid_any / n_total_any) if n_total_any else np.nan

    # per phase
    for ph in phases:
        sub = cyc[cyc["phase"] == ph]
        n_total = int(len(sub))
        n_valid = int(sub[vcol].sum()) if n_total else 0
        n_invalid = int(n_total - n_valid)
        pct_invalid = (100.0 * n_invalid / n_total) if n_total else np.nan

        # averages on VALID cycles
        sub_valid = sub[sub[vcol]]
        avg_inhale = float(sub_valid["inhale_s"].mean()) if len(sub_valid) else np.nan
        avg_exhale = float(sub_valid["exhale_s"].mean()) if len(sub_valid) else np.nan
        avg_cycle  = float(sub_valid["cycle_len_s"].mean()) if len(sub_valid) else np.nan

        # top invalid reason (if present)
        top_reason = ""
        if "invalid_reason" in sub.columns and n_invalid > 0:
            vr = sub.loc[~sub[vcol], "invalid_reason"].astype(str)
            vr = vr[vr.str.len() > 0]
            if len(vr):
                top_reason = vr.value_counts().idxmax()

        out[f"cycles_{ph}_n"] = n_total
        out[f"valid_{ph}_n"] = n_valid
        out[f"invalid_{ph}_n"] = n_invalid
        out[f"invalid_{ph}_pct"] = pct_invalid

        out[f"avg_inhale_{ph}_s"] = np.round(avg_inhale,2) if np.isfinite(avg_inhale) else np.nan
        out[f"avg_exhale_{ph}_s"] = np.round(avg_exhale,2) if np.isfinite(avg_exhale) else np.nan
        out[f"avg_cycle_{ph}_s"] = np.round(avg_cycle,2) if np.isfinite(avg_cycle) else np.nan

        out[f"top_invalid_reason_{ph}"] = top_reason

    return out

def _mad(x: np.ndarray) -> float:
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if x.size == 0:
        return np.nan
    med = np.median(x)
    return np.median(np.abs(x - med))

def impulse_artifact_mask(
    ecg: np.ndarray,
    sfreq: float,
    *,
    amp_k_mad: float = 10.0,
    diff_k_mad: float = 10.0,
    expand_s: float = 0.01,
    use_diff: bool = True,
    # ---- NEW: QRS suppression + width control (keep defaults unless tuning) ----
    medfilt_win_s: float = 0.16,   # 0.16–0.28: increase if QRS is wide/tall
    max_width_s: float = 0.012,    # 0.008–0.015: impulses are narrow; QRS is wider
    min_sep_s: float = 0.010,      # merge candidates closer than this into one event
) -> np.ndarray:
    """
    Detect impulse-like artifacts while avoiding QRS complexes.

    Strategy:
      1) Suppress QRS using a median-filter baseline:
         base = medfilt(ecg, win)  (win ~ 160–280 ms)
         res  = ecg - base
      2) Detect extreme spikes in residual amplitude (and optionally residual derivative).
      3) Group into events and keep only *very narrow* events (<= max_width_s).
      4) Dilate by +/- expand_s (keep small; big expand will "infect" everything).

    Returns:
      mask (bool, len(ecg)) where True = impulse-artifact samples.
    """
    x = np.asarray(ecg, dtype=float)
    n = x.size
    if n == 0:
        return np.zeros(0, dtype=bool)

    sfreq = float(sfreq)

    # --- 1) Build QRS-suppressed residual via median filter ---
    win = int(round(medfilt_win_s * sfreq))
    if win < 3:
        win = 3
    if win % 2 == 0:
        win += 1  # medfilt requires odd window size

    base = medfilt(x, kernel_size=win)
    res = x - base

    # --- 2) Candidate detection on residual (robust) ---
    medr = np.nanmedian(res)
    madr = _mad(res)
    if not np.isfinite(madr) or madr <= 0:
        cand = np.zeros(n, dtype=bool)
    else:
        cand = np.abs(res - medr) > (amp_k_mad * madr)

    if use_diff:
        dr = np.diff(res, prepend=res[0])
        meddr = np.nanmedian(dr)
        maddr = _mad(dr)
        if np.isfinite(maddr) and maddr > 0:
            cand |= (np.abs(dr - meddr) > (diff_k_mad * maddr))

    if not np.any(cand):
        return np.zeros(n, dtype=bool)

    # --- 3) Group candidates into events (so we can measure width) ---
    idx = np.where(cand)[0]
    min_sep = int(round(min_sep_s * sfreq))
    if min_sep < 1:
        min_sep = 1

    events = []
    start = idx[0]
    prev = idx[0]
    for i in idx[1:]:
        if i - prev <= min_sep:
            prev = i
        else:
            events.append((start, prev))
            start = i
            prev = i
    events.append((start, prev))

    # --- 4) Keep only very narrow events ---
    maxw = int(round(max_width_s * sfreq))
    if maxw < 1:
        maxw = 1

    impulse = np.zeros(n, dtype=bool)
    for a, b in events:
        width = (b - a + 1)
        if width <= maxw:
            impulse[a:b + 1] = True

    if not np.any(impulse):
        return impulse

    # --- 5) Dilate slightly (optional) ---
    hw = int(round(expand_s * sfreq))
    if hw <= 0:
        return impulse

    out = np.zeros(n, dtype=bool)
    ii = np.where(impulse)[0]
    for i in ii:
        a = max(0, i - hw)
        b = min(n, i + hw + 1)
        out[a:b] = True
    return out

def _max_lagged_corr(seg, template, max_lag_s, sfreq):
    """Return max cosine-corr over small lags (±max_lag_s)."""
    max_lag = int(round(max_lag_s * sfreq))
    t0 = template - np.mean(template)
    tnorm = np.linalg.norm(t0) + 1e-12

    best = -np.inf
    for lag in range(-max_lag, max_lag + 1):
        if lag < 0:
            a = seg[-lag:]
            b = t0[:len(a)]
        elif lag > 0:
            a = seg[:-lag]
            b = t0[lag:]
        else:
            a = seg
            b = t0

        a0 = a - np.mean(a)
        anorm = np.linalg.norm(a0) + 1e-12
        c = float(np.dot(a0, b) / (anorm * (np.linalg.norm(b) + 1e-12)))
        if c > best:
            best = c
    return best

def detect_rpeaks_neurokit(
    ecg: np.ndarray,
    sfreq: float,
    *,
    method: str = "neurokit",
    correct_artifacts: bool = False,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Returns:
      ecg_clean (float array)
      rpeaks_samples (int array)
    """
    ecg = np.asarray(ecg, dtype=float)
    sfreq = float(sfreq)

    ecg_clean = nk.ecg_clean(ecg, sampling_rate=sfreq, method=method)
    _, info = nk.ecg_peaks(
        ecg_clean,
        sampling_rate=sfreq,
        method=method,
        correct_artifacts=correct_artifacts,
    )
    rpeaks = np.asarray(info.get("ECG_R_Peaks", []), dtype=int)
    return ecg_clean, rpeaks

def qc_rpeaks_and_save_csv(
    ecg: np.ndarray,
    rpeaks: np.ndarray,
    sfreq: float,
    out_csv_path: str,
    phase_intervals: dict | None = None,
    *,
    # IBI plausibility (applied at end on FINAL kept peaks)
    min_ibi_s: float = 0.30,          # 200 bpm
    max_ibi_s: float = 2.50,          # 24 bpm
    extreme_min_ibi_s: float = 0.25,  # hard-fail region
    extreme_max_ibi_s: float = 3.50,  # hard-fail region

    # FINAL jump check thresholds (applied at end on FINAL kept peaks)
    jump_ratio_warn: float = 1.60,
    jump_ratio_fail: float = 2.20,
    # If True, only invalidate on jump_fail if morphology is also suspicious:
    jump_fail_requires_morphology: bool = True,
    jump_fail_template_corr_thr: float = 0.40,
    jump_fail_promz_thr: float = 1.2,

    # Prominence / noise (morphology)
    prom_win_s: float = 0.10,         # +/- 100 ms local window
    base_win_s: float = 0.50,         # +/- 500 ms baseline/noise window
    exclude_peak_s: float = 0.03,     # exclude +/- 30 ms around peak for noise estimate
    prom_mad_fail_k: float = 6.0,     # file-level threshold: median - k*MAD
    low_prom_fail: bool = False,

    # Template correlation QC
    template_pre_s: float = 0.12,     # -150 ms
    template_post_s: float = 0.18,    # +250 ms
    template_corr_fail: float = 0.6,
    template_min_beats: int = 20,



    # Polarity
    polarity_flip_fail: bool = False, # if True, mark polarity flips as invalid; else just flag in reason

    # Impulse artifact mask (nearby)
    use_impulse_mask: bool = True,
    impulse_amp_k_mad: float = 16.0,
    impulse_diff_k_mad: float = 16.0,
    artifact_expand_s: float = 0.005,
    impulse_nearby_s: float = 0.04,   # if peak within +/- this of artifact sample -> flag
    impulse_fail: bool = False,
    
    # Impulse artifact fail gating (NEW)
    impulse_fail_requires_morphology: bool = True,
    impulse_fail_template_corr_thr: float = 0.50,
    impulse_fail_promz_thr: float = 1.0,
):
    """
    Creates per-R-peak QC table and saves CSV.
    Jump ratio + IBI bounds are computed ONLY at the end on FINAL kept peaks.

    Output columns include:
      rpeaks (seconds) [FIRST COLUMN]
      rpeak_sample (original input)
      rpeak_sample_int (rounded)
      valid, reason, phase, amp,
      ibi_prev_s, ibi_next_s, hr_prev_bpm, hr_next_bpm, jump_ratio_prev,
      prominence, noise_mad, prom_z,
      template_corr, template_ok,
      polarity_flip
    """
    ecg = np.asarray(ecg, dtype=float)
    n = ecg.size
    sfreq = float(sfreq)

    # ---------------------------
    # helpers
    # ---------------------------
    def _append_reason(rows, tag: str):
        if rows is None:
            return
        rows = np.asarray(rows, dtype=int)
        if rows.size == 0:
            return
        df.loc[rows, "reason"] = df.loc[rows, "reason"] + f"{tag};"

    # phase assignment (vectorized-ish)
    def _assign_phase(times_s: np.ndarray) -> np.ndarray:
        if not phase_intervals:
            return np.array([""] * len(times_s), dtype=object)
        out = np.array([""] * len(times_s), dtype=object)
        for ph, (t0, t1) in phase_intervals.items():
            t0 = float(t0); t1 = float(t1)
            m = (times_s >= t0) & (times_s <= t1)
            out[m] = ph
        return out

    # ---------------------------
    # impulse artifact mask (sample-level)
    # ---------------------------
    art_mask = None
    if use_impulse_mask:
        art_mask = impulse_artifact_mask(
            ecg,
            sfreq,
            amp_k_mad=impulse_amp_k_mad,
            diff_k_mad=impulse_diff_k_mad,
            expand_s=artifact_expand_s,
            use_diff=False,
        )

    # ---------------------------
    # base df
    # ---------------------------
    rpeaks = np.asarray(rpeaks, dtype=float)
    df = pd.DataFrame({"rpeak_sample": rpeaks})

    df["valid"] = True
    df["reason"] = ""

    df["rpeak_sample_int"] = -1
    df["rpeaks"] = np.nan          # seconds
    df["phase"] = ""
    df["amp"] = np.nan

    # FINAL-interval outputs (computed at end on kept peaks)
    df["ibi_prev_s"] = np.nan
    df["ibi_next_s"] = np.nan
    df["hr_prev_bpm"] = np.nan
    df["hr_next_bpm"] = np.nan
    df["jump_ratio_prev"] = np.nan

    # morphology outputs
    df["prominence"] = np.nan
    df["noise_mad"] = np.nan
    df["prom_z"] = np.nan

    # polarity
    df["polarity_expected"] = np.nan
    df["polarity"] = np.nan
    df["polarity_flip"] = False

    # template
    df["template_corr"] = np.nan
    df["template_ok"] = False

    # ---------------------------
    # basic validity: finite, bounds
    # ---------------------------
    finite_mask = np.isfinite(rpeaks)
    if not np.all(finite_mask):
        bad = np.where(~finite_mask)[0]
        df.loc[bad, "valid"] = False
        _append_reason(bad, "nonfinite_index")

    r_int = np.full(rpeaks.shape, -1, dtype=int)
    r_int[finite_mask] = np.rint(rpeaks[finite_mask]).astype(int)
    df["rpeak_sample_int"] = r_int

    in_bounds = finite_mask & (r_int >= 0) & (r_int < n)
    out_bounds = np.where(finite_mask & ~in_bounds)[0]
    if out_bounds.size:
        df.loc[out_bounds, "valid"] = False
        _append_reason(out_bounds, "out_of_bounds")

    good_idx = np.where(in_bounds)[0]
    if good_idx.size == 0:
        df["reason"] = df["reason"].astype(str).str.replace(r";+$", "", regex=True)
        cols = ["rpeaks"] + [c for c in df.columns if c != "rpeaks"]
        df = df[cols]
        os.makedirs(os.path.dirname(out_csv_path), exist_ok=True)
        df.to_csv(out_csv_path, index=False)
        return df

    # fill time, amp, phase
    times_s = r_int[good_idx] / sfreq
    df.loc[good_idx, "rpeaks"] = times_s
    df.loc[good_idx, "amp"] = ecg[r_int[good_idx]]
    df.loc[good_idx, "phase"] = _assign_phase(times_s)

    # ---------------------------
    # order checks in provided order (duplicates / non-monotonic)
    # ---------------------------
    r_good = r_int[good_idx]
    if r_good.size > 1:
        dup = np.zeros_like(r_good, dtype=bool)
        dup[1:] = (r_good[1:] == r_good[:-1])
        if np.any(dup):
            bad = good_idx[np.where(dup)[0]]
            df.loc[bad, "valid"] = False
            _append_reason(bad, "duplicate_peak")

        noninc = np.zeros_like(r_good, dtype=bool)
        noninc[1:] = (r_good[1:] <= r_good[:-1])
        if np.any(noninc):
            bad = good_idx[np.where(noninc)[0]]
            df.loc[bad, "valid"] = False
            _append_reason(bad, "non_monotonic")


    # ---------------------------
    # Prominence / noise around each peak
    # ---------------------------
    prom_hw = int(round(prom_win_s * sfreq))
    base_hw = int(round(base_win_s * sfreq))
    excl_hw = int(round(exclude_peak_s * sfreq))

    prominences = np.full(good_idx.shape, np.nan)
    noises = np.full(good_idx.shape, np.nan)
    promz = np.full(good_idx.shape, np.nan)

    for k, row in enumerate(good_idx):
        p = int(df.loc[row, "rpeak_sample_int"])

        left_b = max(0, p - base_hw)
        right_b = min(n, p + base_hw + 1)
        seg = ecg[left_b:right_b]

        baseline = np.nanmedian(seg) if seg.size else np.nan

        seg2 = seg.copy()
        peak_rel = p - left_b
        a = max(0, peak_rel - excl_hw)
        b = min(seg2.size, peak_rel + excl_hw + 1)
        if seg2.size:
            seg2[a:b] = np.nan
        noise = _mad(seg2)

        prom = np.abs(ecg[p] - baseline) if np.isfinite(baseline) else np.nan

        prominences[k] = prom
        noises[k] = noise
        promz[k] = (prom / (noise + 1e-12)) if np.isfinite(prom) and np.isfinite(noise) else np.nan

    df.loc[good_idx, "prominence"] = prominences
    df.loc[good_idx, "noise_mad"] = noises
    df.loc[good_idx, "prom_z"] = promz

    prom_med = np.nanmedian(prominences)
    prom_mad = _mad(prominences)
    prom_fail_thr = prom_med - prom_mad_fail_k * prom_mad if np.isfinite(prom_mad) else np.nan

    if np.isfinite(prom_fail_thr):
        low_prom = prominences < prom_fail_thr
        if np.any(low_prom):
            bad = good_idx[np.where(low_prom)[0]]
            _append_reason(bad, "low_prominence")
            if low_prom_fail:
                df.loc[bad, "valid"] = False

    # ---------------------------
    # Polarity consistency (file-level expected polarity)
    # ---------------------------
    amps = df.loc[good_idx, "amp"].to_numpy(dtype=float)
    amp_med = np.nanmedian(amps)
    pol_exp = float(np.sign(amp_med)) if np.isfinite(amp_med) else 0.0
    df.loc[good_idx, "polarity_expected"] = pol_exp

    pol = np.sign(amps)
    df.loc[good_idx, "polarity"] = pol

    flip = (pol_exp != 0) & (pol != 0) & (pol != pol_exp)
    if np.any(flip):
        bad = good_idx[np.where(flip)[0]]
        df.loc[bad, "polarity_flip"] = True
        _append_reason(bad, "polarity_flip")
        if polarity_flip_fail:
            df.loc[bad, "valid"] = False

    # ---------------------------
    # Template correlation QC (median template)
    # ---------------------------
    pre = int(round(template_pre_s * sfreq))
    post = int(round(template_post_s * sfreq))
    L = pre + post + 1

    beats = []
    beat_rows = []
    for row in good_idx:
        p = int(df.loc[row, "rpeak_sample_int"])
        if p - pre < 0 or p + post >= n:
            continue
        seg = ecg[p - pre: p + post + 1].astype(float)
        if seg.size == L and np.all(np.isfinite(seg)):
            beats.append(seg)
            beat_rows.append(row)

    if len(beats) >= template_min_beats:
        beats = np.vstack(beats)
        template = np.median(beats, axis=0)

        t0 = template - np.mean(template)
        tnorm = np.linalg.norm(t0) + 1e-12

        corr = np.full(len(beat_rows), np.nan)
        for i, row in enumerate(beat_rows):
            p = int(df.loc[row, "rpeak_sample_int"])
            seg = ecg[p - pre: p + post + 1].astype(float)
            b = seg - np.mean(seg)
            bnorm = np.linalg.norm(b) + 1e-12
            # corr[i] = float(np.dot(b, t0) / (bnorm * tnorm))
            corr[i] = _max_lagged_corr(seg, template, max_lag_s=0.02, sfreq=sfreq) # allow small lag for better alignment

        df.loc[beat_rows, "template_corr"] = corr
        df.loc[beat_rows, "template_ok"] = df.loc[beat_rows, "template_corr"] >= template_corr_fail

        bad_corr = np.isfinite(corr) & (corr < template_corr_fail)
        if np.any(bad_corr):
            bad = np.array(beat_rows, dtype=int)[np.where(bad_corr)[0]]
            _append_reason(bad, "low_template_corr")
            df.loc[bad, "valid"] = False
    else:
        _append_reason(good_idx, "template_skipped_insufficient_beats")

    # ---------------------------
    # impulse-artifact-nearby flag (per-peak)
    # ---------------------------
    if use_impulse_mask and art_mask is not None:
        hw = int(round(impulse_nearby_s * sfreq))
        bad_rows = []
        for row in good_idx:
            p = int(df.loc[row, "rpeak_sample_int"])
            a = max(0, p - hw)
            b = min(n, p + hw + 1)
            if np.any(art_mask[a:b]):
                bad_rows.append(row)
        if bad_rows:
            _append_reason(bad_rows, "impulse_artifact_nearby")
            if impulse_fail:
                bad_rows = np.array(bad_rows, dtype=int)
                tc = df.loc[bad_rows, "template_corr"].fillna(0).to_numpy(float)
                pz = df.loc[bad_rows, "prom_z"].fillna(0).to_numpy(float)
                # impulse_fail_template_corr_thr = 0.5
                fail = (tc < impulse_fail_template_corr_thr) | (pz < impulse_fail_promz_thr)
                df.loc[bad_rows[fail], "valid"] = False


    # ============================================================
    # FINAL interval QC (IBI bounds + jump) on FINAL kept peaks
    # ============================================================
    final_keep = in_bounds & df["valid"].to_numpy(dtype=bool)
    final_rows = np.where(final_keep)[0]

    if final_rows.size >= 2:
        final_samples = df.loc[final_rows, "rpeak_sample_int"].to_numpy(dtype=int)
        final_times = final_samples / sfreq

        # sort by time
        order = np.argsort(final_times)
        final_rows = final_rows[order]
        final_times = final_times[order]

        ibi = np.diff(final_times)  # length N-1

        # store prev/next IBI to adjacent peaks
        df.loc[final_rows[1:], "ibi_prev_s"] = ibi
        df.loc[final_rows[:-1], "ibi_next_s"] = ibi
        df.loc[final_rows[1:], "hr_prev_bpm"] = 60.0 / np.maximum(ibi, 1e-12)
        df.loc[final_rows[:-1], "hr_next_bpm"] = 60.0 / np.maximum(ibi, 1e-12)

        # plausibility flags (mark both endpoints of bad interval)
        too_short = ibi < min_ibi_s
        too_long = ibi > max_ibi_s
        extreme_short = ibi < extreme_min_ibi_s
        extreme_long = ibi > extreme_max_ibi_s

        if np.any(too_short):
            k = np.where(too_short)[0]
            _append_reason(final_rows[k], "ibi_too_short")
            _append_reason(final_rows[k + 1], "ibi_too_short")

        if np.any(too_long):
            k = np.where(too_long)[0]
            _append_reason(final_rows[k], "ibi_too_long")
            _append_reason(final_rows[k + 1], "ibi_too_long")

        if np.any(extreme_short):
            k = np.where(extreme_short)[0]
            _append_reason(final_rows[k], "ibi_extreme_short")
            _append_reason(final_rows[k + 1], "ibi_extreme_short")
            df.loc[final_rows[k], "valid"] = False
            df.loc[final_rows[k + 1], "valid"] = False

        if np.any(extreme_long):
            k = np.where(extreme_long)[0]
            _append_reason(final_rows[k], "ibi_extreme_long")
            _append_reason(final_rows[k + 1], "ibi_extreme_long")
            df.loc[final_rows[k], "valid"] = False
            df.loc[final_rows[k + 1], "valid"] = False

        # jump ratios on consecutive IBIs (needs >= 3 peaks)
        if final_times.size >= 3:
            ratios = np.maximum(ibi[1:], ibi[:-1]) / np.maximum(np.minimum(ibi[1:], ibi[:-1]), 1e-12)
            mid_rows = final_rows[1:-1]  # N-2 (the “middle” peaks)

            df.loc[mid_rows, "jump_ratio_prev"] = ratios

            jump_warn = ratios > jump_ratio_warn
            jump_fail = ratios > jump_ratio_fail

            if np.any(jump_warn):
                _append_reason(mid_rows[np.where(jump_warn)[0]], "ibi_jump_warn")

            if np.any(jump_fail):
                bad_mid = mid_rows[np.where(jump_fail)[0]]
                _append_reason(bad_mid, "ibi_jump_fail")

                if jump_fail_requires_morphology:
                    tc = df.loc[bad_mid, "template_corr"].fillna(0).to_numpy()
                    pz = df.loc[bad_mid, "prom_z"].fillna(0).to_numpy()
                    fail = (tc < jump_fail_template_corr_thr) | (pz < jump_fail_promz_thr)
                    if np.any(fail):
                        df.loc[bad_mid[np.where(fail)[0]], "valid"] = False
                else:
                    df.loc[bad_mid, "valid"] = False

    # ---- Finalize reasons ----
    df["reason"] = df["reason"].astype(str).str.replace(r";+$", "", regex=True)

    # ---- reorder columns: rpeaks first ----
    cols = ["rpeaks"] + [c for c in df.columns if c != "rpeaks"]
    df = df[cols]

    # ---- Save ----
    os.makedirs(os.path.dirname(out_csv_path), exist_ok=True)

    for col in df.columns:
        if col not in {"reason", "phase","amp","valid",'rpeak_sample','rpeaks','polarity','polarity_expected','template_ok'} and pd.api.types.is_numeric_dtype(df[col]):
            df[col] = np.round(df[col],3)
    
    df.to_csv(out_csv_path, index=False)
    return df

def _parse_valid_bool(series: pd.Series) -> np.ndarray:
    """Robust parsing of the 'valid' column."""
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False).to_numpy(dtype=bool)

    if pd.api.types.is_numeric_dtype(series):
        return (series.fillna(0).astype(int) == 1).to_numpy(dtype=bool)

    return (
        series.astype(str)
        .str.strip()
        .str.lower()
        .isin(["1", "true", "t", "yes", "y", "valid"])
        .to_numpy(dtype=bool)
    )

def _choose_qc_file_for_stem(qc_dir: str, stem: str):
    manual_path = os.path.join(qc_dir, f"{stem}_rpeaks_qc_manual.csv")
    auto_path   = os.path.join(qc_dir, f"{stem}_rpeaks_qc.csv")

    if os.path.exists(manual_path):
        return manual_path, "MANUAL_QC"
    if os.path.exists(auto_path):
        return auto_path, "AUTO_QC"
    return None, None

def _sort_phase_rows(df_phase: pd.DataFrame) -> pd.DataFrame:
    """
    Sort rows within a phase but PRESERVE original dataframe index.
    """
    sort_cols = []
    if "rpeak_sample_int" in df_phase.columns:
        sort_cols.append("rpeak_sample_int")
    elif "rpeak_sample" in df_phase.columns:
        sort_cols.append("rpeak_sample")

    if "rpeaks" in df_phase.columns:
        sort_cols.append("rpeaks")

    if not sort_cols:
        raise ValueError("No sortable time/sample column found.")

    return df_phase.sort_values(sort_cols).copy()

def build_left_slid_phase_times(
    df_phase: pd.DataFrame,
    time_col: str = "rpeaks",
    valid_col: str = "valid",
    rr_abs_min_s: float = 0.30,
    rr_abs_max_s: float = 2.50,
) -> dict:
    df_phase = df_phase.copy()
    df_phase[time_col] = pd.to_numeric(df_phase[time_col], errors="coerce")
    df_phase = df_phase[np.isfinite(df_phase[time_col])].copy()

    if df_phase.empty:
        return {
            "rr_valid_s": np.array([], dtype=float),
            "times_left_slid_s": np.array([], dtype=float),
            "corrected_times": np.array([], dtype=float),
            "corrected_global_index": np.array([], dtype=int),
            "n_rows_phase": 0,
            "n_valid_rows_phase": 0,
            "n_valid_ibis": 0,
            "n_output_peaks": 0,
        }

    df_phase = _sort_phase_rows(df_phase)

    times = df_phase[time_col].to_numpy(dtype=float)
    valid = _parse_valid_bool(df_phase[valid_col])
    orig_idx = df_phase.index.to_numpy()

    rr_valid = []
    corrected_global_index = []

    for i in range(len(df_phase) - 1):
        if valid[i] and valid[i + 1]:
            rr = times[i + 1] - times[i]
            if np.isfinite(rr) and (rr_abs_min_s <= rr <= rr_abs_max_s):
                rr_valid.append(rr)
                corrected_global_index.append(orig_idx[i + 1])

    rr_valid = np.asarray(rr_valid, dtype=float)
    corrected_global_index = np.asarray(corrected_global_index, dtype=int)

    if rr_valid.size == 0:
        times_left_slid = np.array([], dtype=float)
        corrected_times = np.array([], dtype=float)
    else:
        times_left_slid = np.r_[0.0, np.cumsum(rr_valid)]
        corrected_times = np.cumsum(rr_valid)

    return {
        "rr_valid_s": rr_valid,
        "times_left_slid_s": times_left_slid,
        "corrected_times": corrected_times,
        "corrected_global_index": corrected_global_index,
        "n_rows_phase": int(len(df_phase)),
        "n_valid_rows_phase": int(valid.sum()),
        "n_valid_ibis": int(len(rr_valid)),
        "n_output_peaks": int(len(times_left_slid)),
    }

def export_phasewise_pp_txts(
    qc_csv_path: str,
    out_dir: str,
    valid_phases=None,
    valid_col: str = "valid",
    time_col: str = "rpeaks",
    phase_col: str = "phase",
    rr_abs_min_s: float = 0.30,
    rr_abs_max_s: float = 2.50,
    min_output_peaks: int = 3,
):
    if valid_phases is None:
        valid_phases = VALID_PHASES

    os.makedirs(out_dir, exist_ok=True)

    df = pd.read_csv(qc_csv_path).copy()
    df["rpeak_corrected"] = np.nan

    required = {time_col, valid_col, phase_col}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"{os.path.basename(qc_csv_path)} missing columns: {sorted(missing)}")

    base = os.path.basename(qc_csv_path)
    stem = (
        base.replace("_rpeaks_qc_manual.csv", "")
            .replace("_rpeaks_qc.csv", "")
    )

    summary_rows = []

    for phase in valid_phases:
        df_phase = df[df[phase_col].astype(str) == phase].copy()

        info = build_left_slid_phase_times(
            df_phase=df_phase,
            time_col=time_col,
            valid_col=valid_col,
            rr_abs_min_s=rr_abs_min_s,
            rr_abs_max_s=rr_abs_max_s,
        )

        if info["n_valid_ibis"] > 0:
            df.loc[info["corrected_global_index"], "rpeak_corrected"] = np.round(info["corrected_times"],3)

        out_path = os.path.join(out_dir, f"{stem}_{phase}_pp.txt")

        status = "SKIPPED_TOO_SHORT"
        if info["n_output_peaks"] >= min_output_peaks:
            with open(out_path, "w", encoding="utf-8") as f:
                for t in info["times_left_slid_s"]:
                    f.write(f"{t:.6f}\n")
            status = "WRITTEN"
        else:
            out_path = ""

        summary_rows.append({
            "stem": stem,
            "qc_csv_path": qc_csv_path,
            "phase": phase,
            "status": status,
            "out_path": out_path,
            "n_rows_phase": info["n_rows_phase"],
            "n_valid_rows_phase": info["n_valid_rows_phase"],
            "n_valid_ibis": info["n_valid_ibis"],
            "n_output_peaks": info["n_output_peaks"],
        })

    df.to_csv(qc_csv_path, index=False)
    return summary_rows

def batch_export_phasewise_pp_inputs(
    qc_dir: str,
    out_dir: str = "pp_inputs",
    valid_phases=None,
    rr_abs_min_s: float = 0.30,
    rr_abs_max_s: float = 2.50,
    min_output_peaks: int = 3,
):
    """
    Batch process all subjects/conditions.
    Prefers *_rpeaks_qc_manual.csv over *_rpeaks_qc.csv when both exist.

    Writes:
      pp_inputs/<stem>_<phase>_pp.txt
      pp_inputs/pp_phasewise_summary.csv
    """
    if valid_phases is None:
        valid_phases = PHASES

    os.makedirs(out_dir, exist_ok=True)

    qc_files = sorted(glob.glob(os.path.join(qc_dir, "*_rpeaks_qc*.csv")))
    if not qc_files:
        raise FileNotFoundError(f"No QC CSV files found in: {qc_dir}")

    stems = set()
    for f in qc_files:
        base = os.path.basename(f)
        stem = (
            base.replace("_rpeaks_qc_manual.csv", "")
                .replace("_rpeaks_qc.csv", "")
        )
        stems.add(stem)

    all_rows = []

    for stem in sorted(stems):
        qc_path, source = _choose_qc_file_for_stem(qc_dir, stem)

        if qc_path is None:
            print(f"[SKIP] {stem}: no QC file found")
            continue

        print(f"[USING {source}] {stem} → {os.path.basename(qc_path)}")

        try:
            rows = export_phasewise_pp_txts(
                qc_csv_path=qc_path,
                out_dir=out_dir,
                valid_phases=valid_phases,
                rr_abs_min_s=rr_abs_min_s,
                rr_abs_max_s=rr_abs_max_s,
                min_output_peaks=min_output_peaks,
            )
            all_rows.extend(rows)

        except Exception as e:
            print(f"[FAIL] {stem}: {e}")
            for phase in valid_phases:
                all_rows.append({
                    "stem": stem,
                    "qc_csv_path": qc_path,
                    "phase": phase,
                    "status": f"FAIL: {e}",
                    "out_path": "",
                    "n_rows_phase": np.nan,
                    "n_valid_rows_phase": np.nan,
                    "n_valid_ibis": np.nan,
                    "n_output_peaks": np.nan,
                })

    summary_df = pd.DataFrame(all_rows)
    summary_csv = os.path.join(out_dir, "pp_phasewise_summary.csv")
    summary_df.to_csv(summary_csv, index=False)

    print(f"\nSummary saved → {summary_csv}")
    return summary_df

def _choose_qc_file(qc_dir, stem):
    """
    Prefer manual QC if present, else automatic QC.
    """
    manual_path = os.path.join(qc_dir, f"{stem}_rpeaks_qc_manual.csv")
    auto_path   = os.path.join(qc_dir, f"{stem}_rpeaks_qc.csv")

    if os.path.exists(manual_path):
        return manual_path, "MANUAL_QC"
    if os.path.exists(auto_path):
        return auto_path, "AUTO_QC"
    return None, None

def _read_numeric_txt(path, min_cols):
    """
    Read whitespace/comma/tab separated txt with no assumptions about header.
    Keeps only rows whose first `min_cols` entries are numeric.
    """
    df = pd.read_csv(
        path,
        sep=r"[\s,]+",
        header=None,
        engine="python",
        comment="#"
    )

    # drop fully empty columns that sometimes appear
    df = df.dropna(axis=1, how="all").copy()

    if df.shape[1] < min_cols:
        raise ValueError(f"{os.path.basename(path)} has only {df.shape[1]} columns, expected >= {min_cols}")

    for c in range(min_cols):
        df[c] = pd.to_numeric(df[c], errors="coerce")

    df = df.dropna(subset=list(range(min_cols))).reset_index(drop=True)
    return df

def _extract_stem_phase_from_pp_like_name(name):
    """
    Examples handled:
      ppa_Deergha..._rs1_pp.txt
      ppa_ppa_Deergha..._rs1_pp.txt

    Returns:
      stem, phase
    """
    base = os.path.basename(name)

    # remove prefixes
    base = re.sub(r"^ppa_ppa_", "", base)
    base = re.sub(r"^ppa_", "", base)

    m = re.match(r"^(.*)_(rs1|rs2|train1|test1|train2|test2|rs3|rs4)_pp\.txt$", base)
    if not m:
        return None, None

    return m.group(1), m.group(2)

def _round_series(s, ndigits=6):
    return pd.to_numeric(s, errors="coerce").round(ndigits)

def _safe_read_phase_file_pair(ppa_path, ppa_ppa_path, warmup_rows=9):
    """
    Read:
      ppa file      -> [rpeak_corrected, PP_flag]
      ppa_ppa file  -> [SAI, PAI, SAI_PAI]

    Assumed alignment based on observed website output:
      - ppa rows define the corrected beat timeline
      - ppa_ppa has leading warm-up rows (typically 9) with NaNs
      - after warm-up, SAI/PAI values are aligned rowwise to ppa

    Therefore:
      - keep ppa length as authoritative
      - pad/truncate ppa_ppa to match ppa length
      - combine rowwise
    """
    ppa = _read_numeric_txt(ppa_path, min_cols=2).iloc[:, :2].copy()
    ppa.columns = ["rpeak_corrected", "PP_flag"]

    ppa_ppa = _read_numeric_txt(ppa_ppa_path, min_cols=3).iloc[:, :3].copy()
    ppa_ppa.columns = ["SAI", "PAI", "SAI_PAI"]

    n_ppa = len(ppa)
    n_sai = len(ppa_ppa)

    # prepend warm-up NaN rows
    pad = pd.DataFrame(
        {
            "SAI": [np.nan] * warmup_rows,
            "PAI": [np.nan] * warmup_rows,
            "SAI_PAI": [np.nan] * warmup_rows,
        }
    )

    ppa_ppa_aligned = pd.concat([pad, ppa_ppa], ignore_index=True)

    # force same length as ppa
    if len(ppa_ppa_aligned) < n_ppa:
        tail_pad_n = n_ppa - len(ppa_ppa_aligned)
        tail_pad = pd.DataFrame(
            {
                "SAI": [np.nan] * tail_pad_n,
                "PAI": [np.nan] * tail_pad_n,
                "SAI_PAI": [np.nan] * tail_pad_n,
            }
        )
        ppa_ppa_aligned = pd.concat([ppa_ppa_aligned, tail_pad], ignore_index=True)
    elif len(ppa_ppa_aligned) > n_ppa:
        ppa_ppa_aligned = ppa_ppa_aligned.iloc[:n_ppa].reset_index(drop=True)

    sp = pd.concat(
        [
            ppa.reset_index(drop=True),
            ppa_ppa_aligned.reset_index(drop=True),
        ],
        axis=1
    )

    sp.attrs["alignment_rule"] = f"WARMUP_{warmup_rows}_ROWS"
    sp.attrs["n_ppa_rows"] = n_ppa
    sp.attrs["n_ppa_ppa_rows_raw"] = n_sai
    sp.attrs["n_sp_rows"] = len(sp)

    return sp

def build_sp_files(sai_pai_out_dir, sp_out_dir, warmup_rows=9):
    """
    Creates:
      sai_pai_out/<stem>_<phase>_sp.txt

    Returns:
      sp_index: dict[(stem, phase)] -> sp_txt_path
      sp_summary_df
    """
    ppa_dir = os.path.join(sai_pai_out_dir, "ppa_files")
    ppa_ppa_dir = os.path.join(sai_pai_out_dir, "ppa_ppa_files")

    ppa_files = sorted(glob.glob(os.path.join(ppa_dir, "ppa_*.txt")))
    ppa_ppa_files = sorted(glob.glob(os.path.join(ppa_ppa_dir, "ppa_ppa_*.txt")))

    ppa_map = {}
    for p in ppa_files:
        stem, phase = _extract_stem_phase_from_pp_like_name(p)
        if stem is not None:
            ppa_map[(stem, phase)] = p

    ppa_ppa_map = {}
    for p in ppa_ppa_files:
        stem, phase = _extract_stem_phase_from_pp_like_name(p)
        if stem is not None:
            ppa_ppa_map[(stem, phase)] = p

    all_keys = sorted(set(ppa_map) | set(ppa_ppa_map))

    rows = []
    sp_index = {}

    for key in all_keys:
        stem, phase = key
        ppa_path = ppa_map.get(key)
        ppa_ppa_path = ppa_ppa_map.get(key)

        out_sp_path = os.path.join(sp_out_dir, f"{stem}_{phase}_sp.txt")

        if ppa_path is None or ppa_ppa_path is None:
            rows.append({
                "stem": stem,
                "phase": phase,
                "status": "MISSING_PAIR",
                "ppa_path": ppa_path or "",
                "ppa_ppa_path": ppa_ppa_path or "",
                "sp_path": "",
            })
            continue

        try:
            sp = _safe_read_phase_file_pair(ppa_path, ppa_ppa_path, warmup_rows=warmup_rows)

            # Save with header for clarity
            sp.to_csv(out_sp_path, sep="\t", index=False)

            sp_index[(stem, phase)] = out_sp_path

            rows.append({
                "stem": stem,
                "phase": phase,
                "status": "WRITTEN",
                "ppa_path": ppa_path,
                "ppa_ppa_path": ppa_ppa_path,
                "sp_path": out_sp_path,
                "alignment_rule": sp.attrs.get("alignment_rule", ""),
                "n_ppa_rows": sp.attrs.get("n_ppa_rows", np.nan),
                "n_ppa_ppa_rows_raw": sp.attrs.get("n_ppa_ppa_rows_raw", np.nan),
                "n_sp_rows": sp.attrs.get("n_sp_rows", np.nan),
            })

        except Exception as e:
            rows.append({
                "stem": stem,
                "phase": phase,
                "status": f"FAIL: {e}",
                "ppa_path": ppa_path,
                "ppa_ppa_path": ppa_ppa_path,
                "sp_path": "",
            })

    sp_summary_df = pd.DataFrame(rows)
    sp_summary_path = os.path.join(sp_out_dir, "sp_build_summary.csv")
    sp_summary_df.to_csv(sp_summary_path, index=False)

    print(f"SP summary saved -> {sp_summary_path}")
    return sp_index, sp_summary_df

def process_one_qc_csv(qc_path, stem, sp_index, qc_processed_dir):
    df = pd.read_csv(qc_path).copy()

    if "rpeak_corrected" not in df.columns:
        raise ValueError(f"{os.path.basename(qc_path)} has no 'rpeak_corrected' column")

    if "phase" not in df.columns:
        raise ValueError(f"{os.path.basename(qc_path)} has no 'phase' column")

    # ensure output columns exist
    for col in ["PP_flag", "SAI", "PAI", "SAI_PAI"]:
        if col not in df.columns:
            df[col] = np.nan

    # keep only valid phases for mapping
    df["phase"] = df["phase"].astype(str)
    df["rpeak_corrected_round6"] = _round_series(df["rpeak_corrected"], 6)

    phase_rows = []

    for phase in PHASES:
        sp_path = sp_index.get((stem, phase))
        if sp_path is None:
            phase_rows.append({
                "stem": stem,
                "phase": phase,
                "status": "NO_SP_FILE",
                "mapped_rows": 0,
            })
            continue

        sp = pd.read_csv(sp_path, sep=r"\s+", engine="python").copy()

        required_sp = {"rpeak_corrected", "PP_flag", "SAI", "PAI", "SAI_PAI"}
        missing = required_sp - set(sp.columns)
        if missing:
            raise ValueError(f"{os.path.basename(sp_path)} missing columns {sorted(missing)}")

        sp["phase"] = phase
        sp["rpeak_corrected_round6"] = _round_series(sp["rpeak_corrected"], 6)

        # merge keys
        left = df.index[df["phase"] == phase]
        if len(left) == 0:
            phase_rows.append({
                "stem": stem,
                "phase": phase,
                "status": "PHASE_NOT_IN_QC",
                "mapped_rows": 0,
            })
            continue

        df_phase = df.loc[left, ["phase", "rpeak_corrected_round6"]].copy()
        df_phase["__qc_idx__"] = df_phase.index

        merged = df_phase.merge(
            sp[["phase", "rpeak_corrected_round6", "PP_flag", "SAI", "PAI", "SAI_PAI"]],
            on=["phase", "rpeak_corrected_round6"],
            how="left"
        )

        mapped_mask = merged["SAI"].notna() | merged["PAI"].notna() | merged["SAI_PAI"].notna() | merged["PP_flag"].notna()
        mapped_rows = int(mapped_mask.sum())

        df.loc[merged["__qc_idx__"], "PP_flag"] = merged["PP_flag"].to_numpy()
        df.loc[merged["__qc_idx__"], "SAI"] = merged["SAI"].to_numpy()
        df.loc[merged["__qc_idx__"], "PAI"] = merged["PAI"].to_numpy()
        df.loc[merged["__qc_idx__"], "SAI_PAI"] = merged["SAI_PAI"].to_numpy()

        phase_rows.append({
            "stem": stem,
            "phase": phase,
            "status": "MAPPED",
            "mapped_rows": mapped_rows,
            "sp_rows": len(sp),
        })

    df = df.drop(columns=["rpeak_corrected_round6"])

    out_name = os.path.basename(qc_path).replace(".csv", "_processed.csv")
    out_path = os.path.join(qc_processed_dir, out_name)
    df.to_csv(out_path, index=False)

    return out_path, pd.DataFrame(phase_rows)

def batch_build_sp_and_process_qc(qc_dir, sai_pai_out_dir, qc_processed_dir, sp_out_dir, warmup_rows=9):
    sp_index, sp_summary_df = build_sp_files(
        sai_pai_out_dir=sai_pai_out_dir,
        sp_out_dir=sp_out_dir,
        warmup_rows=warmup_rows,
    )

    # derive QC stems from available QC files
    qc_files = sorted(glob.glob(os.path.join(qc_dir, "*_rpeaks_qc*.csv")))
    stems = set()
    for f in qc_files:
        base = os.path.basename(f)
        stem = base.replace("_rpeaks_qc_manual.csv", "").replace("_rpeaks_qc.csv", "")
        stems.add(stem)

    rows = []
    phase_summaries = []

    for stem in sorted(stems):
        qc_path, source = _choose_qc_file(qc_dir, stem)
        if qc_path is None:
            rows.append({
                "stem": stem,
                "status": "NO_QC_FILE",
                "out_path": "",
            })
            continue

        print(f"[USING {source}] {stem}")

        try:
            out_path, phase_df = process_one_qc_csv(
                qc_path=qc_path,
                stem=stem,
                sp_index=sp_index,
                qc_processed_dir=qc_processed_dir,
            )

            rows.append({
                "stem": stem,
                "qc_path": qc_path,
                "qc_source": source,
                "status": "WRITTEN",
                "out_path": out_path,
            })

            phase_summaries.append(phase_df)

        except Exception as e:
            rows.append({
                "stem": stem,
                "qc_path": qc_path,
                "qc_source": source,
                "status": f"FAIL: {e}",
                "out_path": "",
            })

    summary_df = pd.DataFrame(rows)
    summary_path = os.path.join(qc_processed_dir, "qc_processed_summary.csv")
    summary_df.to_csv(summary_path, index=False)

    if phase_summaries:
        phase_summary_df = pd.concat(phase_summaries, ignore_index=True)
    else:
        phase_summary_df = pd.DataFrame(columns=["stem", "phase", "status", "mapped_rows"])

    phase_summary_path = os.path.join(qc_processed_dir, "qc_processed_phase_summary.csv")
    phase_summary_df.to_csv(phase_summary_path, index=False)

    print(f"QC processed summary saved -> {summary_path}")
    print(f"QC phase summary saved -> {phase_summary_path}")

    return {
        "sp_index": sp_index,
        "sp_summary_df": sp_summary_df,
        "qc_summary_df": summary_df,
        "qc_phase_summary_df": phase_summary_df,
    }

def _choose_resp_cycles_file(resp_dir, stem):
    """
    Robust matching:
    Finds the resp_cycles file whose filename contains the same stem.
    """

    candidates = glob.glob(os.path.join(resp_dir, "*resp_qc_cycles*.csv"))

    for p in candidates:
        if stem in os.path.basename(p):
            return p

    return None

def _normalize_bool_like(series):
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False).astype(bool)
    if pd.api.types.is_numeric_dtype(series):
        return series.fillna(0).astype(int) == 1

    s = series.astype(str).str.strip().str.lower()
    return s.isin(["1", "true", "t", "yes", "y", "valid"])

def label_rpeaks_with_resp_phase(
    rpeak_df: pd.DataFrame,
    cycles_df: pd.DataFrame,
    use_samples_first: bool = True,
):
    """
    Add respiratory phase labels to rpeak rows using resp cycle boundaries.

    Corrected cycle logic for this file structure:
      exhale : exp0[i] <= beat < insp[i+1]
      inhale : insp[i+1] <= beat < exp1[i]

    If valid_lenient == 0 for that cycle:
      resp_phase_ie_lenient = NaN
    else:
      resp_phase_ie_lenient = same as resp_phase_ie
    """
    df = rpeak_df.copy()
    cyc = cycles_df.copy()

    # Initialize output columns
    df["resp_cycle_idx"] = np.nan
    df["resp_cycle_valid_lenient"] = np.nan
    df["resp_phase_ie"] = np.nan
    df["resp_phase_ie_lenient"] = np.nan

    # Normalize cycle validity
    if "valid_lenient" not in cyc.columns:
        raise ValueError("cycles_df must contain 'valid_lenient'")
    cyc["valid_lenient_bool"] = _normalize_bool_like(cyc["valid_lenient"])

    # Prefer sample-based mapping
    sample_cols_present = all(c in df.columns for c in ["rpeak_sample_int"]) and all(
        c in cyc.columns for c in ["exp0_samp", "insp_samp", "exp1_samp"]
    )

    time_cols_present = all(c in df.columns for c in ["rpeaks"]) and all(
        c in cyc.columns for c in ["exp0_time_s", "insp_time_s", "exp1_time_s"]
    )

    if use_samples_first and sample_cols_present:
        beat_values = pd.to_numeric(df["rpeak_sample_int"], errors="coerce").to_numpy()
        exp0 = pd.to_numeric(cyc["exp0_samp"], errors="coerce").to_numpy()
        insp = pd.to_numeric(cyc["insp_samp"], errors="coerce").to_numpy()
        exp1 = pd.to_numeric(cyc["exp1_samp"], errors="coerce").to_numpy()
    elif time_cols_present:
        beat_values = pd.to_numeric(df["rpeaks"], errors="coerce").to_numpy()
        exp0 = pd.to_numeric(cyc["exp0_time_s"], errors="coerce").to_numpy()
        insp = pd.to_numeric(cyc["insp_time_s"], errors="coerce").to_numpy()
        exp1 = pd.to_numeric(cyc["exp1_time_s"], errors="coerce").to_numpy()
    else:
        raise ValueError(
            "Need either sample columns "
            "(rpeak_sample_int, exp0_samp, insp_samp, exp1_samp) "
            "or time columns "
            "(rpeaks, exp0_time_s, insp_time_s, exp1_time_s)."
        )

    cycle_idx_vals = cyc["cycle_idx"].to_numpy() if "cycle_idx" in cyc.columns else np.arange(len(cyc))
    cycle_valid_vals = cyc["valid_lenient_bool"].to_numpy()

    # Assign each beat to at most one cycle phase
    # Use insp from the FOLLOWING row
    for i in range(len(cyc) - 1):
        e0 = exp0[i]
        e1 = exp1[i]
        ins_next = insp[i + 1]

        if not (np.isfinite(e0) and np.isfinite(ins_next) and np.isfinite(e1)):
            continue
        if ins_next < 0:
            continue
        if not (e0 <= ins_next <= e1):
            continue

        # exhale: exp0[i] <= beat < insp[i+1]
        ex_mask = np.isfinite(beat_values) & (beat_values >= e0) & (beat_values < ins_next)

        # inhale: insp[i+1] <= beat < exp1[i]
        in_mask = np.isfinite(beat_values) & (beat_values >= ins_next) & (beat_values < e1)

        # Only fill rows not already assigned
        ex_mask = ex_mask & df["resp_phase_ie"].isna().to_numpy()
        in_mask = in_mask & df["resp_phase_ie"].isna().to_numpy()

        df.loc[ex_mask, "resp_cycle_idx"] = cycle_idx_vals[i]
        df.loc[ex_mask, "resp_cycle_valid_lenient"] = int(cycle_valid_vals[i])
        df.loc[ex_mask, "resp_phase_ie"] = "exhale"

        df.loc[in_mask, "resp_cycle_idx"] = cycle_idx_vals[i]
        df.loc[in_mask, "resp_cycle_valid_lenient"] = int(cycle_valid_vals[i])
        df.loc[in_mask, "resp_phase_ie"] = "inhale"

        if cycle_valid_vals[i]:
            df.loc[ex_mask, "resp_phase_ie_lenient"] = "exhale"
            df.loc[in_mask, "resp_phase_ie_lenient"] = "inhale"

    return df

def add_resp_phase_columns_to_processed_qc(
    qc_processed_dir: str,
    resp_cycles_dir: str,
    out_dir: str = None,
    overwrite: bool = False,
):
    """
    For each *_rpeaks_qc_processed.csv:
      - find matching *_resp_qc_cycles.csv
      - assign inhale/exhale labels
      - save updated file

    If out_dir is None and overwrite=False:
      writes into qc_processed_dir/with_resp_phase
    """
    if out_dir is None:
        out_dir = (
            qc_processed_dir
            if overwrite
            else os.path.join(qc_processed_dir, "resp_hrv_processed")
        )
    os.makedirs(out_dir, exist_ok=True)

    qc_files = sorted(glob.glob(os.path.join(qc_processed_dir, "*_rpeaks_qc_*_processed.csv")))
    if not qc_files:
        raise FileNotFoundError(f"No *_rpeaks_qc_processed.csv files found in {qc_processed_dir}")

    summary_rows = []

    for qc_path in qc_files:
        base = os.path.basename(qc_path)

        if "manual" in base:
            stem = base.replace("_rpeaks_qc_manual_processed.csv", "")
        else:
            stem = base.replace("_rpeaks_qc_processed.csv", "")
        final_stem = base.replace("rpeaks", "hrv")

        resp_path = _choose_resp_cycles_file(resp_cycles_dir, stem)
        if resp_path is None:
            print(f"[SKIP] {stem}: no matching resp cycles file")
            summary_rows.append({
                "stem": stem,
                "qc_file": qc_path,
                "resp_cycles_file": "",
                "status": "NO_RESP_FILE",
                "n_labeled": 0,
                "n_labeled_lenient": 0,
            })
            continue

        try:
            df_qc = pd.read_csv(qc_path)
            df_resp = pd.read_csv(resp_path)

            out_df = label_rpeaks_with_resp_phase(df_qc, df_resp, use_samples_first=True)

            n_labeled = int(out_df["resp_phase_ie"].notna().sum())
            n_labeled_lenient = int(out_df["resp_phase_ie_lenient"].notna().sum())

            if overwrite:
                out_path = qc_path
            else:
                out_path = os.path.join(out_dir, final_stem)

            out_df.to_csv(out_path, index=False)
            print(f"[OK] {stem} -> {out_path}")

            summary_rows.append({
                "stem": stem,
                "qc_file": qc_path,
                "resp_cycles_file": resp_path,
                "status": "WRITTEN",
                "n_rows_qc": len(df_qc),
                "n_rows_cycles": len(df_resp),
                "n_labeled": n_labeled,
                "n_labeled_lenient": n_labeled_lenient,
                "out_file": out_path,
            })

        except Exception as e:
            print(f"[FAIL] {stem}: {e}")
            summary_rows.append({
                "stem": stem,
                "qc_file": qc_path,
                "resp_cycles_file": resp_path,
                "status": f"FAIL: {e}",
                "n_labeled": 0,
                "n_labeled_lenient": 0,
            })

    summary_df = pd.DataFrame(summary_rows)
    summary_path = os.path.join(out_dir, "resp_phase_label_summary.csv")
    summary_df.to_csv(summary_path, index=False)
    print(f"Summary saved -> {summary_path}")

    return summary_df

def compute_time_domain_hrv(ibi):
    """
    ibi: numpy array of RR intervals in seconds
    """
    if len(ibi) < 3:
        return dict(
            mean_hr=np.nan,
            mean_ibi=np.nan,
            rmssd=np.nan,
            sdnn=np.nan,
            cvrmssd=np.nan
        )

    mean_ibi = np.mean(ibi)
    mean_hr = 60.0 / mean_ibi

    diff = np.diff(ibi)

    rmssd = np.sqrt(np.mean(diff**2))
    sdnn = np.std(ibi, ddof=1)

    cvrmssd = rmssd / mean_ibi

    return dict(
        mean_hr=np.round(mean_hr,4),
        mean_ibi=np.round(mean_ibi,4),
        rmssd=np.round(rmssd,4),
        sdnn=np.round(sdnn,4),
        cvrmssd=np.round(cvrmssd,4)
    )

def compute_frequency_hrv(times, ibi):
    """
    times: beat timestamps (sec)
    ibi: RR intervals (sec)
    """

    if len(ibi) < 10:
        return dict(
            lf_power=np.nan,
            hf_power=np.nan,
            lf_hf_ratio=np.nan
        )

    # resample HRV signal at 4 Hz
    fs = 4.0

    t_interp = np.arange(times[0], times[-1], 1/fs)

    ibi_interp = np.interp(
        t_interp,
        times[:-1],
        ibi
    )

    f, pxx = signal.welch(
        ibi_interp,
        fs=fs,
        nperseg=min(len(ibi_interp), 256)
    )

    lf_band = (0.04, 0.15)
    hf_band = (0.15, 0.40)

    lf_mask = (f >= lf_band[0]) & (f <= lf_band[1])
    hf_mask = (f >= hf_band[0]) & (f <= hf_band[1])

    lf_power = np.trapz(pxx[lf_mask], f[lf_mask])
    hf_power = np.trapz(pxx[hf_mask], f[hf_mask])

    lf_hf_ratio = lf_power / hf_power if hf_power > 0 else np.nan

    return dict(
        lf_power=np.round(lf_power, 6),
        hf_power=np.round(hf_power, 6),
        lf_hf_ratio=np.round(lf_hf_ratio,6)
    )

def compute_phase_hrv(df_phase):

    df = df_phase.copy()
    for col in ["SAI", "PAI", "SAI_PAI"]:
        df[col] = pd.to_numeric(df[col], errors="coerce").replace([np.inf, -np.inf], np.nan)

    df = df[df["valid"] == True]

    df = df.dropna(subset=["rpeak_corrected"])

    if len(df) < 4:
        return None

    times = df["rpeak_corrected"].values

    ibi = np.diff(times)

    # time domain
    td = compute_time_domain_hrv(ibi)

    # frequency domain
    fd = compute_frequency_hrv(times, ibi)

    # SAI/PAI averages
    sai = np.round(df["SAI"].mean(skipna=True), 4)
    pai = np.round(df["PAI"].mean(skipna=True), 4)
    sai_pai = np.round(df["SAI_PAI"].mean(skipna=True),4)

    return {
        **td,
        **fd,
        "SAI": sai,
        "PAI": pai,
        "SAI_PAI": sai_pai
    }

def compute_hrv_for_all(qc_processed_dir):

    # use rpeaks_qc_manual_processed.csv if available, else rpeaks_qc_processed.csv



    files = sorted(glob.glob(os.path.join(qc_processed_dir, "*_rpeaks_qc_*processed.csv")))

    rows = []

    for f in files:

        df = pd.read_csv(f)
        
        if "manual" in f:
            base = os.path.basename(f).replace("_rpeaks_qc_manual_processed.csv","")
        else:
            base = os.path.basename(f).replace("_rpeaks_qc_processed.csv","")

        parts = base.split("_")
        subject = parts[1]
        condition = parts[2]

        for phase in PHASES:

            df_phase = df[df["phase"] == phase]

            metrics = compute_phase_hrv(df_phase)

            if metrics is None:
                continue

            rows.append({
                "subject": subject,
                "condition": condition,
                "phase": phase,
                **metrics

            })

    return pd.DataFrame(rows)

def _normalize_valid_series(x: pd.Series) -> pd.Series:
    """
    Convert mixed valid column values to boolean.
    Accepts:
      1/0, True/False, '1'/'0', 'true'/'false', etc.
    """
    if x.dtype == bool:
        return x.fillna(False)

    s = x.astype(str).str.strip().str.lower()
    return s.isin({"1", "true", "t", "yes", "y"})

def _interp_to_uniform(t, y, fs_out):
    """
    Interpolate irregularly sampled series (t, y) to a uniform grid.
    t must be in seconds.
    """
    t = np.asarray(t, dtype=float)
    y = np.asarray(y, dtype=float)

    mask = np.isfinite(t) & np.isfinite(y)
    t = t[mask]
    y = y[mask]

    if len(t) < 4:
        return np.array([]), np.array([])

    order = np.argsort(t)
    t = t[order]
    y = y[order]

    # remove duplicate timestamps
    keep = np.concatenate(([True], np.diff(t) > 0))
    t = t[keep]
    y = y[keep]

    if len(t) < 4 or (t[-1] - t[0]) <= 0:
        return np.array([]), np.array([])

    dt = 1.0 / fs_out
    t_uniform = np.arange(t[0], t[-1], dt)
    if len(t_uniform) < 8:
        return np.array([]), np.array([])

    f = interp1d(t, y, kind="linear", bounds_error=False, fill_value="extrapolate")
    y_uniform = f(t_uniform)
    return t_uniform, y_uniform

def _safe_bandpass(x, fs, f_lo, f_hi, order=4):
    """
    Zero-phase Butterworth bandpass with safety checks.
    """
    x = np.asarray(x, dtype=float)

    if len(x) < max(15, order * 3):
        return np.full_like(x, np.nan, dtype=float)

    nyq = 0.5 * fs

    if not np.isfinite(f_lo) or not np.isfinite(f_hi):
        return np.full_like(x, np.nan, dtype=float)

    if f_lo <= 0:
        f_lo = 1e-4
    if f_hi >= nyq:
        f_hi = nyq - 1e-4
    if f_lo >= f_hi:
        return np.full_like(x, np.nan, dtype=float)

    try:
        b, a = butter(order, [f_lo / nyq, f_hi / nyq], btype="band")
        return filtfilt(b, a, x)
    except Exception:
        return np.full_like(x, np.nan, dtype=float)

def _compute_plv_from_phases(phi1, phi2):
    """
    Phase-locking value between two phase time series.
    """
    phi1 = np.asarray(phi1, dtype=float)
    phi2 = np.asarray(phi2, dtype=float)

    mask = np.isfinite(phi1) & np.isfinite(phi2)
    if mask.sum() < 10:
        return np.nan

    dphi = phi1[mask] - phi2[mask]
    return np.abs(np.mean(np.exp(1j * dphi)))

def fif_to_hrv_csv_path(fif_path, hrv_processed_dir):
    """
    Prefer manual-processed CSV if it exists, otherwise fall back to processed CSV.

    Mapping:
      .../DeerghaPraaNaVishaya_001_control_l0.05_h40_fd.fif

    preferred:
      {hrv_processed_dir}/DeerghaPraaNaVishaya_001_control_l0.05_h40_hrv_qc_manual_processed.csv

    fallback:
      {hrv_processed_dir}/DeerghaPraaNaVishaya_001_control_l0.05_h40_hrv_qc_processed.csv
    """
    stem = os.path.splitext(os.path.basename(fif_path))[0]

    if not stem.endswith("_fd"):
        raise ValueError(f"FIF stem does not end with '_fd': {stem}")

    base = stem[:-3]  # remove trailing "_fd"

    manual_csv = os.path.join(hrv_processed_dir, base + "_hrv_qc_manual_processed.csv")
    auto_csv   = os.path.join(hrv_processed_dir, base + "_hrv_qc_processed.csv")

    if os.path.exists(manual_csv):
        return manual_csv
    if os.path.exists(auto_csv):
        return auto_csv

    raise FileNotFoundError(
        f"Missing matching HRV CSV. Checked:\n  {manual_csv}\n  {auto_csv}"
    )

def make_resp_metrics_outpath(csv_path):
    """
    Map:
      ..._hrv_qc_manual_processed.csv -> ..._hrv_qc_manual_resp_metrics.csv
      ..._hrv_qc_processed.csv        -> ..._hrv_qc_resp_metrics.csv
    """
    if csv_path.endswith("_hrv_qc_manual_processed.csv"):
        return csv_path.replace(
            "_hrv_qc_manual_processed.csv",
            "_hrv_qc_resp_metrics.csv"
        )

    if csv_path.endswith("_hrv_qc_processed.csv"):
        return csv_path.replace(
            "_hrv_qc_processed.csv",
            "_hrv_qc_resp_metrics.csv"
        )
    
    raise ValueError(f"Unexpected CSV name: {csv_path}")

def _phase_br_from_cycles(
    phase_df,
    sfreq,
    cycle_col="resp_cycle_idx",
    rpeak_sample_col="rpeak_sample_int",
    min_cycles=2,
):
    """
    Estimate mean breathing rate for a phase from:
      number of respiratory cycles / phase duration

    Cycles are counted from:
      last resp_cycle_idx - first resp_cycle_idx + 1

    Phase duration is taken from:
      first beat in phase -> last beat in phase

    Returns
    -------
    br_bcpm_mean : float
        Breathing rate in breaths/cycles per minute
    f_resp_hz_mean : float
        Same rate in Hz
    n_cycles_used : int
        Number of cycles counted in the phase
    """
    needed = {cycle_col, rpeak_sample_col}
    if not needed.issubset(phase_df.columns):
        return np.nan, np.nan, 0

    # keep original for duration
    ph_full = phase_df.copy()

    ph = phase_df[[cycle_col, rpeak_sample_col, "resp_cycle_valid_lenient"]].copy()
    ph[cycle_col] = pd.to_numeric(ph[cycle_col], errors="coerce")
    ph = ph.dropna(subset=[cycle_col])

    # keep only valid cycles
    if "resp_cycle_valid_lenient" in ph.columns:
        ph = ph[ph["resp_cycle_valid_lenient"] == 1].copy()

    if ph.empty:
        return np.nan, np.nan, 0

    # count valid cycles
    n_cycles = int(ph[cycle_col].nunique())

    if n_cycles < min_cycles:
        return np.nan, np.nan, n_cycles

    # duration from full phase
    s0 = ph_full[rpeak_sample_col].min()
    s1 = ph_full[rpeak_sample_col].max()

    dur_s = (s1 - s0) / sfreq
    if dur_s <= 0:
        return np.nan, np.nan, n_cycles

    dur_min = dur_s / 60.0

    br_bcpm = n_cycles / dur_min
    f_resp_hz = n_cycles / dur_s

    return float(br_bcpm), float(f_resp_hz), int(n_cycles)

def _phase_peak_valley_rsa(
    phase_df,
    cycle_col="resp_cycle_idx",
    resp_phase_col="resp_phase_ie",
    ibi_col="ibi_prev_s",
):
    """
    Compute Peak–Valley RSA per respiratory cycle, then average within phase.

    Definition:
      max IBI during exhale - min IBI during inhale
    """
    needed = {cycle_col, resp_phase_col, ibi_col}
    if not needed.issubset(phase_df.columns):
        return np.nan, 0

    rsa_vals = []

    for cyc_id, cyc in phase_df.groupby(cycle_col, dropna=True):
        if pd.isna(cyc_id):
            continue

        exp_ibi = cyc.loc[cyc[resp_phase_col] == "exhale", ibi_col].dropna()
        insp_ibi = cyc.loc[cyc[resp_phase_col] == "inhale", ibi_col].dropna()

        if len(exp_ibi) == 0 or len(insp_ibi) == 0:
            continue

        rsa_val = exp_ibi.max() - insp_ibi.min()
        if np.isfinite(rsa_val):
            rsa_vals.append(float(rsa_val))

    if len(rsa_vals) == 0:
        return np.nan, 0

    return float(np.mean(rsa_vals)), len(rsa_vals)

def _phase_resp_centered_hf_power(
    phase_df,
    sfreq,
    f_resp_hz,
    rpeak_sample_col="rpeak_sample_int",
    ibi_col="ibi_prev_s",
    band_half_width_hz=0.03,
    interp_fs=4.0,
):
    """
    Compute respiration-centered HF HRV power at PHASE LEVEL.

    Steps:
      1. Build IBI tachogram from valid beats in the phase
      2. Interpolate to uniform grid
      3. Welch PSD on full phase segment
      4. Integrate power in [f_resp - bw, f_resp + bw]

    Returns
    -------
    hf_power : float
    band_low_hz : float
    band_high_hz : float
    n_points_used : int
    """
    needed = {rpeak_sample_col, ibi_col}
    if not needed.issubset(phase_df.columns):
        return np.nan, np.nan, np.nan, 0

    if not np.isfinite(f_resp_hz):
        return np.nan, np.nan, np.nan, 0

    t_beats = phase_df[rpeak_sample_col].to_numpy(dtype=float) / sfreq
    ibi = phase_df[ibi_col].to_numpy(dtype=float)

    t_uniform, ibi_uniform = _interp_to_uniform(t_beats, ibi, fs_out=interp_fs)
    if len(t_uniform) < 16:
        return np.nan, np.nan, np.nan, len(t_uniform)

    ibi_uniform = ibi_uniform - np.nanmean(ibi_uniform)

    nperseg = min(256, len(ibi_uniform))
    if nperseg < 16:
        return np.nan, np.nan, np.nan, len(t_uniform)

    try:
        freqs, psd = welch(ibi_uniform, fs=interp_fs, nperseg=nperseg, detrend="constant")
    except Exception:
        return np.nan, np.nan, np.nan, len(t_uniform)

    f_lo = max(0.0, f_resp_hz - band_half_width_hz)
    f_hi = f_resp_hz + band_half_width_hz

    band_mask = (freqs >= f_lo) & (freqs <= f_hi)
    if band_mask.sum() < 2:
        return np.nan, f_lo, f_hi, len(t_uniform)

    hf_power = np.trapz(psd[band_mask], freqs[band_mask])
    return float(hf_power), float(f_lo), float(f_hi), len(t_uniform)

def _phase_plv(
    phase_df,
    resp_signal,
    sfreq,
    f_resp_hz,
    rpeak_sample_col="rpeak_sample_int",
    ibi_col="ibi_prev_s",
    band_half_width_hz=0.03,
    interp_fs=4.0,
):
    """
    Compute phase-level respiration-cardiac PLV.

    Steps:
      1. Build IBI tachogram from valid beats
      2. Interpolate to uniform grid
      3. Take the matching respiration segment
      4. Interpolate respiration to the same uniform grid
      5. Bandpass both around breathing frequency
      6. Hilbert phase of both
      7. Compute PLV

    Returns
    -------
    plv : float
    n_points_used : int
    """
    needed = {rpeak_sample_col, ibi_col}
    if not needed.issubset(phase_df.columns):
        return np.nan, 0

    if resp_signal is None or not np.isfinite(f_resp_hz):
        return np.nan, 0

    t_beats = phase_df[rpeak_sample_col].to_numpy(dtype=float) / sfreq
    ibi = phase_df[ibi_col].to_numpy(dtype=float)

    t_uniform, ibi_uniform = _interp_to_uniform(t_beats, ibi, fs_out=interp_fs)
    if len(t_uniform) < 20:
        return np.nan, len(t_uniform)

    t0 = t_uniform[0]
    t1 = t_uniform[-1]

    s0 = max(0, int(np.floor(t0 * sfreq)))
    s1 = min(len(resp_signal), int(np.ceil(t1 * sfreq)))

    if (s1 - s0) < 20:
        return np.nan, 0

    resp_seg = np.asarray(resp_signal[s0:s1], dtype=float)
    t_resp = np.arange(s0, s1, dtype=float) / sfreq

    f_interp = interp1d(
        t_resp,
        resp_seg,
        kind="linear",
        bounds_error=False,
        fill_value="extrapolate",
    )
    resp_uniform = f_interp(t_uniform)

    f_lo = max(1e-4, f_resp_hz - band_half_width_hz)
    f_hi = f_resp_hz + band_half_width_hz

    ibi_filt = _safe_bandpass(ibi_uniform, interp_fs, f_lo, f_hi, order=4)
    resp_filt = _safe_bandpass(resp_uniform, interp_fs, f_lo, f_hi, order=4)

    if not np.isfinite(ibi_filt).any() or not np.isfinite(resp_filt).any():
        return np.nan, len(t_uniform)

    phi_ibi = np.angle(hilbert(ibi_filt))
    phi_resp = np.angle(hilbert(resp_filt))

    plv = _compute_plv_from_phases(phi_resp, phi_ibi)
    return float(plv) if np.isfinite(plv) else np.nan, len(t_uniform)

def append_phasewise_resp_metrics_to_csv(
    csv_path,
    sfreq,
    resp_signal=None,
    out_path=None,
    valid_col="valid",
    phase_col="phase",
    cycle_col="resp_cycle_idx",
    resp_phase_col="resp_phase_ie",
    rpeak_sample_col="rpeak_sample_int",
    ibi_col="ibi_prev_s",
    band_half_width_hz=0.03,
    interp_fs=4.0,
):
    """
    Compute and append phase-wise respiration-cardiac metrics to one CSV.

    Expected input CSV columns include at least:
      valid, phase, rpeak_sample_int, ibi_prev_s
    and ideally:
      resp_cycle_idx, resp_phase_ie

    Added columns:
      BR_phase_bcpm
      RSA_pv_phase_s
      HF_resp_power_phase
      PLV_resp_phase

    Support columns added:
      f_resp_phase_hz
      hf_band_low_hz
      hf_band_high_hz
      n_cycles_br_used
      n_cycles_rsa_used
      n_points_hf_used
      n_points_plv_used
    """
    df = pd.read_csv(csv_path).copy()

    required = {valid_col, phase_col, rpeak_sample_col, ibi_col}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing columns in {csv_path}: {sorted(missing)}")

    # normalize / coerce
    df["_valid_bool"] = _normalize_valid_series(df[valid_col])
    df[rpeak_sample_col] = pd.to_numeric(df[rpeak_sample_col], errors="coerce")
    df[ibi_col] = pd.to_numeric(df[ibi_col], errors="coerce")

    if cycle_col in df.columns:
        df[cycle_col] = pd.to_numeric(df[cycle_col], errors="coerce")

    work = df.loc[df["_valid_bool"] & df[rpeak_sample_col].notna()].copy()

    metric_cols = [
        "BR_phase_bcpm",
        "RSA_pv_phase_s",
        "HF_resp_power_phase",
        "PLV_resp_phase",
        "f_resp_phase_hz",
        "hf_band_low_hz",
        "hf_band_high_hz",
        "n_cycles_br_used",
        "n_cycles_rsa_used",
        "n_points_hf_used",
        "n_points_plv_used",
    ]

    if work.empty:
        for c in metric_cols:
            df[c] = np.nan

        df.drop(columns=["_valid_bool"], inplace=True, errors="ignore")

        if out_path is None:
            out_path = make_resp_metrics_outpath(csv_path)

        df.to_csv(out_path, index=False)
        return out_path, df

    phase_rows = []

    for phase_value, ph in work.groupby(phase_col, dropna=False):
        ph = ph.sort_values(rpeak_sample_col).copy()

        # 1) BR from cycles, then phase mean
        br_bcpm, f_resp_hz, n_cycles_br = _phase_br_from_cycles(
            ph,
            sfreq=sfreq,
            cycle_col=cycle_col,
            rpeak_sample_col=rpeak_sample_col,
            min_cycles=2,
        )

        # 2) Peak–Valley RSA from cycles, then phase mean
        rsa_pv_s, n_cycles_rsa = _phase_peak_valley_rsa(
            ph,
            cycle_col=cycle_col,
            resp_phase_col=resp_phase_col,
            ibi_col=ibi_col,
        )

        # 3) Resp-centered HF power at phase level
        hf_power, hf_lo, hf_hi, n_points_hf = _phase_resp_centered_hf_power(
            ph,
            sfreq=sfreq,
            f_resp_hz=f_resp_hz,
            rpeak_sample_col=rpeak_sample_col,
            ibi_col=ibi_col,
            band_half_width_hz=band_half_width_hz,
            interp_fs=interp_fs,
        )

        # 4) PLV at phase level
        plv, n_points_plv = _phase_plv(
            ph,
            resp_signal=resp_signal,
            sfreq=sfreq,
            f_resp_hz=f_resp_hz,
            rpeak_sample_col=rpeak_sample_col,
            ibi_col=ibi_col,
            band_half_width_hz=band_half_width_hz,
            interp_fs=interp_fs,
        )

        phase_rows.append({
            phase_col: phase_value,
            "BR_phase_bcpm": np.round(br_bcpm,4) if np.isfinite(br_bcpm) else np.nan,
            "RSA_pv_phase_s": np.round(rsa_pv_s,4) if np.isfinite(rsa_pv_s) else np.nan,
            "HF_resp_power_phase": np.round(hf_power,8) if np.isfinite(hf_power) else np.nan,
            "PLV_resp_phase": np.round(plv,4) if np.isfinite(plv) else np.nan,
            "f_resp_phase_hz": np.round(f_resp_hz,4) if np.isfinite(f_resp_hz) else np.nan,
            "hf_band_low_hz": np.round(hf_lo,4) if np.isfinite(hf_lo) else np.nan,
            "hf_band_high_hz": np.round(hf_hi,4) if np.isfinite(hf_hi) else np.nan,
            "n_cycles_br_used": n_cycles_br,
            "n_cycles_rsa_used": n_cycles_rsa,
            "n_points_hf_used": n_points_hf,
            "n_points_plv_used": n_points_plv,
        })

    phase_metrics = pd.DataFrame(phase_rows)

    out_df = df.merge(phase_metrics, on=phase_col, how="left")

    metric_cols = [
        "BR_phase_bcpm",
        "RSA_pv_phase_s",
        "HF_resp_power_phase",
        "PLV_resp_phase",
        "f_resp_phase_hz",
        "hf_band_low_hz",
        "hf_band_high_hz",
        "n_cycles_br_used",
        "n_cycles_rsa_used",
        "n_points_hf_used",
        "n_points_plv_used",
    ]

    # keep phase-wise values only on the first row of each phase
    first_phase_row_mask = ~out_df.duplicated(subset=[phase_col], keep="first")
    out_df.loc[~first_phase_row_mask, metric_cols] = np.nan

    out_df.drop(columns=["_valid_bool"], inplace=True, errors="ignore")

    if out_path is None:
        out_path = make_resp_metrics_outpath(csv_path)

    out_df.to_csv(out_path, index=False)
    return out_path, out_df

def batch_append_phasewise_resp_metrics_from_fifs(
    fif_paths,
    hrv_processed_dir,
    resp_filter_band,
    pairer_func=None,
    fif2phaseintervals_func=None,
    compute_resp_peaks_for_one_raw_func=None,
    band_half_width_hz=0.03,
    interp_fs=4.0,
    verbose=True,
):
    """
    Batch-process all paired control/deep FIFs and append phase-wise resp metrics
    to their matching *_hrv_qc_processed.csv files.

    This expects your existing helpers to already be defined:
      - pair_control_deep(...)
      - fif2phaseintervals(...)
      - compute_resp_peaks_for_one_raw(...)

    Mapping used:
      FIF:
        DeerghaPraaNaVishaya_001_control_l0.05_h40_fd.fif
      CSV:
        DeerghaPraaNaVishaya_001_control_l0.05_h40_hrv_qc_processed.csv

    Output:
      DeerghaPraaNaVishaya_001_control_l0.05_h40_hrv_qc_resp_metrics.csv
    """
    if pairer_func is None:
        pairer_func = pair_control_deep
    if fif2phaseintervals_func is None:
        fif2phaseintervals_func = fif2phaseintervals
    if compute_resp_peaks_for_one_raw_func is None:
        compute_resp_peaks_for_one_raw_func = compute_resp_peaks_for_one_raw

    results = []
    pairs = pairer_func(np.sort(fif_paths))

    for sid, control_path, deep_path in pairs:
        if verbose:
            print(f"\n=== {sid} ===")

        # ----------------------------------------------------
        # Load raws and phase intervals using your own helpers
        # ----------------------------------------------------
        raw_c, phase_c = fif2phaseintervals_func(control_path)
        raw_d, phase_d = fif2phaseintervals_func(deep_path)

        sfreq_c = float(raw_c.info["sfreq"])
        sfreq_d = float(raw_d.info["sfreq"])

        if sfreq_c != sfreq_d:
            raise ValueError(f"Sampling rates differ for {sid}: {sfreq_c} vs {sfreq_d}")

        sfreq = sfreq_c

        # ----------------------------------------------------
        # Compute respiration signal using your own pipeline
        # ----------------------------------------------------
        cdat = compute_resp_peaks_for_one_raw_func(raw_c, control_path, sfreq, resp_filter_band)
        ddat = compute_resp_peaks_for_one_raw_func(raw_d, deep_path, sfreq, resp_filter_band)

        resp_c = cdat["resp_signal"]
        resp_d = ddat["resp_signal"]

        # ----------------------------------------------------
        # Deterministic FIF -> CSV mapping
        # ----------------------------------------------------
        csv_c = fif_to_hrv_csv_path(control_path, hrv_processed_dir)
        csv_d = fif_to_hrv_csv_path(deep_path, hrv_processed_dir)

        out_c = make_resp_metrics_outpath(csv_c)
        out_d = make_resp_metrics_outpath(csv_d)

        # ----------------------------------------------------
        # Control
        # ----------------------------------------------------
        out_path_c, _ = append_phasewise_resp_metrics_to_csv(
            csv_path=csv_c,
            sfreq=sfreq,
            resp_signal=resp_c,
            out_path=out_c,
            band_half_width_hz=band_half_width_hz,
            interp_fs=interp_fs,
        )
        results.append(out_path_c)
        if verbose:
            print("Saved control:", out_path_c)

        # ----------------------------------------------------
        # Deep
        # ----------------------------------------------------
        out_path_d, _ = append_phasewise_resp_metrics_to_csv(
            csv_path=csv_d,
            sfreq=sfreq,
            resp_signal=resp_d,
            out_path=out_d,
            band_half_width_hz=band_half_width_hz,
            interp_fs=interp_fs,
        )
        results.append(out_path_d)
        if verbose:
            print("Saved deep:", out_path_d)

    return results

def _parse_subject_condition_from_resp_filename(csv_path):
    """
    Example filenames:
      DeerghaPraaNaVishaya_001_control_l0.05_h40_hrv_qc_resp_metrics.csv
      DeerghaPraaNaVishaya_007_deep_l0.05_h40_hrv_qc_manual_resp_metrics.csv

    Returns
    -------
    subject : str
    condition : str
    """
    name = os.path.basename(csv_path)

    m = re.search(r"(DeerghaPraaNaVishaya|pilot)_(\d+)_(control|deep)_", name, flags=re.IGNORECASE)
    if not m:
        raise ValueError(f"Could not parse subject/condition from filename: {name}")

    subject = m.group(2)
    condition = m.group(3).lower()
    return subject, condition

def _collect_phasewise_resp_rows_from_file(csv_path):
    """
    Extract exactly one filled resp-metric row per phase from a resp-metrics CSV.
    Uses only rows where the phasewise metrics were actually written.
    """

    resp_cols = [
        "BR_phase_bcpm",
        "RSA_pv_phase_s",
        "HF_resp_power_phase",
        "PLV_resp_phase",
        "f_resp_phase_hz",
        "hf_band_low_hz",
        "hf_band_high_hz",
        "n_cycles_br_used",
        "n_cycles_rsa_used",
        "n_points_hf_used",
        "n_points_plv_used",
    ]

    df = pd.read_csv(csv_path)

    needed = {"phase"} | set(resp_cols)
    missing = needed - set(df.columns)
    if missing:
        raise ValueError(f"Missing columns in {csv_path}: {sorted(missing)}")

    subject, condition = _parse_subject_condition_from_resp_filename(csv_path)

    # only rows where the phasewise metrics were actually written
    # BR_phase_bcpm is a good anchor because it is phasewise and should be filled on the kept row
    filled = df.loc[df["BR_phase_bcpm"].notna(), ["phase"] + resp_cols].copy()

    if filled.empty:
        return pd.DataFrame(columns=["subject", "condition", "phase"] + resp_cols)

    # keep first filled row per phase
    filled = filled.drop_duplicates(subset=["phase"], keep="first").copy()

    filled.insert(0, "condition", condition)
    filled.insert(0, "subject", str(subject).zfill(3))

    return filled

def append_resp_metrics_to_phase_hrv_summary(
    phase_hrv_summary_csv,
    resp_metrics_dir,
    out_path=None,
    resp_file_pattern="*_resp_metrics.csv",
):
    """
    Merge phase-wise RespHRV metrics into DeerghaPraaNa_phase_hrv_summmary.csv

    Parameters
    ----------
    phase_hrv_summary_csv : str
        Path to DeerghaPraaNa_phase_hrv_summmary.csv
    resp_metrics_dir : str
        Directory containing:
          *_hrv_qc_resp_metrics.csv
          *_hrv_qc_manual_resp_metrics.csv
    out_path : str or None
        Output CSV path.
        If None, saves next to input summary as:
          DeerghaPraaNa_phase_hrv_resp_summmary.csv
    """
    summary_df = pd.read_csv(phase_hrv_summary_csv).copy()

    required_summary_cols = {
        "subject", "condition", "phase",
        "mean_hr", "mean_ibi", "rmssd", "sdnn", "cvrmssd",
        "lf_power", "hf_power", "lf_hf_ratio", "SAI", "PAI", "SAI_PAI"
    }
    missing_summary = required_summary_cols - set(summary_df.columns)
    if missing_summary:
        raise ValueError(
            f"Missing required columns in summary CSV: {sorted(missing_summary)}"
        )

    # Normalize merge keys
    summary_df["subject"] = summary_df["subject"].astype(str).str.extract(r"(\d+)")[0].str.zfill(3)
    summary_df["condition"] = summary_df["condition"].astype(str).str.strip().str.lower()
    summary_df["phase"] = summary_df["phase"].astype(str).str.strip()
    # collect resp rows
    resp_files = sorted(glob.glob(os.path.join(resp_metrics_dir, resp_file_pattern)))
    
    if len(resp_files) == 0:
        raise FileNotFoundError(f"No resp-metrics CSVs found in: {resp_metrics_dir}")

    resp_rows = []
    for f in resp_files:
        one = _collect_phasewise_resp_rows_from_file(f)
        if not one.empty:
            resp_rows.append(one)

    if len(resp_rows) == 0:
        raise ValueError("Resp-metric files were found, but no phase-wise metric rows could be extracted.")

    resp_df = pd.concat(resp_rows, ignore_index=True)

    # Normalize merge keys
    resp_df["subject"] = resp_df["subject"].astype(str).str.extract(r"(\d+)")[0].str.zfill(3)
    resp_df["condition"] = resp_df["condition"].astype(str).str.strip().str.lower()
    resp_df["phase"] = resp_df["phase"].astype(str).str.strip()

    # Safety: there should be max one row per subject-condition-phase
    dup_mask = resp_df.duplicated(subset=["subject", "condition", "phase"], keep=False)
    if dup_mask.any():
        dup_rows = resp_df.loc[dup_mask, ["subject", "condition", "phase"]].drop_duplicates()
        raise ValueError(
            "Duplicate resp rows found for subject-condition-phase combinations:\n"
            f"{dup_rows.to_string(index=False)}"
        )

    merged = summary_df.merge(
        resp_df,
        on=["subject", "condition", "phase"],
        how="left",
        validate="one_to_one"
    )

    if out_path is None:
        out_path = os.path.join(
            resp_metrics_dir,
            "DeerghaPraaNa_phase_hrv_resp_summmary.csv",
        )

    merged.to_csv(out_path, index=False)
    return out_path, merged


def run_respiration_qc_batch(
    fif_paths,
    out_dir,
    neurokit_method="neurokit",
    resp_filter_band=RESP_FILTER_BAND,
):
    """Generate respiration-cycle QC files for complete condition pairs."""
    out_dir = str(out_dir)
    os.makedirs(out_dir, exist_ok=True)
    outputs = []

    for _, control_path, deep_path in pair_control_deep(fif_paths):
        for fif_path in (control_path, deep_path):
            raw, phase_intervals = fif2phaseintervals(fif_path)
            sfreq = float(raw.info["sfreq"])
            resp = compute_resp_peaks_for_one_raw(
                raw,
                fif_path,
                sfreq,
                resp_filter_band,
            )
            qc = run_resp_qc_and_save(
                resp_signal=resp["resp_signal"],
                fs=sfreq,
                fif_path=fif_path,
                phase_trap=resp["phase_trap"],
                exp_onsets=resp["exp_onsets"],
                insp_onsets=resp["insp_onsets"],
                out_dir=out_dir,
            )
            outputs.append(qc)

    return outputs


def run_rpeak_qc_batch(
    fif_paths,
    out_dir,
    neurokit_method="neurokit",
    qc_parameters=None,
):
    """Run the authoritative cell-46 R-peak QC implementation for each FIF."""
    out_dir = str(out_dir)
    os.makedirs(out_dir, exist_ok=True)
    parameters = dict(RPEAK_QC_PARAMETERS)
    if qc_parameters:
        parameters.update(qc_parameters)

    outputs = []
    for fif_path in sorted(fif_paths):
        raw, phase_intervals = fif2phaseintervals(fif_path)
        sfreq = float(raw.info["sfreq"])
        ecg = raw.get_data(picks="EKG1")[0]
        ecg_clean, rpeaks = detect_rpeaks_neurokit(
            ecg,
            sfreq,
            method=neurokit_method,
        )

        output_name = os.path.basename(fif_path).replace(
            "_fd.fif",
            "_rpeaks_qc.csv",
        )
        if output_name == os.path.basename(fif_path):
            output_name = os.path.basename(fif_path).replace(
                ".fif",
                "_rpeaks_qc.csv",
            )

        output_path = os.path.join(out_dir, output_name)
        qc_df = qc_rpeaks_and_save_csv(
            ecg=ecg_clean,
            rpeaks=rpeaks,
            sfreq=sfreq,
            out_csv_path=output_path,
            phase_intervals=phase_intervals,
            **parameters,
        )
        outputs.append((output_path, qc_df))

    return outputs


def build_respiration_validity_summary(
    fif_paths,
    qc_dir,
    out_path=None,
    phases=PHASES,
):
    """Summarize phasewise respiration-cycle validity across recordings."""
    rows = []
    for fif_path in sorted(fif_paths):
        qc_csv_path = qc_csv_path_for_fif(
            fif_path,
            str(qc_dir),
            signal_type="resp",
        )
        if not os.path.exists(qc_csv_path):
            continue
        _, phase_intervals = fif2phaseintervals(fif_path)
        per_phase = resp_cycles_summary_by_phase(
            qc_csv_path,
            phase_intervals,
            phases,
            use_lenient=True,
        )
        rows.append({"file": os.path.basename(fif_path), **per_phase})

    summary = pd.DataFrame(rows)
    if out_path is None:
        out_path = Path(qc_dir) / "resp_cycle_validity_summary_by_phase.csv"
    summary.to_csv(out_path, index=False)
    return Path(out_path), summary


def compute_and_save_phase_hrv(qc_processed_dir, out_path=None):
    """Compute conventional phasewise HRV and save the canonical summary."""
    hrv_df = compute_hrv_for_all(str(qc_processed_dir))
    if out_path is None:
        out_path = (
            Path(qc_processed_dir)
            / "DeerghaPraaNa_phase_hrv_summary.csv"
        )
    hrv_df.to_csv(out_path, index=False)
    return Path(out_path), hrv_df


def append_canonical_resp_metrics(
    fif_paths,
    hrv_processed_dir,
    resp_filter_band=RESP_FILTER_BAND,
    band_half_width_hz=0.03,
    interp_fs=4.0,
    verbose=True,
):
    """Append full-phase respiration-linked HRV metrics to processed files."""
    return batch_append_phasewise_resp_metrics_from_fifs(
        fif_paths=fif_paths,
        hrv_processed_dir=str(hrv_processed_dir),
        resp_filter_band=resp_filter_band,
        pairer_func=pair_control_deep,
        fif2phaseintervals_func=fif2phaseintervals,
        compute_resp_peaks_for_one_raw_func=compute_resp_peaks_for_one_raw,
        band_half_width_hz=band_half_width_hz,
        interp_fs=interp_fs,
        verbose=verbose,
    )

# Historical global names retained for exact function compatibility.
resp_filter_band = RESP_FILTER_BAND
resp_filter_order = RESP_FILTER_ORDER


def build_phase_timeline(phase_intervals, phases=PHASES):
    """Concatenate recorded phases into one continuous display timeline."""
    phase_tl = {}
    cursor = 0.0

    for phase in phases:
        if phase not in phase_intervals:
            continue

        start, end = phase_intervals[phase]
        duration = float(end) - float(start)

        if duration <= 0:
            continue

        phase_tl[phase] = (cursor, cursor + duration)
        cursor += duration

    return phase_tl, cursor


def to_phase_timeline_times(
    times,
    phase_intervals,
    phase_tl,
    phases=PHASES,
):
    """Map recording timestamps onto the concatenated phase timeline."""
    times = np.asarray(times, dtype=float)
    mapped = np.full_like(times, np.nan, dtype=float)
    keep = np.zeros(times.shape, dtype=bool)

    for phase in phases:
        if phase not in phase_intervals or phase not in phase_tl:
            continue

        start, end = phase_intervals[phase]
        timeline_start, _ = phase_tl[phase]

        within_phase = (times >= start) & (times <= end)

        if not np.any(within_phase):
            continue

        mapped[within_phase] = (
            timeline_start + times[within_phase] - start
        )
        keep |= within_phase

    return mapped, keep
