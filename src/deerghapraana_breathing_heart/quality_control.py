"""Interactive signal quality-control tools.

These functions are separated from the deterministic preprocessing pipeline
because they create diagnostic figures or require explicit human decisions.
"""

from __future__ import annotations

import glob
import os
import re
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from dash import Dash, Input, Output, State, dcc, html, no_update
from plotly.subplots import make_subplots

try:
    from dash import Patch
    HAS_PATCH = True
except Exception:
    HAS_PATCH = False

from .preprocessing import (
    PHASES,
    build_phase_timeline,
    compute_resp_peaks_for_one_raw,
    exp_peak_validity_from_cycles,
    fif2phaseintervals,
    qc_csv_path_for_fif,
    to_phase_timeline_times,
)

PHASE_COLORS = {
    "rs1": "rgba(255,180,180,0.6)",
    "rs2": "rgba(173,216,230,0.6)",
    "train1": "rgba(255,235,150,0.6)",
    "test1": "rgba(180,235,180,0.6)",
    "train2": "rgba(255,235,150,0.6)",
    "test2": "rgba(180,235,180,0.6)",
    "rs3": "rgba(255,180,180,0.6)",
    "rs4": "rgba(173,216,230,0.6)",
}


def add_phase_shading_timeline(fig, phase_tl, row, col=1):
    for ph in PHASES:
        if ph not in phase_tl:
            continue
        x0, x1 = phase_tl[ph]
        if x1 <= x0:
            continue

        fig.add_vrect(
            x0=float(x0), x1=float(x1),
            fillcolor=PHASE_COLORS.get(ph, "rgba(220,220,220,0.18)"),
            opacity=1.0,
            line_width=0,
            layer="below",
            row=row, col=col
        )

        fig.add_annotation(
            x=float(x0) + 0.01 * (float(x1) - float(x0)),
            y=0.98,
            xref=f"x{'' if row == 1 else row}",
            yref=f"y{'' if row == 1 else row} domain",
            text=ph,
            showarrow=False,
            font=dict(size=11),
            bgcolor="rgba(255,255,255,0.70)",
            bordercolor="rgba(0,0,0,0.15)",
            borderwidth=1,
            row=row, col=col
        )

def resp_qc_cycles_csv_path_for_fif(fif_path: str, sai_pai_dir: str) -> str:
    base = os.path.basename(fif_path)
    name = base.replace("_fd.fif", "_resp_qc_cycles.csv")
    if name == base:
        name = base.replace(".fif", "_resp_qc_cycles.csv")
    return os.path.join(sai_pai_dir, name)

def load_qc_resp_cycles(cycles_csv_path: str):
    """
    Returns cycle_df with at least:
      cycle_idx, exp0_time_s, exp1_time_s, valid
    """
    cyc = pd.read_csv(cycles_csv_path)
    req = {"cycle_idx", "exp0_time_s", "exp1_time_s", "valid"}
    missing = req - set(cyc.columns)
    if missing:
        raise ValueError(f"Resp cycles QC missing columns {missing}: {cycles_csv_path}")
    return cyc

def scale_phase_trap_to_resp(phase_trap, resp, low_q=0.05, high_q=0.95):
    """
    Scale phase_trap (0..2pi) into the resp amplitude range, so it never exceeds peaks.
    Uses robust y-limits from resp quantiles.
    """
    resp = np.asarray(resp, dtype=float)
    ph = np.asarray(phase_trap, dtype=float)

    y0 = float(np.nanquantile(resp, low_q))
    y1 = float(np.nanquantile(resp, high_q))
    if not np.isfinite(y0) or not np.isfinite(y1) or y1 <= y0:
        y0 = float(np.nanmin(resp))
        y1 = float(np.nanmax(resp))
        if not np.isfinite(y0) or not np.isfinite(y1) or y1 <= y0:
            return np.full_like(ph, np.nan)

    # Normalize phase to [0,1] (ignore NaNs)
    out = np.full_like(ph, np.nan, dtype=float)
    m = np.isfinite(ph)
    if np.any(m):
        ph01 = (ph[m] % (2*np.pi)) / (2*np.pi)  # 0..1
        out[m] = y0 + ph01 * (y1 - y0)
    return out

def _add_phase_interval_background(fig, row, phase_intervals, default_color="rgba(200,200,200,0.10)"):
    """
    phase_intervals: dict like {"rs1": (start_s, end_s), ...}
    Adds a small number of vrects -> fast.
    """
    for name, (st, et) in phase_intervals.items():
        if st is None or et is None:
            continue
        if not np.isfinite(st) or not np.isfinite(et) or et <= st:
            continue

        key = str(name).lower()
        color = PHASE_COLORS.get(key, default_color)

        fig.add_vrect(
            x0=float(st), x1=float(et),
            fillcolor=color,
            opacity=1.0,
            line_width=0,
            layer="below",
            row=row, col=1
        )

        # Optional label at top (comment out if you don’t want text)
        fig.add_annotation(
            x=(st + et) / 2.0, y=1.02,
            xref=("x" if row == 1 else "x2"),
            yref="paper",
            text=str(name),
            showarrow=False,
            font=dict(size=12),
        )

def _stem_from_fif(fif_path: str) -> str:
    """
    Consistent filename stem.
    """
    bn = os.path.basename(fif_path)
    # keep your convention but be robust
    if bn.endswith(".fif"):
        bn = bn[:-4]
    return bn.replace("_fd", "")

def _shared_stem(control_fif, deep_fif):
    # strip _control_ / _deep_ token only
    s = _stem_from_fif(control_fif)
    s = s.replace("_control_", "_").replace("_deep_", "_")
    return s

def _phase_bins_from_trap(phase_trap):
    ph = np.asarray(phase_trap, dtype=float)
    out = np.full(ph.shape, -1, dtype=int)
    finite = np.isfinite(ph)
    if finite.any():
        deg = (ph[finite] % (2*np.pi)) * (180.0 / np.pi)
        b = np.floor(deg / 45.0).astype(int)
        b[b == 8] = 7
        out[finite] = b
    return out

def _contiguous_runs(a):
    a = np.asarray(a)
    if a.size == 0:
        return []
    runs = []
    s = 0
    for i in range(1, len(a)):
        if a[i] != a[i-1]:
            runs.append((s, i-1, a[i-1]))
            s = i
    runs.append((s, len(a)-1, a[-1]))
    return runs

def plot_control_deep_resppeaks_one_html(
    control_data, deep_data,
    phase_intervals_control, phase_intervals_deep,
    out_dir, out_stem
):
    # Each row has secondary y-axis so we can overlay phase_trap without compressing resp amplitude
    fig = make_subplots(
        rows=2, cols=1,
        shared_xaxes=False,
        vertical_spacing=0.10,
        row_heights=[0.50, 0.50],
        subplot_titles=["Control", "Deep"],
        specs=[[{"secondary_y": True}], [{"secondary_y": True}]]
    )

    def _add_panel(row, data, phase_intervals, label):
        fs = float(data["fs"])
        resp = np.asarray(data["resp_signal"], dtype=float)
        phase_trap = np.asarray(data["phase_trap"], dtype=float)
        exp_on = np.asarray(data["exp_onsets"], dtype=int)
        insp_on = np.asarray(data["insp_onsets"], dtype=float)
        insp_on = insp_on[np.isfinite(insp_on)].astype(int)

        t = np.arange(len(resp)) / fs

        # --- Background: experimental phases ---
        _add_phase_interval_background(fig, row=row, phase_intervals=phase_intervals)

        # --- Resp trace (primary y) ---
        fig.add_trace(
            go.Scatter(x=t, y=resp, mode="lines", name=f"{label}: Resp"),
            row=row, col=1, secondary_y=False
        )

        # exp peaks
        if exp_on.size:
            exp_on = exp_on[(exp_on >= 0) & (exp_on < len(resp))]
            fig.add_trace(
                go.Scatter(
                    x=t[exp_on], y=resp[exp_on],
                    mode="markers", name=f"{label}: Exp",
                    marker=dict(symbol="triangle-up", size=9)
                ),
                row=row, col=1, secondary_y=False
            )

        # insp onsets
        if insp_on.size:
            insp_on = insp_on[(insp_on >= 0) & (insp_on < len(resp))]
            fig.add_trace(
                go.Scatter(
                    x=t[insp_on], y=resp[insp_on],
                    mode="markers", name=f"{label}: Insp",
                    marker=dict(symbol="circle", size=8)
                ),
                row=row, col=1, secondary_y=False
            )

        # --- Phase trapezoid overlay (secondary y) ---
        # Optional: mask NaNs so the line breaks cleanly
        ph = phase_trap.copy()
        ph[~np.isfinite(ph)] = np.nan

        fig.add_trace(
            go.Scatter(
                x=t, y=ph,
                mode="lines",
                name=f"{label}: Phase_trap",
                line=dict(width=2),
            ),
            row=row, col=1, secondary_y=True
        )

        fig.update_xaxes(title_text="Time (s)", row=row, col=1)
        fig.update_yaxes(title_text="Resp amplitude", row=row, col=1, secondary_y=False)
        fig.update_yaxes(title_text="Phase_trap (rad)", row=row, col=1, secondary_y=True, range=[0, 2*np.pi])

    _add_panel(1, control_data, phase_intervals_control, "Control")
    _add_panel(2, deep_data,    phase_intervals_deep,    "Deep")

    fig.update_layout(
        title=f"RespPeaks QC: {out_stem}",
        height=950,
        hovermode="x unified",
        legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="left", x=0.0)
    )

    html_dir = os.path.join(out_dir, "resp_peak_plots")
    os.makedirs(html_dir, exist_ok=True)

    html_path = os.path.join(html_dir, f"{out_stem}_control_deep_resppeaks_QC.html")
    fig.write_html(html_path, include_plotlyjs="cdn")
    return html_path

def plot_resp_with_qc_like_ecg(
    sid, control_path, deep_path,
    sai_pai_dir, html_dir,
    neurokit_method="neurokit",
    plot_ds=4
):
    raw_c, phase_c = fif2phaseintervals(control_path)
    raw_d, phase_d = fif2phaseintervals(deep_path)

    sfreq = float(raw_c.info["sfreq"])
    if float(raw_d.info["sfreq"]) != sfreq:
        raise ValueError(f"Sampling rates differ for {sid}: {sfreq} vs {raw_d.info['sfreq']}")

    global resp_filter_band
    # --- compute resp peaks/trap using your pipeline ---
    cdat = compute_resp_peaks_for_one_raw(raw_c, control_path, sfreq, resp_filter_band)
    ddat = compute_resp_peaks_for_one_raw(raw_d, deep_path, sfreq, resp_filter_band)

    resp_c = cdat["resp_signal"]
    resp_d = ddat["resp_signal"]

    # Optional: use NeuroKit for peak detection instead of your pipeline (for better alignment with phase_trap)
    def nk_resp_peaks(signal, fs):
        try:
            rsp = nk.rsp_process(signal, sampling_rate=fs)
            peaks = rsp[1]["RSP_Peaks"]
            troughs = rsp[1]["RSP_Troughs"]
        except Exception:
            peaks = np.array([], dtype=int)
            troughs = np.array([], dtype=int)
        return peaks, troughs

    nk_peaks_c, nk_troughs_c = nk_resp_peaks(resp_c, sfreq)
    nk_peaks_d, nk_troughs_d = nk_resp_peaks(resp_d, sfreq)

    nk_pt_c = nk_peaks_c / sfreq
    nk_pt_d = nk_peaks_d / sfreq

    nk_tt_c = nk_troughs_c / sfreq
    nk_tt_d = nk_troughs_d / sfreq


    ########### --- your pipeline outputs ---

    phase_trap_c = cdat["phase_trap"]
    phase_trap_d = ddat["phase_trap"]

    exp_c = cdat["exp_onsets"]
    exp_d = ddat["exp_onsets"]

    pol_c = cdat["polarity_sign"]
    pol_d = ddat["polarity_sign"]

    # --- load cycles QC for validity ---
    qc_c = resp_qc_cycles_csv_path_for_fif(control_path, sai_pai_dir)
    qc_d = resp_qc_cycles_csv_path_for_fif(deep_path, sai_pai_dir)
    if not os.path.exists(qc_c):
        raise FileNotFoundError(f"Resp QC cycles CSV not found for control: {qc_c}")
    if not os.path.exists(qc_d):
        raise FileNotFoundError(f"Resp QC cycles CSV not found for deep: {qc_d}")

    cyc_c = load_qc_resp_cycles(qc_c)
    cyc_d = load_qc_resp_cycles(qc_d)

    #print(cyc_c[["has_insp","cycle_len_ok","weak_cycle","phase_finite_frac","valid_lenient"]].mean(numeric_only=True))
    #print(cyc_c["valid_lenient"].value_counts(dropna=False).head(10))

    exp_t_c, valid_c, reason_c = exp_peak_validity_from_cycles(exp_c, sfreq, cyc_c)
    
    exp_t_d, valid_d, reason_d = exp_peak_validity_from_cycles(exp_d, sfreq, cyc_d)

    # --- build phase timelines ---
    phase_tl_c, _ = build_phase_timeline(phase_c, phases=PHASES)
    phase_tl_d, _ = build_phase_timeline(phase_d, phases=PHASES)


    ### Optional: map NeuroKit peaks to phase timeline for plotting (keep only those that fall into valid phase intervals)
    nk_px_c, nk_keep_c = to_phase_timeline_times(nk_pt_c, phase_c, phase_tl_c, phases=PHASES)
    nk_px_d, nk_keep_d = to_phase_timeline_times(nk_pt_d, phase_d, phase_tl_d, phases=PHASES)

    nk_tx_c, nk_tkeep_c = to_phase_timeline_times(nk_tt_c, phase_c, phase_tl_c, phases=PHASES)
    nk_tx_d, nk_tkeep_d = to_phase_timeline_times(nk_tt_d, phase_d, phase_tl_d, phases=PHASES)

    nk_px_c = nk_px_c[nk_keep_c]
    nk_px_d = nk_px_d[nk_keep_d]

    nk_tx_c = nk_tx_c[nk_tkeep_c]
    nk_tx_d = nk_tx_d[nk_tkeep_d]


    # --- map resp to phase timeline ---
    times_c = np.arange(resp_c.size) / sfreq
    times_d = np.arange(resp_d.size) / sfreq

    x_c, keep_c = to_phase_timeline_times(times_c, phase_c, phase_tl_c, phases=PHASES)
    x_d, keep_d = to_phase_timeline_times(times_d, phase_d, phase_tl_d, phases=PHASES)

    resp_c_phase = resp_c.astype(float).copy()
    resp_d_phase = resp_d.astype(float).copy()
    resp_c_phase[~keep_c] = np.nan
    resp_d_phase[~keep_d] = np.nan

    # optional: flip polarity so peaks are positive for better visual alignment with phase trapezoid
    resp_c_phase *= pol_c
    resp_d_phase *= pol_d

    # --- trapezoid scaled into resp amplitude range (so it never exceeds peaks) ---
    trap_c_scaled = scale_phase_trap_to_resp(phase_trap_c, resp_c_phase)
    trap_d_scaled = scale_phase_trap_to_resp(phase_trap_d, resp_d_phase)
    trap_c_scaled[~keep_c] = np.nan
    trap_d_scaled[~keep_d] = np.nan

    # --- map exp-peak times to phase timeline (keep original time for hover) ---
    exp_x_c, ek_c = to_phase_timeline_times(exp_t_c, phase_c, phase_tl_c, phases=PHASES)
    exp_x_d, ek_d = to_phase_timeline_times(exp_t_d, phase_d, phase_tl_d, phases=PHASES)

    exp_x_c = exp_x_c[ek_c]
    exp_x_d = exp_x_d[ek_d]
    exp_t_c_f = exp_t_c[ek_c]
    exp_t_d_f = exp_t_d[ek_d]
    valid_c_f = valid_c[ek_c]
    valid_d_f = valid_d[ek_d]
    reason_c_f = reason_c[ek_c]
    reason_d_f = reason_d[ek_d]

    # amplitudes at exp peaks (bounds safe)
    exp_samp_c = exp_c[: exp_t_c.size]  # align
    exp_samp_d = exp_d[: exp_t_d.size]
    exp_samp_c = exp_samp_c[ek_c]
    exp_samp_d = exp_samp_d[ek_d]

    exp_amp_c = resp_c[exp_samp_c]
    exp_amp_d = resp_d[exp_samp_d]

    # --- downsample for plotting ---
    x_c_plot = x_c[::plot_ds]
    x_d_plot = x_d[::plot_ds]
    resp_c_plot = resp_c_phase[::plot_ds]
    resp_d_plot = resp_d_phase[::plot_ds]
    trap_c_plot = trap_c_scaled[::plot_ds]
    trap_d_plot = trap_d_scaled[::plot_ds]

    # amplitudes at NeuroKit peaks (bounds safe)

    nk_amp_pc = resp_c_phase[nk_peaks_c][:len(nk_px_c)]
    nk_amp_pd = resp_d_phase[nk_peaks_d][:len(nk_px_d)]

    nk_amp_tc = resp_c_phase[nk_troughs_c][:len(nk_tx_c)]
    nk_amp_td = resp_d_phase[nk_troughs_d][:len(nk_tx_d)]

    fig = make_subplots(
        rows=2, cols=1,
        shared_xaxes=True,
        vertical_spacing=0.08,
        subplot_titles=("Control (RESP)", "Deep (RESP)")
    )

    # Resp traces
    fig.add_trace(
        go.Scatter(x=x_c_plot, y=resp_c_plot, mode="lines",
                   line=dict(width=1), showlegend=False, hoverinfo="skip"),
        row=1, col=1
    )
    fig.add_trace(
        go.Scatter(x=x_d_plot, y=resp_d_plot, mode="lines",
                   line=dict(width=1), showlegend=False, hoverinfo="skip"),
        row=2, col=1
    )

    # NEUROKIT peaks (optional, for better alignment with phase_trap)
    fig.add_trace(
        go.Scatter(
            x=nk_px_c,
            y=nk_amp_pc,
            mode="markers",
            marker=dict(size=6, symbol="x", color="purple"),
            name="NK peaks",
            legendgroup="nk",
            visible="legendonly",
        ),
        row=1, col=1
    )

    fig.add_trace(
        go.Scatter(
            x=nk_px_d,
            y=nk_amp_pd,
            mode="markers",
            marker=dict(size=6, symbol="x", color="purple"),
            name="NK peaks",
            legendgroup="nk",
            visible="legendonly",
            showlegend=False,
        ),
        row=2, col=1
    )


    fig.add_trace(
        go.Scatter(
            x=nk_tx_c,
            y=nk_amp_tc,
            mode="markers",
            marker=dict(size=6, symbol="triangle-down", color="green"),
            name="NK troughs",
            legendgroup="nk",
            visible="legendonly",
        ),
    row=1, col=1
    )

    fig.add_trace(
        go.Scatter(
            x=nk_tx_d,
            y=nk_amp_td,
            mode="markers",
            marker=dict(size=6, symbol="triangle-down", color="green"),
            name="NK troughs",
            legendgroup="nk",
            visible="legendonly",
            showlegend=False,
        ),
        row=2, col=1
    )

    # Trapezoid overlay (scaled into resp range)
    fig.add_trace(
        go.Scatter(x=x_c_plot, y=trap_c_plot, mode="lines",
                   line=dict(width=1, dash="dot"), showlegend=False, hoverinfo="skip"),
        row=1, col=1
    )
    fig.add_trace(
        go.Scatter(x=x_d_plot, y=trap_d_plot, mode="lines",
                   line=dict(width=1, dash="dot"), showlegend=False, hoverinfo="skip"),
        row=2, col=1
    )

    # VALID exp peaks
    vc = (valid_c_f == True)
    vd = (valid_d_f == True)

    fig.add_trace(
        go.Scatter(
            x=exp_x_c[vc], y=exp_amp_c[vc],
            mode="markers",
            marker=dict(size=6, symbol="circle"),
            showlegend=False,
            customdata=np.c_[exp_t_c_f[vc]],
            hovertemplate="Exp peak<br>t=%{customdata[0]:.3f} s<extra></extra>",
        ),
        row=1, col=1
    )

    fig.add_trace(
        go.Scatter(
            x=exp_x_d[vd], y=exp_amp_d[vd],
            mode="markers",
            marker=dict(size=6, symbol="circle"),
            showlegend=False,
            customdata=np.c_[exp_t_d_f[vd]],
            hovertemplate="Exp peak<br>t=%{customdata[0]:.3f} s<extra></extra>",
        ),
        row=2, col=1
    )

    # INVALID exp peaks (cycle invalid)
    ic = (valid_c_f == False)
    idd = (valid_d_f == False)

    fig.add_trace(
        go.Scatter(
            x=exp_x_c[ic], y=exp_amp_c[ic],
            mode="markers+text",
            marker=dict(size=12, symbol="circle-open"),
            text=[""] * int(np.sum(ic)),
            showlegend=False,
            customdata=np.c_[exp_t_c_f[ic], reason_c_f[ic]],
            hovertemplate="INVALID Exp peak<br>t=%{customdata[0]:.3f} s<br>reason=%{customdata[1]}<extra></extra>",
        ),
        row=1, col=1
    )

    fig.add_trace(
        go.Scatter(
            x=exp_x_d[idd], y=exp_amp_d[idd],
            mode="markers+text",
            marker=dict(size=12, symbol="circle-open"),
            text=[""] * int(np.sum(idd)),
            showlegend=False,
            customdata=np.c_[exp_t_d_f[idd], reason_d_f[idd]],
            hovertemplate="INVALID Exp peak<br>t=%{customdata[0]:.3f} s<br>reason=%{customdata[1]}<extra></extra>",
        ),
        row=2, col=1
    )

    # Phase shading (EXPERIMENTAL phases)
    add_phase_shading_timeline(fig, phase_tl_c, row=1, col=1)
    add_phase_shading_timeline(fig, phase_tl_d, row=2, col=1)

    fig.update_layout(
        title=f"Resp with QC peaks — Subject {sid}",
        template="plotly_white",
        height=820,
        margin=dict(l=60, r=20, t=95, b=60),
    )

    fig.update_yaxes(title_text="Amplitude", row=1, col=1)
    fig.update_yaxes(title_text="Amplitude", row=2, col=1)
    fig.update_xaxes(title_text="Phase timeline (concatenated phases)", row=2, col=1)

    fig.update_xaxes(rangeslider=dict(visible=True), row=2, col=1)
    fig.update_yaxes(fixedrange=False, row=1, col=1)
    fig.update_yaxes(fixedrange=False, row=2, col=1)

    out_html = f"{re.sub(r'[^A-Za-z0-9._-]+', '_', sid)}_control_deep_resppeaks_QC.html"
    fig.write_html(os.path.join(html_dir, out_html), include_plotlyjs="cdn")
    return out_html

def load_qc_rpeaks(qc_csv_path: str, sfreq: float, ecg: np.ndarray):
    """
    Returns:
      rpeak_t (seconds, from file if present else sample/sfreq)
      rpeak_amp (ecg at sample indices)
      valid (bool array)
      reason (str array)
    """
    q = pd.read_csv(qc_csv_path)

    # Use sample indices if available (preferred; allows accurate amp extraction)
    sample_col = None
    for c in ["rpeak_sample_int", "rpeak_sample"]:
        if c in q.columns:
            sample_col = c
            break
    if sample_col is None:
        raise ValueError(f"QC CSV missing rpeak sample column: {qc_csv_path}")

    r_samples = q[sample_col].to_numpy()
    # ensure integer, drop invalid sentinel if present
    r_samples = np.asarray(r_samples)
    r_samples = r_samples[np.isfinite(r_samples)]
    r_samples = r_samples.astype(int)

    # time in seconds: prefer 'rpeaks' column if present
    if "rpeaks" in q.columns:
        r_t = q.loc[np.isfinite(q[sample_col]), "rpeaks"].to_numpy(dtype=float)
        # align with r_samples length (in case of NaNs in sample col)
        r_t = r_t[: r_samples.size]
    else:
        r_t = r_samples / float(sfreq)

    # valid + reason (align to r_samples indices)
    if "valid" not in q.columns:
        raise ValueError(f"QC CSV missing 'valid' column: {qc_csv_path}")
    valid = q.loc[np.isfinite(q[sample_col]), "valid"].astype(bool).to_numpy()
    valid = valid[: r_samples.size]

    reason = None
    if "reason" in q.columns:
        reason = q.loc[np.isfinite(q[sample_col]), "reason"].astype(str).to_numpy()
        reason = reason[: r_samples.size]
    else:
        reason = np.array([""] * r_samples.size, dtype=object)

    # amplitudes from ECG (bounds-safe)
    n = ecg.size
    inb = (r_samples >= 0) & (r_samples < n)
    r_samples = r_samples[inb]
    r_t = r_t[inb]
    valid = valid[inb]
    reason = reason[inb]
    r_amp = ecg[r_samples]

    return r_t, r_amp, valid, reason

def _to_bool_series(s: pd.Series) -> pd.Series:
    """Robust conversion of a 'valid' column to boolean."""
    if s.dtype == bool:
        return s
    # Handle common encodings: 0/1, True/False strings, etc.
    return s.astype(str).str.strip().str.lower().isin(["1", "true", "t", "yes", "y"])

def count_invalid_by_phase(qc_csv_path, phase_intervals, phases):
    df = pd.read_csv(qc_csv_path)

    if "rpeaks" not in df.columns or "valid" not in df.columns:
        raise ValueError(f"Expected columns ['rpeaks','valid'] in {qc_csv_path}, "
                         f"found {list(df.columns)}")

    peak_times = df["rpeaks"].to_numpy(dtype=float)
    valid_mask = _to_bool_series(df["valid"]).to_numpy()

    out = {}
    total_in_any_phase = 0
    total_invalid_in_any_phase = 0

    for ph in phases:
        # Default outputs if phase missing
        out[f"invalid_{ph}_n"] = 0
        out[f"invalid_{ph}_pct"] = np.nan  # keep NaN when phase absent or has 0 peaks

        if ph not in phase_intervals:
            continue

        t0, t1 = phase_intervals[ph]
        in_phase = (peak_times >= t0) & (peak_times <= t1)

        n_in_phase = int(in_phase.sum())
        n_invalid = int((in_phase & ~valid_mask).sum())

        out[f"invalid_{ph}_n"] = n_invalid
        out[f"invalid_{ph}_pct"] = np.round((100.0 * n_invalid / n_in_phase),2) if n_in_phase > 0 else np.nan

        total_in_any_phase += n_in_phase
        total_invalid_in_any_phase += n_invalid

    # Optional overall summary across all phases
    out["peaks_in_any_phase_n"] = total_in_any_phase
    out["invalid_in_any_phase_n"] = total_invalid_in_any_phase
    out["invalid_in_any_phase_pct"] = (
         np.round((100.0 * total_invalid_in_any_phase / total_in_any_phase),2)
        if total_in_any_phase > 0 else np.nan
    )

    return out

def _nearest_idx(x_arr, x0):
    return int(np.argmin(np.abs(np.asarray(x_arr) - float(x0))))

def _phase_timeline_x_to_time(x, phase_intervals, phase_tl, phases=PHASES):
    x = float(x)
    for ph in phases:
        if ph not in phase_tl or ph not in phase_intervals:
            continue
        x0, x1 = phase_tl[ph]
        if x0 <= x <= x1:
            t0, _t1 = phase_intervals[ph]
            return float(t0) + (x - float(x0))
    return np.nan

def _snap_sample_to_local_max(ecg, s0, win_samp):
    lo = max(0, int(s0) - int(win_samp))
    hi = min(ecg.size, int(s0) + int(win_samp) + 1)
    if hi <= lo:
        return int(np.clip(s0, 0, ecg.size - 1))
    return lo + int(np.argmax(ecg[lo:hi]))

def append_manual_peak_row(qc_df, sample_col, s_peak, sfreq, reason="manual_add", valid=True):
    """
    Append a new row to qc_df with the right columns filled.
    Unavailable QC-derived columns are left as NaN.
    """
    new = {c: np.nan for c in qc_df.columns}
    new[sample_col] = int(s_peak)
    if "rpeaks" in qc_df.columns:
        new["rpeaks"] = float(s_peak) / float(sfreq)
    if "valid" in qc_df.columns:
        new["valid"] = bool(valid)
    else:
        qc_df["valid"] = True
        new["valid"] = bool(valid)
    if "reason" in qc_df.columns:
        new["reason"] = str(reason)
    else:
        qc_df["reason"] = ""
        new["reason"] = str(reason)

    qc_df.loc[len(qc_df)] = new
    return qc_df

def find_fif_by_participant_group(fif_paths, participant_group: str) -> str:
    """
    participant_group examples: '081_control', '081_deep'
    Matches by substring in filename (case-insensitive).
    """
    pg = participant_group.lower()
    hits = [p for p in fif_paths if pg in os.path.basename(p).lower()]
    if not hits:
        raise FileNotFoundError(f"No FIF found containing '{participant_group}' in basename.")
    # pick most recent if multiple
    hits = sorted(hits, key=os.path.getmtime, reverse=True)
    return hits[0]

def manual_qc_edit_one_record_mpl(
    participant_group: str,
    fif_paths,
    sai_pai_dir: str,
    ecg_pick="EKG1",
    phases=PHASES,
    plot_ds=2,            # for speed; set 1 for max precision
    add_snap_ms=20,
    toggle_tol_ms=50,     # click tolerance for toggling a peak
    manual_toggle_reason="manual_toggle",
    save_overwrite=False,
):
    """
    Matplotlib manual QC editor:
      - click to move vertical cursor
      - press 'n' to add peak at cursor (snapped)
      - click near peak to toggle valid/invalid
      - press 's' to save, 'q' to quit

    Uses your existing helpers:
      find_fif_by_participant_group, fif2phaseintervals, qc_csv_path_for_fif,
      load_qc_rpeaks, build_phase_timeline, to_phase_timeline_times, PHASES, PHASE_COLORS
    """
    # --- locate files ---
    fif_path = find_fif_by_participant_group(fif_paths, participant_group)
    raw, phase_intervals = fif2phaseintervals(fif_path)
    sfreq = float(raw.info["sfreq"])
    ecg = raw.get_data(picks=[ecg_pick])[0]
    times = np.arange(ecg.size) / sfreq

    qc_csv_path = qc_csv_path_for_fif(fif_path, sai_pai_dir, signal_type="rpeaks")
    if not os.path.exists(qc_csv_path):
        raise FileNotFoundError(f"QC CSV not found: {qc_csv_path}")

    qc_df = pd.read_csv(qc_csv_path)

    # sample col
    sample_col = None
    for c in ["rpeak_sample_int", "rpeak_sample"]:
        if c in qc_df.columns:
            sample_col = c
            break
    if sample_col is None:
        raise ValueError(f"QC CSV missing rpeak sample column: {qc_csv_path}")

    # load peaks (aligned + bounded)
    rpeak_t, rpeak_amp, valid, reason = load_qc_rpeaks(qc_csv_path, sfreq, ecg)

    # map these peaks back to qc_df row indices (same mask logic)
    finite_mask = np.isfinite(qc_df[sample_col].to_numpy())
    qc_idx = np.flatnonzero(finite_mask)
    r_samples_all = qc_df.loc[finite_mask, sample_col].to_numpy().astype(int)
    inb = (r_samples_all >= 0) & (r_samples_all < ecg.size)
    qc_idx = qc_idx[inb]

    # phase timeline mapping
    phase_tl, _ = build_phase_timeline(phase_intervals, phases=phases)

    x_ecg, keep_ecg = to_phase_timeline_times(times, phase_intervals, phase_tl, phases=phases)
    ecg_phase = ecg.astype(float).copy()
    ecg_phase[~keep_ecg] = np.nan

    x_peaks, keep_peaks = to_phase_timeline_times(rpeak_t, phase_intervals, phase_tl, phases=phases)

    # filter to valid phases
    x_peaks = x_peaks[keep_peaks]
    rpeak_t_f = rpeak_t[keep_peaks]
    rpeak_amp_f = rpeak_amp[keep_peaks]
    valid_f = valid[keep_peaks]
    reason_f = reason[keep_peaks]
    qc_idx_f = qc_idx[keep_peaks]

    # downsample ECG for display
    x_plot = x_ecg[::plot_ds]
    y_plot = ecg_phase[::plot_ds]

    # state
    state = {
        "cursor_x": np.nan,
        "saved_path": None,
    }

    add_snap_win = int(round((add_snap_ms / 1000) * sfreq))
    toggle_tol_x = float(toggle_tol_ms / 1000)  # tolerance in *timeline seconds* is approximate; good enough for clicking

    # --- build plot ---
    fig, ax = plt.subplots(figsize=(14, 4))
    ax.plot(x_plot, y_plot, linewidth=0.8)

    # phase shading
    for ph in phases:
        if ph not in phase_tl:
            continue
        x0, x1 = phase_tl[ph]
        if x1 <= x0:
            continue
        ax.axvspan(x0, x1, alpha=0.15)  # simple shading; matplotlib doesn't support rgba strings directly here

    # peaks scatters (keep separate so we can update)
    def _split_masks():
        m_valid = (valid_f == True)
        m_inv = ~m_valid
        return m_valid, m_inv

    m_valid, m_inv = _split_masks()
    sc_valid = ax.scatter(x_peaks[m_valid], rpeak_amp_f[m_valid], s=25, marker="o")
    sc_inv   = ax.scatter(x_peaks[m_inv],   rpeak_amp_f[m_inv],   s=60, marker="o", facecolors="none")

    # cursor line
    vline = ax.axvline(np.nan, linewidth=1)

    ax.set_title(f"{participant_group} ({ecg_pick}) — click to set cursor | 'n' add | click peak toggle | 's' save | 'q' quit")
    ax.set_xlabel("Phase timeline (concatenated phases)")
    ax.set_ylabel("Amplitude")

    def _redraw_scatters():
        nonlocal sc_valid, sc_inv
        m_valid, m_inv = _split_masks()

        sc_valid.remove()
        sc_inv.remove()

        sc_valid = ax.scatter(x_peaks[m_valid], rpeak_amp_f[m_valid], s=25, marker="o")
        sc_inv   = ax.scatter(x_peaks[m_inv],   rpeak_amp_f[m_inv],   s=60, marker="o", facecolors="none")
        fig.canvas.draw_idle()

    def _set_cursor(x):
        state["cursor_x"] = float(x)
        vline.set_xdata([float(x), float(x)])
        fig.canvas.draw_idle()

    def _save():
        out_path = qc_csv_path if save_overwrite else qc_csv_path.replace(".csv", "_manual.csv")
        qc_df.to_csv(out_path, index=False)
        state["saved_path"] = out_path
        ax.set_title(f"SAVED → {os.path.basename(out_path)}")
        fig.canvas.draw_idle()

    def _toggle_nearest_peak(x):
        nonlocal valid_f, reason_f
        if x_peaks.size == 0:
            return False

        j = _nearest_idx(x_peaks, x)
        if abs(float(x_peaks[j]) - float(x)) > toggle_tol_x:
            return False

        # toggle
        valid_f[j] = not bool(valid_f[j])
        reason_f[j] = manual_toggle_reason

        qc_row = int(qc_idx_f[j])
        qc_df.loc[qc_row, "valid"] = bool(valid_f[j])
        qc_df.loc[qc_row, "reason"] = manual_toggle_reason

        _redraw_scatters()
        return True

    def _add_peak_at_cursor():
        nonlocal x_peaks, rpeak_t_f, rpeak_amp_f, valid_f, reason_f, qc_idx_f, qc_df

        x = state["cursor_x"]
        if not np.isfinite(x):
            ax.set_title("Set cursor first: click somewhere near the desired beat.")
            fig.canvas.draw_idle()
            return

        t_click = _phase_timeline_x_to_time(x, phase_intervals, phase_tl, phases=phases)
        if not np.isfinite(t_click):
            ax.set_title("Cursor outside phase intervals; not adding.")
            fig.canvas.draw_idle()
            return

        s0 = int(round(t_click * sfreq))
        s_peak = _snap_sample_to_local_max(ecg, s0, add_snap_win)
        t_peak = float(s_peak) / float(sfreq)

        # map to timeline x
        x_new_arr, keep = to_phase_timeline_times(np.array([t_peak]), phase_intervals, phase_tl, phases=phases)
        if not keep[0] or not np.isfinite(x_new_arr[0]):
            ax.set_title("Snapped peak not inside phases; not adding.")
            fig.canvas.draw_idle()
            return

        x_new = float(x_new_arr[0])
        y_new = float(ecg[s_peak])

        # append QC row
        qc_df = _append_manual_peak_row(qc_df, sample_col, s_peak, sfreq, reason="manual_add", valid=True)
        qc_row = int(len(qc_df) - 1)

        # append in-memory arrays (keep them aligned)
        x_peaks = np.append(x_peaks, x_new)
        rpeak_t_f = np.append(rpeak_t_f, t_peak)
        rpeak_amp_f = np.append(rpeak_amp_f, y_new)
        valid_f = np.append(valid_f, True)
        reason_f = np.append(reason_f, "manual_add")
        qc_idx_f = np.append(qc_idx_f, qc_row)

        _redraw_scatters()
        ax.set_title(f"Added peak at t={t_peak:.3f}s (qc_row={qc_row}). Click it to toggle if needed.")
        fig.canvas.draw_idle()

    # --- event handlers ---
    def on_click(event):
        if event.inaxes != ax or event.xdata is None:
            return
        x = float(event.xdata)

        # First: try toggle if clicked near a peak
        if _toggle_nearest_peak(x):
            return

        # Otherwise: set cursor
        _set_cursor(x)

    def on_key(event):
        if event.key == "a":
            _add_peak_at_cursor()
        elif event.key == "s":
            _save()
        elif event.key == "q":
            plt.close(fig)

    fig.canvas.mpl_connect("button_press_event", on_click)
    fig.canvas.mpl_connect("key_press_event", on_key)

    plt.show()

    return {
        "qc_csv_path": qc_csv_path,
        "saved_path": state["saved_path"],
    }

def run_manual_qc_dash_dynamic_cursor_lock(
    participant_group: str,
    fif_paths,
    sai_pai_dir: str,
    ecg_pick="EKG1",
    phases=PHASES,
    plot_ds=4,                 # ECG downsample (bigger=faster)
    cursor_n=2500,             # cursor-layer x grid (1000–5000 recommended)
    cursor_marker_size=24,     # invisible hit target
    add_snap_ms=20,
    manual_add_reason="manual_add",
    manual_toggle_reason="manual_toggle",
    save_overwrite=False,
    port=8050,
):
    """
    Dash manual QC editor with:
      - Dynamic visible cursor line that follows hover (no tooltip/readout)
      - Cursor becomes persistent (locked) on single click
      - Add peak button uses locked cursor (snaps to local max on ECG)
      - Click peak markers toggles valid<->invalid with peak hover retained
      - Cursor does NOT interfere with peak hover tooltips (cursor layer has hoverinfo='skip')
      - Axis view preserved (reapply relayout ranges on rebuilds)
    """

    # --------------------
    # Helpers
    # --------------------
    def snap_sample_to_local_max(ecg, s0, win_samp):
        lo = max(0, int(s0) - int(win_samp))
        hi = min(ecg.size, int(s0) + int(win_samp) + 1)
        if hi <= lo:
            return int(np.clip(s0, 0, ecg.size - 1))
        return lo + int(np.argmax(ecg[lo:hi]))

    def count_vi(state):
        v = np.asarray(state["valid"], dtype=bool)
        return int(v.sum()), int((~v).sum())

    def apply_saved_ranges(fig, relayout):
        """Preserve zoom/pan by reapplying axis ranges from relayoutData (if present)."""
        if not isinstance(relayout, dict):
            return fig
        x0 = relayout.get("xaxis.range[0]", None)
        x1 = relayout.get("xaxis.range[1]", None)
        y0 = relayout.get("yaxis.range[0]", None)
        y1 = relayout.get("yaxis.range[1]", None)

        if x0 is not None and x1 is not None:
            fig.update_xaxes(range=[x0, x1])
        if y0 is not None and y1 is not None:
            fig.update_yaxes(range=[y0, y1])
        return fig

    def cursor_shape(x, locked: bool):
        return [dict(
            type="line",
            x0=float(x), x1=float(x),
            y0=0, y1=1,
            xref="x", yref="paper",
            line=dict(
                width=2 if locked else 1,
                color="rgba(0,0,0,0.85)" if locked else "rgba(0,0,0,0.45)",
            ),
            layer="above",
        )]

    # --------------------
    # Load data (your existing utilities)
    # --------------------
    fif_path = find_fif_by_participant_group(fif_paths, participant_group)
    raw, phase_intervals = fif2phaseintervals(fif_path)
    sfreq = float(raw.info["sfreq"])
    ecg = raw.get_data(picks=[ecg_pick])[0]
    times = np.arange(ecg.size) / sfreq

    qc_csv_path = qc_csv_path_for_fif(fif_path, sai_pai_dir, signal_type="rpeaks")
    if not os.path.exists(qc_csv_path):
        raise FileNotFoundError(f"QC CSV not found: {qc_csv_path}")
    qc_df = pd.read_csv(qc_csv_path)

    sample_col = None
    for c in ["rpeak_sample_int", "rpeak_sample"]:
        if c in qc_df.columns:
            sample_col = c
            break
    if sample_col is None:
        raise ValueError(f"QC CSV missing rpeak sample column: {qc_csv_path}")

    if "valid" not in qc_df.columns:
        qc_df["valid"] = True
    if "reason" not in qc_df.columns:
        qc_df["reason"] = ""

    # peaks (aligned + bounded)
    rpeak_t, rpeak_amp, valid, reason = load_qc_rpeaks(qc_csv_path, sfreq, ecg)

    # map peaks back to qc_df row indices
    finite_mask = np.isfinite(qc_df[sample_col].to_numpy())
    qc_idx = np.flatnonzero(finite_mask)
    r_samples_all = qc_df.loc[finite_mask, sample_col].to_numpy().astype(int)
    inb = (r_samples_all >= 0) & (r_samples_all < ecg.size)
    qc_idx = qc_idx[inb]

    # phase timeline mapping
    phase_tl, _ = build_phase_timeline(phase_intervals, phases=phases)

    x_ecg, keep_ecg = to_phase_timeline_times(times, phase_intervals, phase_tl, phases=phases)
    ecg_phase = ecg.astype(float).copy()
    ecg_phase[~keep_ecg] = np.nan

    x_peaks, keep_peaks = to_phase_timeline_times(rpeak_t, phase_intervals, phase_tl, phases=phases)
    x_peaks = x_peaks[keep_peaks]
    rpeak_t_f = rpeak_t[keep_peaks]
    rpeak_amp_f = rpeak_amp[keep_peaks]
    valid_f = valid[keep_peaks].astype(bool)
    reason_f = reason[keep_peaks].astype(str)
    qc_idx_f = qc_idx[keep_peaks].astype(int)

    # ECG downsample for plotting
    x_plot = x_ecg[::plot_ds]
    y_plot = ecg_phase[::plot_ds]
    m = np.isfinite(x_plot) & np.isfinite(y_plot)
    x_plot, y_plot = x_plot[m], y_plot[m]

    # Cursor layer x-grid across x-range
    x_min = float(np.nanmin(x_plot))
    x_max = float(np.nanmax(x_plot))
    # x_cap = np.linspace(x_min, x_max, int(cursor_n))

    # CRITICAL: make cursor layer y *inside* the visible y-range so it can be hovered/clicked
    cursor_step_s = 0.03   # 20 ms resolution (try 0.01 for 10 ms)
    x_cap = np.arange(x_min, x_max + cursor_step_s, cursor_step_s)
    y_cap_level = float(np.nanmedian(y_plot))
    # --------------------
    # State
    # --------------------
    init_state = dict(
        x_peaks=x_peaks.tolist(),
        y_peaks=rpeak_amp_f.tolist(),
        valid=valid_f.tolist(),
        reason=reason_f.tolist(),
        qc_rows=qc_idx_f.tolist(),
        t_raw=rpeak_t_f.tolist(),
        hover_x=None,          # dynamic cursor position (hover)
        cursor_x=None,         # locked cursor position (click)
        cursor_locked=False,   # lock flag
    )

    # --------------------
    # Figure builder
    #
    # Trace order:
    #   0 ECG line (hover skipped)
    #   1 cursor layer (invisible markers; hover/click anywhere)
    #   2 Valid peaks (red)
    #   3 Invalid peaks (open)
    # --------------------
    def make_fig(state):
        xpk = np.asarray(state["x_peaks"], dtype=float)
        ypk = np.asarray(state["y_peaks"], dtype=float)
        vpk = np.asarray(state["valid"], dtype=bool)
        qrow = np.asarray(state["qc_rows"], dtype=int)
        traw = np.asarray(state["t_raw"], dtype=float)
        rsn = np.asarray(state["reason"], dtype=object)

        is_v = vpk
        is_i = ~vpk

        fig = make_subplots(rows=1, cols=1)

        # ECG line: no hover text (prevents interference)
        fig.add_trace(
            go.Scatter(
                x=x_plot, y=y_plot,
                mode="lines",
                line=dict(width=1),
                name="ECG",
                hoverinfo="skip",
                showlegend=False,
            )
        )

        # Cursor layer: invisible markers spanning x; emits hover/click with x coordinate
        fig.add_trace(
            go.Scattergl(
                x=x_cap, y=np.full_like(x_cap, y_cap_level),
                mode="markers",
                marker=dict(size=int(cursor_marker_size), opacity=0.001),
                name="cursor_layer",
                hoverinfo="none",                 # <-- emits hover events, shows no tooltip
                showlegend=False,
            )
        )

        common_sel = dict(
            selected=dict(marker=dict(opacity=1.0)),
            unselected=dict(marker=dict(opacity=1.0)),
        )

        # Valid peaks (red)
        fig.add_trace(
            go.Scatter(
                x=xpk[is_v], y=ypk[is_v],
                mode="markers",
                name="Valid",
                marker=dict(
                    size=9, symbol="circle", opacity=1.0, color="red",
                    line=dict(width=1, color="black")
                ),
                customdata=np.c_[qrow[is_v], traw[is_v], rsn[is_v]],
                hovertemplate="VALID<br>t=%{customdata[1]:.3f}s<br>qc_row=%{customdata[0]}<extra></extra>",
                **common_sel
            )
        )

        # Invalid peaks
        fig.add_trace(
            go.Scatter(
                x=xpk[is_i], y=ypk[is_i],
                mode="markers",
                name="Invalid",
                marker=dict(
                    size=15, symbol="circle-open", opacity=1.0,
                    line=dict(width=2, color="black")
                ),
                customdata=np.c_[qrow[is_i], traw[is_i], rsn[is_i]],
                hovertemplate="INVALID<br>t=%{customdata[1]:.3f}s<br>reason=%{customdata[2]}<extra></extra>",
                **common_sel
            )
        )

        add_phase_shading_timeline(fig, phase_tl, row=1, col=1)

        # Cursor line: if locked use cursor_x else use hover_x
        locked = bool(state.get("cursor_locked", False))
        x_line = state.get("cursor_x", None) if locked else state.get("hover_x", None)
        if x_line is not None and np.isfinite(x_line):
            fig.update_layout(shapes=cursor_shape(x_line, locked=locked))
        else:
            fig.update_layout(shapes=[])

        fig.update_layout(
            template="plotly_white",
            height=520,
            margin=dict(l=45, r=20, t=55, b=45),
            title=f"{participant_group} ({ecg_pick}) — hover moves cursor | click locks | Add peak uses locked cursor",
            hovermode="x",
            clickmode="event",
            uirevision="KEEP_VIEW",
            legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="left", x=0.0),
        )
        fig.update_xaxes(title_text="Phase timeline (concatenated phases)", showspikes=False)
        fig.update_yaxes(title_text="Amplitude")
        return fig

    # --------------------
    # Dash app
    # --------------------
    app = Dash(__name__)
    app.layout = html.Div(
        [
            html.Div(
                [
                    html.Button("Save qc_manual.csv", id="btn-save"),
                    html.Button("Add peak at cursor", id="btn-add", style={"marginLeft": "10px"}),
                    html.Button("Unlock cursor", id="btn-unlock", style={"marginLeft": "10px"}),
                    html.Span(id="counts", style={"fontWeight": "700", "marginLeft": "14px"}),
                    html.Span(id="status", style={"marginLeft": "14px"}),
                ],
                style={"marginBottom": "6px"},
            ),
            dcc.Graph(
                id="graph",
                figure=make_fig(init_state),
                config={"displaylogo": False},
                clear_on_unhover=False,
            ),
            dcc.Store(id="state", data=init_state),
            dcc.Store(id="qc_store", data=qc_df.to_dict("records")),
        ]
    )

    @app.callback(Output("counts", "children"), Input("state", "data"))
    def _counts(state):
        v, i = count_vi(state)
        return f"Valid: {v} | Invalid: {i}"

    # Dynamic cursor on hover (only when not locked): update shapes with Patch (fast) and store hover_x
    @app.callback(
        Output("state", "data", allow_duplicate=True),
        Output("graph", "figure", allow_duplicate=True),
        Input("graph", "hoverData"),
        State("state", "data"),
        prevent_initial_call=True,
    )
    def _hover_cursor(hoverData, state):
        if bool(state.get("cursor_locked", False)):
            return no_update, no_update

        if not hoverData or "points" not in hoverData or len(hoverData["points"]) == 0:
            return no_update, no_update

        p = hoverData["points"][0]
        if p.get("curveNumber", None) != 1:  # cursor_layer
            return no_update, no_update

        x = p.get("x", None)
        if x is None:
            return no_update, no_update

        state["hover_x"] = float(x)

        if HAS_PATCH:
            patch = Patch()
            patch["layout"]["shapes"] = cursor_shape(float(x), locked=False)
            return state, patch
        else:
            # fallback: rebuild full fig (slower but functional)
            return state, make_fig(state)

    # Click behavior:
    # - click peaks toggles (curves 2/3)
    # - click cursor layer locks cursor (curve 1)
    @app.callback(
        Output("state", "data", allow_duplicate=True),
        Output("graph", "figure", allow_duplicate=True),
        Output("qc_store", "data", allow_duplicate=True),
        Output("status", "children", allow_duplicate=True),
        Input("graph", "clickData"),
        State("state", "data"),
        State("qc_store", "data"),
        State("graph", "relayoutData"),
        prevent_initial_call=True,
    )
    def _click_router(clickData, state, qc_records, relayout):
        if not clickData or "points" not in clickData or len(clickData["points"]) == 0:
            return no_update, no_update, no_update, no_update

        p = clickData["points"][0]
        curve = p.get("curveNumber", None)

        # Toggle peaks (2 valid, 3 invalid)
        if curve in (2, 3):
            cd = p.get("customdata", None)
            if cd is None:
                return no_update, no_update, no_update, "Clicked peak missing customdata."
            qc_row = int(cd[0])

            qc_rows = np.asarray(state["qc_rows"], dtype=int)
            idxs = np.where(qc_rows == qc_row)[0]
            if idxs.size == 0:
                return no_update, no_update, no_update, f"qc_row {qc_row} not found."
            i = int(idxs[0])

            state["valid"][i] = not bool(state["valid"][i])
            state["reason"][i] = manual_toggle_reason
            qc_records[qc_row]["valid"] = bool(state["valid"][i])
            qc_records[qc_row]["reason"] = manual_toggle_reason

            fig = make_fig(state)
            fig = apply_saved_ranges(fig, relayout)
            v, inv = count_vi(state)
            return state, fig, qc_records, f"Toggled qc_row={qc_row} → {'VALID' if state['valid'][i] else 'INVALID'} | V={v}, I={inv}"

        # Lock cursor on click on cursor layer
        if curve == 1:
            x = p.get("x", None)
            if x is None or not np.isfinite(x):
                # fallback to last hover_x
                x = state.get("hover_x", None)
            if x is None or not np.isfinite(x):
                return no_update, no_update, no_update, "Hover between peaks first, then click to lock."

            state["cursor_x"] = float(x)
            state["cursor_locked"] = True

            if HAS_PATCH:
                patch = Patch()
                patch["layout"]["shapes"] = cursor_shape(float(x), locked=True)
                return state, patch, no_update, f"Cursor locked at x={float(x):.3f}"
            else:
                fig = make_fig(state)
                fig = apply_saved_ranges(fig, relayout)
                return state, fig, no_update, f"Cursor locked at x={float(x):.3f}"

        return no_update, no_update, no_update, "Click a peak to toggle, or click between peaks to lock cursor."

    # Unlock cursor button
    @app.callback(
        Output("state", "data", allow_duplicate=True),
        Output("graph", "figure", allow_duplicate=True),
        Output("status", "children", allow_duplicate=True),
        Input("btn-unlock", "n_clicks"),
        State("state", "data"),
        prevent_initial_call=True,
    )
    def _unlock(_, state):
        state["cursor_locked"] = False
        state["cursor_x"] = None
        # keep hover_x; line will resume following hover
        if HAS_PATCH:
            patch = Patch()
            patch["layout"]["shapes"] = []  # clear line; hover will redraw
            return state, patch, "Cursor unlocked (hover to position again)."
        else:
            return state, make_fig(state), "Cursor unlocked (hover to position again)."

    # Add peak at locked cursor_x
    @app.callback(
        Output("state", "data", allow_duplicate=True),
        Output("qc_store", "data", allow_duplicate=True),
        Output("graph", "figure", allow_duplicate=True),
        Output("status", "children", allow_duplicate=True),
        Input("btn-add", "n_clicks"),
        State("state", "data"),
        State("qc_store", "data"),
        State("graph", "relayoutData"),
        prevent_initial_call=True,
    )
    def _add(_, state, qc_records, relayout):
        if not bool(state.get("cursor_locked", False)):
            return no_update, no_update, no_update, "Lock the cursor first (hover then click), then Add."

        cx = state.get("cursor_x", None)
        if cx is None or not np.isfinite(cx):
            return no_update, no_update, no_update, "Cursor not set; hover then click to lock."

        # phase timeline x -> raw time
        t_click = _phase_timeline_x_to_time(float(cx), phase_intervals, phase_tl, phases=phases)
        if not np.isfinite(t_click):
            return no_update, no_update, no_update, "Cursor outside phases; not adding."

        # raw time -> sample, snap
        s0 = int(round(t_click * sfreq))
        add_snap_win = int(round((add_snap_ms / 1000.0) * sfreq))
        s_peak = snap_sample_to_local_max(ecg, s0, add_snap_win)
        t_peak = float(s_peak) / float(sfreq)

        # snapped time -> phase x for plotting
        x_new_arr, keep = to_phase_timeline_times(np.array([t_peak]), phase_intervals, phase_tl, phases=phases)
        if (not keep[0]) or (not np.isfinite(x_new_arr[0])):
            return no_update, no_update, no_update, "Snapped peak not inside phases; not adding."

        x_new = float(x_new_arr[0])
        y_new = float(ecg[s_peak])

        # append QC row
        base_keys = list(qc_records[0].keys()) if qc_records else list(qc_df.columns)
        new_row = {kk: None for kk in base_keys}
        new_row[sample_col] = int(s_peak)
        new_row["rpeaks"] = float(t_peak)
        new_row["valid"] = True
        new_row["reason"] = manual_add_reason
        qc_records.append(new_row)
        qc_row = len(qc_records) - 1

        # append state arrays
        state["x_peaks"].append(x_new)
        state["y_peaks"].append(y_new)
        state["valid"].append(True)
        state["reason"].append(manual_add_reason)
        state["qc_rows"].append(qc_row)
        state["t_raw"].append(t_peak)

        # rebuild fig to keep valid/invalid splits consistent; preserve zoom
        fig = make_fig(state)
        fig = apply_saved_ranges(fig, relayout)

        v, inv = count_vi(state)
        return state, qc_records, fig, f"Added qc_row={qc_row} at t={t_peak:.3f}s | V={v}, I={inv}"

    # Save
    @app.callback(
        Output("status", "children", allow_duplicate=True),
        Input("btn-save", "n_clicks"),
        State("qc_store", "data"),
        prevent_initial_call=True,
    )
    def _save(_, qc_records):
        out_path = qc_csv_path if save_overwrite else qc_csv_path.replace(".csv", "_manual.csv")
        pd.DataFrame(qc_records).to_csv(out_path, index=False)
        return f"Saved: {out_path}"

    print(f"Dash running: http://127.0.0.1:{port}")
    print("Hover moves cursor line; CLICK locks it; Add peak uses locked cursor. Click peaks to toggle.")
    if not HAS_PATCH:
        print("Note: Dash Patch not available; cursor hover may redraw. Upgrade Dash >= 2.9 for best performance.")
    app.run(debug=False, port=port)