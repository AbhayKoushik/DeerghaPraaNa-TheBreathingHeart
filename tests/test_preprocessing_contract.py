"""Scientific-contract tests for the public preprocessing code."""

from deerghapraana_breathing_heart.preprocessing import (
    CONFIRMATORY_PHYSIOLOGY_VARIABLES,
    PHASES,
    RESP_FILTER_BAND,
    RPEAK_QC_PARAMETERS,
)


def test_phase_order():
    assert PHASES == [
        "rs1",
        "rs2",
        "train1",
        "test1",
        "train2",
        "test2",
        "rs3",
        "rs4",
    ]


def test_respiration_filter_band():
    assert RESP_FILTER_BAND == (0.05, 0.40)


def test_authoritative_rpeak_qc_parameters():
    assert RPEAK_QC_PARAMETERS == {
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


def test_confirmatory_physiology_family():
    assert len(CONFIRMATORY_PHYSIOLOGY_VARIABLES) == 13
    assert "mean_ibi" not in CONFIRMATORY_PHYSIOLOGY_VARIABLES
