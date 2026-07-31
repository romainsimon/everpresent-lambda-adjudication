from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
SPEC = importlib.util.spec_from_file_location(
    "verify_bao", HERE / "verify_bao.py"
)
assert SPEC is not None and SPEC.loader is not None
VERIFY_BAO = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = VERIFY_BAO
SPEC.loader.exec_module(VERIFY_BAO)


def test_raw_drag_formula_planck_value() -> None:
    raw = VERIFY_BAO.z_drag_eh98_raw(0.1430, 0.02237)
    assert 1015.0 < raw < 1030.0
    calibrated = VERIFY_BAO.z_drag_eh98(0.1430, 0.02237)
    assert np.isclose(calibrated, 1059.94)


def test_planck_sound_horizon_control() -> None:
    history = VERIFY_BAO.lcdm_history(
        VERIFY_BAO.PLANCK_OMEGA_M_H2 / VERIFY_BAO.PLANCK_H**2,
        VERIFY_BAO.PLANCK_H,
    )
    rd, early, late, z_drag = VERIFY_BAO.integrate_sound_horizon(
        history, VERIFY_BAO.PLANCK_OMEGA_M_H2
    )
    assert abs(rd - VERIFY_BAO.PLANCK_R_DRAG_MPC) < 0.5
    assert early > 0.0
    assert late > 0.0
    assert np.isclose(z_drag, VERIFY_BAO.PLANCK_Z_DRAG)


def test_lcdm_history_endpoint() -> None:
    history = VERIFY_BAO.lcdm_history(0.3, 0.7)
    assert np.isclose(history.h, 0.7)
    assert np.all(np.diff(history.scale_factor) > 0.0)


def test_official_redshift_factor_is_exact_magnitude_shift() -> None:
    history = VERIFY_BAO.lcdm_history(0.3, 0.7)
    z_hd = np.asarray([0.03, 0.2, 0.8, 1.5])
    z_hel = np.asarray([0.031, 0.199, 0.802, 1.497])
    legacy = VERIFY_BAO.history_distance_modulus_two_redshift(
        history,
        integral_redshift=z_hd,
        luminosity_redshift=z_hd,
    )
    official = VERIFY_BAO.history_distance_modulus_two_redshift(
        history,
        integral_redshift=z_hd,
        luminosity_redshift=z_hel,
    )
    expected_shift = 5.0 * np.log10((1.0 + z_hel) / (1.0 + z_hd))
    assert np.allclose(official - legacy, expected_shift, atol=2e-14)
