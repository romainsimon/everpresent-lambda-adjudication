"""Tests for the independent Everpresent Lambda verification."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np


MODULE_PATH = Path(__file__).with_name("verify.py")
SPEC = importlib.util.spec_from_file_location("codex_e2_verify", MODULE_PATH)
assert SPEC is not None and SPEC.loader is not None
VERIFY = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = VERIFY
SPEC.loader.exec_module(VERIFY)


def test_pure_radiation_initial_volume_matches_analytic_solution() -> None:
    a_initial = 1e-4
    omega_r_h2 = 4.15e-5
    state = VERIFY.radiation_era_initial_state(
        omega_m_h2=0.0,
        omega_r_h2=omega_r_h2,
        a_initial=a_initial,
    )
    expected = np.pi * a_initial**8 / (210.0 * omega_r_h2**2)
    assert np.isclose(state.volume, expected, rtol=8e-6)


def test_profiled_absolute_magnitude_recovers_synthetic_value() -> None:
    covariance = np.diag([0.04, 0.09, 0.16])
    factor = VERIFY.cho_factor(covariance, lower=True)
    one = np.ones(3)
    inverse_one = VERIFY.cho_solve(factor, one)
    likelihood = VERIFY.PantheonLikelihood(
        z=np.asarray([0.1, 0.2, 0.3]),
        apparent_magnitude=np.asarray([20.0, 21.0, 22.0]),
        is_calibrator=np.asarray([False, False, False]),
        cepheid_distance_modulus=np.zeros(3),
        covariance=covariance,
        covariance_factor=factor,
        covariance_inverse_one=inverse_one,
        one_inverse_one=float(one @ inverse_one),
    )
    true_absolute_magnitude = -19.25
    model_mu = likelihood.apparent_magnitude - true_absolute_magnitude
    chi2, fitted = likelihood.score_model_distance(model_mu)
    assert np.isclose(fitted, true_absolute_magnitude)
    assert np.isclose(chi2, 0.0, atol=1e-20)


def test_fixed_seed_is_deterministic() -> None:
    first = VERIFY.integrate_model1(5009, 0.2069168696739756, 0.008500061917916838)
    second = VERIFY.integrate_model1(5009, 0.2069168696739756, 0.008500061917916838)
    assert first is not None and second is not None
    assert np.array_equal(first.hubble_over_100, second.hubble_over_100)


def test_lcdm_hubble_at_zero_is_h0() -> None:
    result = VERIFY.lcdm_hubble(np.asarray([0.0]), omega_m=0.33, h=0.735)
    assert np.allclose(result, [73.5])
