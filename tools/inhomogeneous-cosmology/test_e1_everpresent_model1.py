"""Unit tests for the Everpresent Lambda Model 1 reimplementation.

The load-bearing test is the lightcone-volume identity: the O(N) cubic expansion
must agree with direct double quadrature. Everything else in the model rests on
V(t) being right.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e1_everpresent_model1 as e1  # noqa: E402
import e1c_pantheon_fit_corrected as e1c  # noqa: E402


def _matter_grid(n=800, t_max=1.0):
    """Einstein-de Sitter, where a ~ t^(2/3), as an analytic-ish test bed."""
    t = np.linspace(1e-4, t_max, n)
    dt = t[1] - t[0]
    a = t ** (2.0 / 3.0)
    eta = np.concatenate([[0.0], np.cumsum(0.5 * (1 / a[1:] + 1 / a[:-1]) * dt)])
    return a, eta, dt


def test_lightcone_volume_matches_direct_quadrature():
    a, eta, dt = _matter_grid()
    I0, I1, I2, I3 = e1.lightcone_volume_terms(a, eta, dt)
    for i in (100, 300, 500, 799):
        fast = e1.lightcone_volume(eta[i], I0[i], I1[i], I2[i], I3[i])
        slow = e1.lightcone_volume_direct(a, eta, dt, i)
        assert np.isclose(fast, slow, rtol=1e-6), (i, fast, slow)


def test_lightcone_volume_is_zero_at_the_start_and_grows():
    a, eta, dt = _matter_grid()
    I0, I1, I2, I3 = e1.lightcone_volume_terms(a, eta, dt)
    V = e1.lightcone_volume(eta, I0, I1, I2, I3)
    assert abs(V[0]) < 1e-12
    assert np.all(np.diff(V) > -1e-12), "past lightcone volume must not shrink"


def test_zero_alpha_gives_exactly_zero_lambda():
    r = e1.run_realization(seed=0, alpha=0.0, n_steps=400)
    assert not r["crashed"]
    assert np.allclose(r["lam"], 0.0)


def test_lambda_fluctuates_in_sign_for_nonzero_alpha():
    r = e1.run_realization(seed=3, alpha=0.01, n_steps=1500)
    lam = r["lam"][r["lam"] != 0.0]
    assert lam.size > 100
    assert (lam > 0).any() and (lam < 0).any(), "Lambda must change sign"


def test_lambda_magnitude_falls_roughly_as_one_over_sqrt_volume():
    """Eq 3.13: Lambda ~ N(0, 8 pi alpha / sqrt(V)). Across many seeds the RMS at
    a late step must be well below the RMS at an early step, since V grows."""
    early, late = [], []
    for s in range(60):
        r = e1.run_realization(seed=s, alpha=0.01, n_steps=1200)
        if r["crashed"]:
            continue
        early.append(r["lam"][300])
        late.append(r["lam"][-1])
    assert len(early) > 20
    assert np.std(early) > np.std(late), "|Lambda| must decay as V grows"


def test_different_seeds_give_different_histories():
    a = e1.run_realization(seed=1, alpha=0.01, n_steps=600)
    b = e1.run_realization(seed=2, alpha=0.01, n_steps=600)
    n = min(len(a["lam"]), len(b["lam"]))
    assert n > 10
    assert not np.allclose(a["lam"][:n], b["lam"][:n])


def test_public_lcdm_distance_helper_has_correct_low_redshift_limit():
    z = np.array([0.0, 1e-3, 0.1, 1.0])
    dl = e1c.luminosity_distance_lcdm(z, omega_m=0.3, h0=66.7)
    assert dl[0] == 0.0
    assert np.all(np.diff(dl) > 0.0)
    assert np.isclose(dl[1] / z[1], 299792.458 / 66.7, rtol=2e-3)
