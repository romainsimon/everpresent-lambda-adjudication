from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
SPEC = importlib.util.spec_from_file_location(
    "verify_full_90k", HERE / "verify_full_90k.py"
)
assert SPEC is not None and SPEC.loader is not None
MODULE = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)


def test_batch_matches_scalar_histories() -> None:
    cases = [
        (52987, 0.19797107858028154, 0.010384905811846165),
        (5009, 0.2069168696739756, 0.008500061917916838),
        (57684, 0.16324598890862124, 0.009088110090112733),
        (87017, 0.17108606368760293, 0.00852223818624482),
        (72489, 0.3416526612200953, 0.007162385229811064),
        (36050, 0.4143481836126248, 0.009268646982107073),
    ]
    for seed, omega_m_h2, alpha in cases:
        draws = MODULE.gaussian_matrix(np.asarray([seed]))
        _, batch_hubble, crashed = MODULE.integrate_batch(
            draws, alpha, omega_m_h2
        )
        scalar = MODULE.verify.integrate_model1(
            seed, omega_m_h2, alpha
        )
        assert scalar is not None
        assert not crashed[0]
        assert np.allclose(
            batch_hubble[0],
            scalar.hubble_over_100,
            rtol=2e-10,
            atol=1e-12,
        )
