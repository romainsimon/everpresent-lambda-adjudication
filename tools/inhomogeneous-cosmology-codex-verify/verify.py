"""Independent E2 and E3 Everpresent Lambda verification.

Preregistration written before running this module:

Expected checks, without assuming confirmation:

1. The Pantheon+SH0ES likelihood must independently recover a flat LCDM
   optimum near Om = 0.33, h = 0.735, and MB = -19.25. If it does not, stop
   all seed adjudication and report F2.
2. Under the fixed default_rng seed and 2000-step uniform ln(a) convention,
   score the six supplied seed and parameter points without tuning. Each must
   agree with the adjudication chi-squared to within a few tenths and beat the
   independently fitted LCDM reference for R1 to pass. Otherwise report F3.
3. Build the cosmic-chronometer term independently from the documented data.
   Refit the joint LCDM reference rather than accepting a supplied reference.
   Seed 57684 must remain below that reference for R2 to pass. Otherwise
   report F4.
4. Do not import implementation code from tools/inhomogeneous-cosmology.
   Do not alter masks, priors, integration grids, random-number conventions,
   initial conditions, crash rules, or parameter points to improve agreement
   after observing results.

The paper leaves release-row counting and some numerical integration details
implicit. Every such choice will be recorded in the final report.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize


C_KM_S = 299792.458
OMEGA_R_H2 = 4.15e-5
A_INITIAL = 1e-4
N_STEPS = 2000
INITIAL_A_FLOOR = 1e-10
INITIAL_N_STEPS = 20000


@dataclass(frozen=True)
class PantheonLikelihood:
    """Cepheid-anchored Pantheon+SH0ES Gaussian likelihood."""

    z: np.ndarray
    apparent_magnitude: np.ndarray
    is_calibrator: np.ndarray
    cepheid_distance_modulus: np.ndarray
    covariance: np.ndarray
    covariance_factor: tuple[np.ndarray, bool]
    covariance_inverse_one: np.ndarray
    one_inverse_one: float

    @classmethod
    def from_release(cls, release_dir: Path) -> "PantheonLikelihood":
        data_path = release_dir / "Pantheon+SH0ES.dat"
        covariance_path = release_dir / "Pantheon+SH0ES_STAT+SYS.cov"

        table = np.genfromtxt(data_path, names=True, dtype=None, encoding="utf-8")
        full_covariance_flat = np.loadtxt(covariance_path)
        covariance_size = int(full_covariance_flat[0])
        full_covariance = full_covariance_flat[1:].reshape(
            covariance_size, covariance_size
        )
        if covariance_size != len(table):
            raise ValueError(
                f"Covariance has {covariance_size} rows but table has {len(table)}"
            )

        is_calibrator = np.asarray(table["IS_CALIBRATOR"], dtype=int) == 1
        z = np.asarray(table["zHD"], dtype=float)
        keep = is_calibrator | (z > 0.01)
        indices = np.flatnonzero(keep)
        covariance = full_covariance[np.ix_(indices, indices)]
        factor = cho_factor(covariance, lower=True, check_finite=True)
        one = np.ones(len(indices))
        inverse_one = cho_solve(factor, one)

        return cls(
            z=z[indices],
            apparent_magnitude=np.asarray(
                table["m_b_corr"], dtype=float
            )[indices],
            is_calibrator=is_calibrator[indices],
            cepheid_distance_modulus=np.asarray(
                table["CEPH_DIST"], dtype=float
            )[indices],
            covariance=covariance,
            covariance_factor=factor,
            covariance_inverse_one=inverse_one,
            one_inverse_one=float(one @ inverse_one),
        )

    def score_model_distance(
        self, model_distance_modulus: np.ndarray
    ) -> tuple[float, float]:
        """Return profiled chi-squared and the fitted absolute magnitude."""

        model_distance_modulus = np.asarray(model_distance_modulus, dtype=float)
        if model_distance_modulus.shape != self.z.shape:
            raise ValueError("Distance-modulus vector has the wrong shape")
        anchored_distance = np.where(
            self.is_calibrator,
            self.cepheid_distance_modulus,
            model_distance_modulus,
        )
        difference = self.apparent_magnitude - anchored_distance
        absolute_magnitude = float(
            self.covariance_inverse_one @ difference / self.one_inverse_one
        )
        residual = difference - absolute_magnitude
        chi2 = float(
            residual @ cho_solve(self.covariance_factor, residual)
        )
        return chi2, absolute_magnitude


@dataclass(frozen=True)
class InitialState:
    volume: float
    conformal_time: float
    volume_integrals: np.ndarray


@dataclass(frozen=True)
class History:
    scale_factor: np.ndarray
    hubble_over_100: np.ndarray
    cosmological_constant: np.ndarray

    @property
    def h(self) -> float:
        return float(self.hubble_over_100[-1])


@dataclass(frozen=True)
class Chronometers:
    z: np.ndarray
    hubble: np.ndarray
    sigma: np.ndarray
    covariance: np.ndarray
    covariance_type: str

    @classmethod
    def from_markdown(cls, path: Path) -> "Chronometers":
        rows: list[tuple[float, float, float]] = []
        for line in path.read_text().splitlines():
            fields = line.split()
            if len(fields) != 3:
                continue
            try:
                rows.append(tuple(float(field) for field in fields))
            except ValueError:
                continue
        values = np.asarray(rows)
        if values.shape != (15, 3):
            raise ValueError(f"Expected 15 chronometer rows, found {len(rows)}")
        sigma = values[:, 2]
        return cls(
            z=values[:, 0],
            hubble=values[:, 1],
            sigma=sigma,
            covariance=np.diag(sigma**2),
            covariance_type="diagonal published uncertainties",
        )

    @classmethod
    def from_upstream_repository(
        cls, data_path: Path, systematic_path: Path
    ) -> "Chronometers":
        """Reconstruct the full covariance in the upstream example notebook."""

        z, hubble, sigma = np.genfromtxt(
            data_path,
            comments="#",
            usecols=(0, 1, 2),
            unpack=True,
            delimiter=",",
        )
        z_model, imf, _, _, sps_out_of_order = np.genfromtxt(
            systematic_path,
            comments="#",
            usecols=(0, 1, 2, 3, 4),
            unpack=True,
        )
        imf_fraction = np.interp(z, z_model, imf) / 100.0
        sps_fraction = np.interp(z, z_model, sps_out_of_order) / 100.0
        imf_absolute = hubble * imf_fraction
        sps_absolute = hubble * sps_fraction
        covariance = (
            np.diag(sigma**2)
            + np.outer(imf_absolute, imf_absolute)
            + np.outer(sps_absolute, sps_absolute)
        )
        return cls(
            z=z,
            hubble=hubble,
            sigma=sigma,
            covariance=covariance,
            covariance_type="upstream full IMF plus SPS covariance",
        )

    def chi2(self, predicted_hubble: np.ndarray) -> float:
        residual = self.hubble - predicted_hubble
        factor = cho_factor(self.covariance, lower=True, check_finite=True)
        return float(residual @ cho_solve(factor, residual))


def past_lightcone_volume(
    conformal_time: float, volume_integrals: np.ndarray
) -> float:
    """Evaluate equation 4.5 of paper I."""

    i0, i1, i2, i3 = volume_integrals
    polynomial = (
        conformal_time**3 * i0
        - 3.0 * conformal_time**2 * i1
        + 3.0 * conformal_time * i2
        - i3
    )
    return float((4.0 * np.pi / 3.0) * polynomial)


def radiation_era_initial_state(
    omega_m_h2: float,
    omega_r_h2: float = OMEGA_R_H2,
    a_initial: float = A_INITIAL,
    a_floor: float = INITIAL_A_FLOOR,
    n_steps: int = INITIAL_N_STEPS,
) -> InitialState:
    """Integrate the no-Lambda prehistory used to initialize four-volume."""

    log_a = np.linspace(np.log(a_floor), np.log(a_initial), n_steps)
    a = np.exp(log_a)
    delta_log_a = log_a[1] - log_a[0]
    hubble = np.sqrt(omega_m_h2 / a**3 + omega_r_h2 / a**4)
    delta_t = delta_log_a / hubble

    conformal_increment = (
        0.5 * (1.0 / a[1:] + 1.0 / a[:-1]) * delta_t[:-1]
    )
    conformal_time = np.concatenate(
        ([0.0], np.cumsum(conformal_increment))
    )

    integrals = np.empty(4)
    for power in range(4):
        integrand = a**3 * conformal_time**power
        integrals[power] = np.sum(
            0.5 * (integrand[1:] + integrand[:-1]) * delta_t[:-1]
        )

    return InitialState(
        volume=past_lightcone_volume(conformal_time[-1], integrals),
        conformal_time=float(conformal_time[-1]),
        volume_integrals=integrals,
    )


def integrate_model1(
    seed: int,
    omega_m_h2: float,
    alpha: float,
    *,
    omega_r_h2: float = OMEGA_R_H2,
    a_initial: float = A_INITIAL,
    n_steps: int = N_STEPS,
) -> History | None:
    """Integrate one fixed-seed Model 1 history on a uniform log-a grid."""

    if not (0.01 <= omega_m_h2 <= 1.0):
        return None
    if not (0.001 <= alpha <= 0.025):
        return None

    log_a = np.linspace(np.log(a_initial), 0.0, n_steps)
    a = np.exp(log_a)
    delta_log_a = log_a[1] - log_a[0]
    initial = radiation_era_initial_state(
        omega_m_h2=omega_m_h2,
        omega_r_h2=omega_r_h2,
        a_initial=a_initial,
    )

    hubble = np.zeros(n_steps)
    conformal_time = np.zeros(n_steps)
    cosmological_constant = np.zeros(n_steps)
    conformal_time[0] = initial.conformal_time
    volume_integrals = initial.volume_integrals.copy()
    previous_volume = initial.volume
    action = 0.0

    hubble[0] = np.sqrt(
        omega_m_h2 / a[0] ** 3 + omega_r_h2 / a[0] ** 4
    )
    gaussian_draws = np.random.default_rng(seed).standard_normal(n_steps - 1)

    for index, gaussian_draw in enumerate(gaussian_draws, start=1):
        delta_t = delta_log_a / hubble[index - 1]
        conformal_time[index] = (
            conformal_time[index - 1] + delta_t / a[index - 1]
        )

        for power in range(4):
            previous_integrand = (
                a[index - 1] ** 3 * conformal_time[index - 1] ** power
            )
            current_integrand = (
                a[index] ** 3 * conformal_time[index] ** power
            )
            volume_integrals[power] += (
                0.5 * (previous_integrand + current_integrand) * delta_t
            )

        volume = past_lightcone_volume(
            conformal_time[index], volume_integrals
        )
        action += (
            8.0
            * np.pi
            * alpha
            * np.sqrt(max(volume - previous_volume, 0.0))
            * gaussian_draw
        )
        cosmological_constant[index] = action / volume
        previous_volume = volume

        hubble_squared = (
            omega_m_h2 / a[index] ** 3
            + omega_r_h2 / a[index] ** 4
            + cosmological_constant[index] / 3.0
        )
        if hubble_squared <= 0.0 or not np.isfinite(hubble_squared):
            return None
        hubble[index] = np.sqrt(hubble_squared)

    return History(
        scale_factor=a,
        hubble_over_100=hubble,
        cosmological_constant=cosmological_constant,
    )


def history_distance_modulus(history: History, z: np.ndarray) -> np.ndarray:
    """Compute luminosity distance from a tabulated expansion history."""

    a = history.scale_factor
    integrand = 1.0 / (a**2 * history.hubble_over_100)
    integral_from_initial = np.concatenate(
        ([0.0], cumulative_trapezoid(integrand, a))
    )
    comoving_distance = (
        C_KM_S
        / 100.0
        * np.abs(integral_from_initial - integral_from_initial[-1])
    )
    history_z = 1.0 / a - 1.0
    order = np.argsort(history_z)
    luminosity_distance = np.interp(
        z,
        history_z[order],
        ((1.0 + history_z) * comoving_distance)[order],
    )
    return 5.0 * np.log10(luminosity_distance) + 25.0


def history_hubble(history: History, z: np.ndarray) -> np.ndarray:
    history_z = 1.0 / history.scale_factor - 1.0
    order = np.argsort(history_z)
    return 100.0 * np.interp(
        z, history_z[order], history.hubble_over_100[order]
    )


def lcdm_distance_modulus(
    z: np.ndarray, omega_m: float, h: float, *, integration_steps: int = 50000
) -> np.ndarray:
    """Flat matter plus Lambda luminosity distance."""

    z = np.asarray(z, dtype=float)
    grid = np.linspace(0.0, float(np.max(z)) * 1.001, integration_steps)
    expansion = np.sqrt(
        omega_m * (1.0 + grid) ** 3 + (1.0 - omega_m)
    )
    dimensionless_distance = np.concatenate(
        ([0.0], cumulative_trapezoid(1.0 / expansion, grid))
    )
    comoving_distance = (
        C_KM_S / (100.0 * h) * np.interp(z, grid, dimensionless_distance)
    )
    return 5.0 * np.log10((1.0 + z) * comoving_distance) + 25.0


def lcdm_hubble(z: np.ndarray, omega_m: float, h: float) -> np.ndarray:
    return 100.0 * h * np.sqrt(
        omega_m * (1.0 + z) ** 3 + (1.0 - omega_m)
    )


def fit_lcdm_sn(likelihood: PantheonLikelihood) -> dict[str, float]:
    def objective(parameters: np.ndarray) -> float:
        omega_m, h = parameters
        if not (0.1 <= omega_m <= 0.6 and 0.5 <= h <= 0.9):
            return 1e100
        mu = lcdm_distance_modulus(likelihood.z, omega_m, h)
        return likelihood.score_model_distance(mu)[0]

    best: Any = None
    for start in ([0.33, 0.735], [0.25, 0.70], [0.45, 0.78]):
        result = minimize(
            objective,
            np.asarray(start),
            method="Nelder-Mead",
            options={"xatol": 1e-10, "fatol": 1e-8, "maxiter": 500},
        )
        if best is None or result.fun < best.fun:
            best = result
    omega_m, h = best.x
    chi2, absolute_magnitude = likelihood.score_model_distance(
        lcdm_distance_modulus(likelihood.z, omega_m, h)
    )
    return {
        "chi2": chi2,
        "omega_m": float(omega_m),
        "h": float(h),
        "absolute_magnitude": absolute_magnitude,
        "success": bool(best.success),
    }


def score_seed(
    likelihood: PantheonLikelihood,
    seed: int,
    omega_m_h2: float,
    alpha: float,
) -> dict[str, float] | None:
    history = integrate_model1(seed, omega_m_h2, alpha)
    if history is None:
        return None
    chi2, absolute_magnitude = likelihood.score_model_distance(
        history_distance_modulus(history, likelihood.z)
    )
    return {
        "chi2": chi2,
        "absolute_magnitude": absolute_magnitude,
        "h": history.h,
        "omega_m": omega_m_h2 / history.h**2,
        "omega_m_h2": omega_m_h2,
        "alpha": alpha,
    }


def fit_lcdm_joint(
    likelihood: PantheonLikelihood, chronometers: Chronometers
) -> dict[str, float]:
    def objective(parameters: np.ndarray) -> float:
        omega_m, h = parameters
        if not (0.1 <= omega_m <= 0.6 and 0.5 <= h <= 0.9):
            return 1e100
        sn_chi2 = likelihood.score_model_distance(
            lcdm_distance_modulus(likelihood.z, omega_m, h)
        )[0]
        cc_chi2 = chronometers.chi2(
            lcdm_hubble(chronometers.z, omega_m, h)
        )
        return sn_chi2 + cc_chi2

    best: Any = None
    for start in ([0.32, 0.72], [0.25, 0.70], [0.40, 0.76]):
        result = minimize(
            objective,
            np.asarray(start),
            method="Nelder-Mead",
            options={"xatol": 1e-10, "fatol": 1e-8, "maxiter": 500},
        )
        if best is None or result.fun < best.fun:
            best = result
    omega_m, h = best.x
    sn_chi2, absolute_magnitude = likelihood.score_model_distance(
        lcdm_distance_modulus(likelihood.z, omega_m, h)
    )
    cc_chi2 = chronometers.chi2(
        lcdm_hubble(chronometers.z, omega_m, h)
    )
    return {
        "chi2": sn_chi2 + cc_chi2,
        "sn_chi2": sn_chi2,
        "cc_chi2": cc_chi2,
        "omega_m": float(omega_m),
        "h": float(h),
        "absolute_magnitude": absolute_magnitude,
        "success": bool(best.success),
    }


def fit_seed_joint(
    likelihood: PantheonLikelihood,
    chronometers: Chronometers,
    seed: int,
    start_omega_m_h2: float,
    start_alpha: float,
) -> dict[str, float]:
    def components(parameters: np.ndarray) -> tuple[float, float, History] | None:
        omega_m_h2, alpha = parameters
        history = integrate_model1(seed, omega_m_h2, alpha)
        if history is None:
            return None
        sn_chi2 = likelihood.score_model_distance(
            history_distance_modulus(history, likelihood.z)
        )[0]
        cc_chi2 = chronometers.chi2(
            history_hubble(history, chronometers.z)
        )
        return sn_chi2, cc_chi2, history

    def objective(parameters: np.ndarray) -> float:
        result = components(parameters)
        if result is None:
            return 1e100
        return result[0] + result[1]

    start = np.asarray([start_omega_m_h2, start_alpha])
    candidates = []
    for method, options in (
        (
            "Nelder-Mead",
            {"xatol": 2e-9, "fatol": 2e-7, "maxiter": 500},
        ),
        (
            "Powell",
            {"xtol": 2e-9, "ftol": 2e-9, "maxiter": 500},
        ),
    ):
        candidates.append(minimize(objective, start, method=method, options=options))
    best = min(candidates, key=lambda result: result.fun)
    final = components(best.x)
    if final is None:
        raise RuntimeError(f"Seed {seed} joint optimization ended on a crash")
    sn_chi2, cc_chi2, history = final
    return {
        "chi2": sn_chi2 + cc_chi2,
        "sn_chi2": sn_chi2,
        "cc_chi2": cc_chi2,
        "omega_m_h2": float(best.x[0]),
        "alpha": float(best.x[1]),
        "h": history.h,
        "omega_m": float(best.x[0] / history.h**2),
        "optimizer": str(best.method) if hasattr(best, "method") else "best-of-two",
        "success": bool(best.success),
    }


def load_winners(path: Path) -> list[dict[str, float]]:
    payload = json.loads(path.read_text())
    return list(payload["winners"])


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def portable_path(path: Path) -> str:
    """Avoid recording a user-specific absolute path in a tracked artifact."""

    path = path.resolve()
    for anchor in ("output", "raw", "tools"):
        if anchor in path.parts:
            index = path.parts.index(anchor)
            return str(Path(*path.parts[index:]))
    return path.name


def fit_all_seeds_joint(
    likelihood: PantheonLikelihood,
    chronometers: Chronometers,
    winners: list[dict[str, float]],
    lcdm_joint: dict[str, float],
) -> list[dict[str, float]]:
    joint_seed_fits = []
    for winner in winners:
        fit = fit_seed_joint(
            likelihood,
            chronometers,
            int(winner["seed"]),
            float(winner["om_m_h2"]),
            float(winner["alpha"]),
        )
        fit.update(
            {
                "seed": int(winner["seed"]),
                "dchi2": fit["chi2"] - lcdm_joint["chi2"],
            }
        )
        joint_seed_fits.append(fit)
    return joint_seed_fits


def run_verification(args: argparse.Namespace) -> dict[str, Any]:
    likelihood = PantheonLikelihood.from_release(args.pantheon_dir)
    chronometers = Chronometers.from_markdown(args.chronometers)
    winners = load_winners(args.winner_artifact)

    lcdm_sn = fit_lcdm_sn(likelihood)
    expected_region_recovered = (
        abs(lcdm_sn["omega_m"] - 0.33) <= 0.02
        and abs(lcdm_sn["h"] - 0.735) <= 0.02
        and abs(lcdm_sn["absolute_magnitude"] - (-19.25)) <= 0.05
    )
    output: dict[str, Any] = {
        "configuration": {
            "pantheon_dir": portable_path(args.pantheon_dir),
            "chronometers": portable_path(args.chronometers),
            "winner_artifact": portable_path(args.winner_artifact),
            "omega_r_h2": OMEGA_R_H2,
            "a_initial": A_INITIAL,
            "n_steps": N_STEPS,
            "rng": "numpy.random.default_rng(seed).standard_normal(1999)",
            "cc_covariance": chronometers.covariance_type,
        },
        "pantheon": {
            "n_rows": len(likelihood.z),
            "n_calibrators": int(np.sum(likelihood.is_calibrator)),
        },
        "lcdm_sn": lcdm_sn,
        "f2_pass": expected_region_recovered,
    }
    if not expected_region_recovered:
        output["stopped"] = "F2"
        return output

    fixed_seed_scores = []
    for winner in winners:
        score = score_seed(
            likelihood,
            int(winner["seed"]),
            float(winner["om_m_h2"]),
            float(winner["alpha"]),
        )
        if score is None:
            fixed_seed_scores.append(
                {"seed": int(winner["seed"]), "crashed": True}
            )
            continue
        claimed_chi2 = (
            float(json.loads(args.winner_artifact.read_text())["reference"])
            + float(winner["refined_dchi2"])
        )
        score.update(
            {
                "seed": int(winner["seed"]),
                "dchi2": score["chi2"] - lcdm_sn["chi2"],
                "claimed_chi2": claimed_chi2,
                "chi2_difference_from_claim": score["chi2"] - claimed_chi2,
            }
        )
        fixed_seed_scores.append(score)

    f3_pass = all(
        not score.get("crashed", False)
        and score["dchi2"] < 0.0
        and abs(score["chi2_difference_from_claim"]) <= 0.3
        for score in fixed_seed_scores
    )
    output["fixed_seed_scores"] = fixed_seed_scores
    output["f3_pass"] = f3_pass
    if not f3_pass:
        output["stopped"] = "F3"
        return output

    lcdm_joint = fit_lcdm_joint(likelihood, chronometers)
    joint_seed_fits = fit_all_seeds_joint(
        likelihood, chronometers, winners, lcdm_joint
    )

    seed_57684 = next(
        result for result in joint_seed_fits if result["seed"] == 57684
    )
    output["lcdm_joint"] = lcdm_joint
    output["joint_seed_fits"] = joint_seed_fits
    output["f4_pass"] = seed_57684["dchi2"] < 0.0
    if not output["f4_pass"]:
        output["stopped"] = "F4"

    if args.cc_upstream_data is not None or args.cc_systematics is not None:
        if args.cc_upstream_data is None or args.cc_systematics is None:
            raise ValueError(
                "Both --cc-upstream-data and --cc-systematics are required"
            )
        full_chronometers = Chronometers.from_upstream_repository(
            args.cc_upstream_data, args.cc_systematics
        )
        rows_match = (
            np.array_equal(chronometers.z, full_chronometers.z)
            and np.array_equal(chronometers.hubble, full_chronometers.hubble)
            and np.array_equal(chronometers.sigma, full_chronometers.sigma)
        )
        full_lcdm_joint = fit_lcdm_joint(likelihood, full_chronometers)
        full_joint_seed_fits = fit_all_seeds_joint(
            likelihood, full_chronometers, winners, full_lcdm_joint
        )
        full_seed_57684 = next(
            result
            for result in full_joint_seed_fits
            if result["seed"] == 57684
        )
        output["cc_upstream_check"] = {
            "rows_match_exactly": rows_match,
            "data_sha256": sha256(args.cc_upstream_data),
            "systematics_sha256": sha256(args.cc_systematics),
            "covariance_type": full_chronometers.covariance_type,
            "covariance_determinant": float(
                np.linalg.det(full_chronometers.covariance)
            ),
            "lcdm_joint": full_lcdm_joint,
            "joint_seed_fits": full_joint_seed_fits,
            "seed_57684_survives": full_seed_57684["dchi2"] < 0.0,
        }
    return output


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pantheon-dir", type=Path, required=True)
    parser.add_argument("--chronometers", type=Path, required=True)
    parser.add_argument("--winner-artifact", type=Path, required=True)
    parser.add_argument("--cc-upstream-data", type=Path)
    parser.add_argument("--cc-systematics", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    result = run_verification(args)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
