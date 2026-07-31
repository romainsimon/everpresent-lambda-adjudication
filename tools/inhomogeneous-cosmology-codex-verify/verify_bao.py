"""Independent BAO and sound-horizon verification for Everpresent Lambda.

This module intentionally imports only the earlier Codex verification module.
It does not import tools/inhomogeneous-cosmology or reuse the E4 BAO code.
The preregistered gates are frozen in:

  output/everpresent-paper-verification-preregistration-2026-07-28.md

The reported E4 optimum points are used only as fixed comparison points and
as optimizer starts. All likelihood components are recomputed here.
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

import verify


C_KM_S = 299792.458
OMEGA_B_H2 = 0.02237
OMEGA_GAMMA_H2 = 2.469e-5
PLANCK_OMEGA_M_H2 = 0.1430
PLANCK_H = 0.6736
PLANCK_Z_DRAG = 1059.94
PLANCK_R_DRAG_MPC = 147.09


@dataclass(frozen=True)
class PantheonJointLikelihood:
    """Pantheon+ likelihood with an explicit luminosity-factor convention."""

    base: verify.PantheonLikelihood
    z_hel: np.ndarray
    convention: str

    @classmethod
    def from_release(
        cls, release_dir: Path, convention: str
    ) -> "PantheonJointLikelihood":
        if convention not in {"legacy", "official"}:
            raise ValueError(f"Unknown Pantheon+ convention {convention}")
        base = verify.PantheonLikelihood.from_release(release_dir)
        table = np.genfromtxt(
            release_dir / "Pantheon+SH0ES.dat",
            names=True,
            dtype=None,
            encoding="utf-8",
        )
        calibrator = np.asarray(table["IS_CALIBRATOR"], dtype=int) == 1
        z_hd = np.asarray(table["zHD"], dtype=float)
        keep = calibrator | (z_hd > 0.01)
        if not np.array_equal(base.z, z_hd[keep]):
            raise ValueError("Pantheon+ mask differs from the base likelihood")
        return cls(
            base=base,
            z_hel=np.asarray(table["zHEL"], dtype=float)[keep],
            convention=convention,
        )

    @property
    def z(self) -> np.ndarray:
        return self.base.z

    def score_model_distance(
        self, model_distance_modulus: np.ndarray
    ) -> tuple[float, float]:
        return self.base.score_model_distance(model_distance_modulus)

    def distance_modulus(self, history: verify.History) -> np.ndarray:
        luminosity_redshift = (
            self.z if self.convention == "legacy" else self.z_hel
        )
        return history_distance_modulus_two_redshift(
            history,
            integral_redshift=self.z,
            luminosity_redshift=luminosity_redshift,
        )


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def history_distance_modulus_two_redshift(
    history: verify.History,
    integral_redshift: np.ndarray,
    luminosity_redshift: np.ndarray,
) -> np.ndarray:
    """Distance modulus with separately specified integral and final factors."""

    integral_redshift = np.asarray(integral_redshift, dtype=float)
    luminosity_redshift = np.asarray(luminosity_redshift, dtype=float)
    if integral_redshift.shape != luminosity_redshift.shape:
        raise ValueError("Redshift arrays must have the same shape")

    a = history.scale_factor
    integrand = 1.0 / (a**2 * history.hubble_over_100)
    cumulative = np.concatenate(([0.0], cumulative_trapezoid(integrand, a)))
    comoving = C_KM_S / 100.0 * np.abs(cumulative - cumulative[-1])
    history_z = 1.0 / a - 1.0
    order = np.argsort(history_z)
    distance = np.interp(
        integral_redshift,
        history_z[order],
        comoving[order],
    )
    luminosity_distance = (1.0 + luminosity_redshift) * distance
    return 5.0 * np.log10(luminosity_distance) + 25.0


def z_drag_eh98_raw(
    omega_m_h2: float, omega_b_h2: float = OMEGA_B_H2
) -> float:
    """Eisenstein and Hu 1998 equation 4."""

    b1 = 0.313 * omega_m_h2 ** (-0.419) * (
        1.0 + 0.607 * omega_m_h2**0.674
    )
    b2 = 0.238 * omega_m_h2**0.223
    return float(
        1291.0
        * omega_m_h2**0.251
        / (1.0 + 0.659 * omega_m_h2**0.828)
        * (1.0 + b1 * omega_b_h2**b2)
    )


Z_DRAG_CALIBRATION = PLANCK_Z_DRAG / z_drag_eh98_raw(
    PLANCK_OMEGA_M_H2, OMEGA_B_H2
)


def z_drag_eh98(
    omega_m_h2: float,
    omega_b_h2: float = OMEGA_B_H2,
    *,
    calibrated: bool = True,
) -> float:
    raw = z_drag_eh98_raw(omega_m_h2, omega_b_h2)
    return float(raw * Z_DRAG_CALIBRATION if calibrated else raw)


def sound_speed(
    scale_factor: np.ndarray, omega_b_h2: float = OMEGA_B_H2
) -> np.ndarray:
    baryon_loading = (
        0.75 * omega_b_h2 / OMEGA_GAMMA_H2 * scale_factor
    )
    return C_KM_S / np.sqrt(3.0 * (1.0 + baryon_loading))


def integrate_sound_horizon(
    history: verify.History,
    omega_m_h2: float,
    *,
    omega_b_h2: float = OMEGA_B_H2,
    omega_r_h2: float = verify.OMEGA_R_H2,
    calibrated_drag: bool = True,
    early_floor: float = 1e-9,
    include_early_completion: bool = True,
    n_early: int = 20000,
    n_history: int = 20000,
) -> tuple[float, float, float, float]:
    """Return total, early, history r_d and z_d in Mpc.

    The history interval includes an interpolated endpoint at a_drag. This
    avoids dropping the partial final grid cell when a_drag is not a stored
    Model-1 grid point.
    """

    z_drag = z_drag_eh98(
        omega_m_h2, omega_b_h2, calibrated=calibrated_drag
    )
    a_drag = 1.0 / (1.0 + z_drag)
    a_start = float(history.scale_factor[0])
    if a_drag <= a_start:
        raise ValueError("Drag epoch must be after the stored history start")

    early = 0.0
    if include_early_completion:
        early_a = np.geomspace(early_floor, a_start, n_early)
        early_h = np.sqrt(
            omega_m_h2 / early_a**3 + omega_r_h2 / early_a**4
        )
        early_integrand = sound_speed(
            early_a, omega_b_h2
        ) / (100.0 * early_a**2 * early_h)
        early = float(np.trapezoid(early_integrand, early_a))

    history_a = np.geomspace(a_start, a_drag, n_history)
    history_h = np.interp(
        np.log(history_a),
        np.log(history.scale_factor),
        history.hubble_over_100,
    )
    history_integrand = sound_speed(
        history_a, omega_b_h2
    ) / (100.0 * history_a**2 * history_h)
    late = float(np.trapezoid(history_integrand, history_a))
    return early + late, early, late, z_drag


def lcdm_history(
    omega_m: float,
    h: float,
    *,
    n_steps: int = verify.N_STEPS,
    a_initial: float = verify.A_INITIAL,
    omega_r_h2: float = verify.OMEGA_R_H2,
) -> verify.History:
    a = np.geomspace(a_initial, 1.0, n_steps)
    omega_m_h2 = omega_m * h**2
    omega_lambda_h2 = h**2 - omega_m_h2 - omega_r_h2
    hubble = np.sqrt(
        omega_m_h2 / a**3
        + omega_r_h2 / a**4
        + omega_lambda_h2
    )
    return verify.History(
        scale_factor=a,
        hubble_over_100=hubble,
        cosmological_constant=np.full_like(a, 3.0 * omega_lambda_h2),
    )


@dataclass(frozen=True)
class BAOLikelihood:
    redshift: np.ndarray
    observed: np.ndarray
    quantity: tuple[str, ...]
    covariance: np.ndarray
    covariance_factor: tuple[np.ndarray, bool]

    @classmethod
    def from_official_files(
        cls, mean_path: Path, covariance_path: Path
    ) -> "BAOLikelihood":
        rows: list[tuple[float, float, str]] = []
        for line in mean_path.read_text().splitlines():
            fields = line.split()
            if len(fields) != 3 or line.lstrip().startswith("#"):
                continue
            rows.append((float(fields[0]), float(fields[1]), fields[2]))
        covariance = np.loadtxt(covariance_path)
        if covariance.shape != (len(rows), len(rows)):
            raise ValueError(
                f"Expected {len(rows)} square covariance, got "
                f"{covariance.shape}"
            )
        return cls(
            redshift=np.asarray([row[0] for row in rows]),
            observed=np.asarray([row[1] for row in rows]),
            quantity=tuple(row[2] for row in rows),
            covariance=covariance,
            covariance_factor=cho_factor(
                covariance, lower=True, check_finite=True
            ),
        )

    def prediction(
        self, history: verify.History, sound_horizon_mpc: float
    ) -> np.ndarray:
        a = history.scale_factor
        integrand = 1.0 / (a**2 * history.hubble_over_100)
        integral = np.concatenate(
            ([0.0], cumulative_trapezoid(integrand, a))
        )
        comoving = (
            C_KM_S / 100.0 * np.abs(integral - integral[-1])
        )
        history_z = 1.0 / a - 1.0
        order = np.argsort(history_z)

        prediction = np.empty(len(self.redshift))
        for index, (z, quantity) in enumerate(
            zip(self.redshift, self.quantity, strict=True)
        ):
            transverse = float(np.interp(z, history_z[order], comoving[order]))
            hubble = 100.0 * float(
                np.interp(
                    z,
                    history_z[order],
                    history.hubble_over_100[order],
                )
            )
            radial = C_KM_S / hubble
            if quantity == "DM_over_rs":
                value = transverse / sound_horizon_mpc
            elif quantity == "DH_over_rs":
                value = radial / sound_horizon_mpc
            elif quantity == "DV_over_rs":
                value = (
                    z * transverse**2 * radial
                ) ** (1.0 / 3.0) / sound_horizon_mpc
            else:
                raise ValueError(f"Unknown BAO quantity {quantity}")
            prediction[index] = value
        return prediction

    def chi2(
        self, history: verify.History, sound_horizon_mpc: float
    ) -> float:
        residual = self.prediction(history, sound_horizon_mpc) - self.observed
        return float(
            residual @ cho_solve(self.covariance_factor, residual)
        )


def components(
    likelihood: PantheonJointLikelihood,
    chronometers: verify.Chronometers,
    bao: BAOLikelihood,
    history: verify.History,
    omega_m_h2: float,
    *,
    calibrated_drag: bool = True,
    omega_b_h2: float = OMEGA_B_H2,
) -> dict[str, float]:
    sn_chi2, absolute_magnitude = likelihood.score_model_distance(
        likelihood.distance_modulus(history)
    )
    cc_chi2 = chronometers.chi2(
        verify.history_hubble(history, chronometers.z)
    )
    rd, rd_early, rd_history, z_drag = integrate_sound_horizon(
        history,
        omega_m_h2,
        omega_b_h2=omega_b_h2,
        calibrated_drag=calibrated_drag,
    )
    bao_chi2 = bao.chi2(history, rd)
    return {
        "chi2": sn_chi2 + cc_chi2 + bao_chi2,
        "sn": sn_chi2,
        "cc": cc_chi2,
        "bao": bao_chi2,
        "rd": rd,
        "rd_early": rd_early,
        "rd_history": rd_history,
        "z_drag": z_drag,
        "absolute_magnitude": absolute_magnitude,
        "h": history.h,
    }


def fit_lcdm_joint(
    likelihood: PantheonJointLikelihood,
    chronometers: verify.Chronometers,
    bao: BAOLikelihood,
) -> dict[str, float]:
    def objective(parameters: np.ndarray) -> float:
        omega_m, h = parameters
        if not (0.1 <= omega_m <= 0.6 and 0.5 <= h <= 0.9):
            return 1e100
        history = lcdm_history(float(omega_m), float(h))
        return components(
            likelihood,
            chronometers,
            bao,
            history,
            float(omega_m * h**2),
        )["chi2"]

    candidates = []
    for start in (
        [0.305, 0.695],
        [0.33, 0.735],
        [0.25, 0.68],
        [0.40, 0.75],
    ):
        candidates.append(
            minimize(
                objective,
                np.asarray(start),
                method="Nelder-Mead",
                options={
                    "xatol": 2e-8,
                    "fatol": 2e-6,
                    "maxiter": 500,
                },
            )
        )
    best = min(candidates, key=lambda result: result.fun)
    omega_m, h = best.x
    result = components(
        likelihood,
        chronometers,
        bao,
        lcdm_history(float(omega_m), float(h)),
        float(omega_m * h**2),
    )
    result.update(
        {
            "omega_m": float(omega_m),
            "h": float(h),
            "success": bool(best.success),
        }
    )
    return result


def fit_seed_joint(
    likelihood: PantheonJointLikelihood,
    chronometers: verify.Chronometers,
    bao: BAOLikelihood,
    seed: int,
    starts: list[tuple[float, float]],
) -> dict[str, float]:
    def evaluate_log(log_parameters: np.ndarray) -> dict[str, float] | None:
        omega_m_h2, alpha = np.exp(log_parameters)
        if not (0.005 <= omega_m_h2 <= 1.2):
            return None
        if not (5e-4 <= alpha <= 0.03):
            return None
        history = verify.integrate_model1(
            seed,
            float(omega_m_h2),
            float(alpha),
        )
        if history is None:
            return None
        result = components(
            likelihood,
            chronometers,
            bao,
            history,
            float(omega_m_h2),
        )
        result.update(
            {
                "omega_m_h2": float(omega_m_h2),
                "alpha": float(alpha),
                "omega_m": float(omega_m_h2 / history.h**2),
            }
        )
        return result

    def objective(log_parameters: np.ndarray) -> float:
        result = evaluate_log(log_parameters)
        return 1e100 if result is None else result["chi2"]

    candidates = []
    unique_starts = []
    for start in starts:
        if start not in unique_starts:
            unique_starts.append(start)
    for start in unique_starts:
        for method, options in (
            (
                "Nelder-Mead",
                {"xatol": 2e-5, "fatol": 2e-3, "maxiter": 500},
            ),
            (
                "Powell",
                {"xtol": 2e-5, "ftol": 2e-5, "maxiter": 300},
            ),
        ):
            candidates.append(
                minimize(
                    objective,
                    np.log(np.asarray(start)),
                    method=method,
                    options=options,
                )
            )
    best = min(candidates, key=lambda result: result.fun)
    result = evaluate_log(best.x)
    if result is None:
        raise RuntimeError(f"Seed {seed} optimization ended on a crash")
    result.update(
        {
            "seed": seed,
            "success": bool(best.success),
            "optimizer_message": str(best.message),
            "n_function_evaluations": int(
                sum(candidate.nfev for candidate in candidates)
            ),
        }
    )
    return result


def fixed_e4_points(
    likelihood: PantheonJointLikelihood,
    chronometers: verify.Chronometers,
    bao: BAOLikelihood,
    e4_payload: dict[str, Any],
) -> list[dict[str, float]]:
    results = []
    for row in e4_payload["results"]:
        seed = int(row["seed"])
        omega_m_h2 = float(row["om_m_h2"])
        alpha = float(row["alpha"])
        history = verify.integrate_model1(seed, omega_m_h2, alpha)
        if history is None:
            results.append({"seed": seed, "crashed": True})
            continue
        independent = components(
            likelihood,
            chronometers,
            bao,
            history,
            omega_m_h2,
        )
        independent.update(
            {
                "seed": seed,
                "omega_m_h2": omega_m_h2,
                "alpha": alpha,
                "target_sn": float(row["sn"]),
                "target_cc": float(row["cc"]),
                "target_bao": float(row["bao"]),
                "target_rd": float(row["rd"]),
                "difference_sn": independent["sn"] - float(row["sn"]),
                "difference_cc": independent["cc"] - float(row["cc"]),
                "difference_bao": independent["bao"] - float(row["bao"]),
                "difference_rd": independent["rd"] - float(row["rd"]),
            }
        )
        results.append(independent)
    return results


def winner_rows(
    payload: dict[str, Any], convention: str
) -> list[dict[str, float]]:
    """Read either the original winner artifact or the dual-scan artifact."""

    if "winners" in payload:
        return payload["winners"]
    return payload["conventions"][convention]["winners"]


def fixed_winner_sn_audit(
    likelihood: PantheonJointLikelihood,
    rows: list[dict[str, float]],
) -> list[dict[str, float]]:
    """Check the convention-specific fixed-history score against scan output."""

    audit = []
    covariance_inverse = np.linalg.inv(likelihood.base.covariance)
    one = np.ones(len(likelihood.z))
    inverse_one = covariance_inverse @ one
    one_inverse_one = float(one @ inverse_one)
    for row in rows:
        seed = int(row["seed"])
        omega_m_h2 = float(row["omega_m_h2"])
        alpha = float(row["alpha"])
        history = verify.integrate_model1(seed, omega_m_h2, alpha)
        if history is None:
            audit.append({"seed": seed, "crashed": True})
            continue
        model_mu = likelihood.distance_modulus(history)
        chi2_cholesky, absolute_magnitude = likelihood.score_model_distance(
            model_mu
        )
        anchored_mu = np.where(
            likelihood.base.is_calibrator,
            likelihood.base.cepheid_distance_modulus,
            model_mu,
        )
        difference = likelihood.base.apparent_magnitude - anchored_mu
        explicit_absolute_magnitude = float(
            inverse_one @ difference / one_inverse_one
        )
        explicit_residual = difference - explicit_absolute_magnitude
        chi2_full_scan_algebra = float(
            explicit_residual @ covariance_inverse @ explicit_residual
        )
        target = float(row["chi2"])
        audit.append(
            {
                "seed": seed,
                "chi2_cholesky": chi2_cholesky,
                "chi2_full_scan_algebra": chi2_full_scan_algebra,
                "target_chi2": target,
                "cholesky_difference": chi2_cholesky - target,
                "full_scan_algebra_difference": (
                    chi2_full_scan_algebra - target
                ),
                "absolute_magnitude": absolute_magnitude,
            }
        )
    return audit


def robustness_checks(
    bao: BAOLikelihood,
    e4_payload: dict[str, Any],
) -> dict[str, Any]:
    planck_history = lcdm_history(
        PLANCK_OMEGA_M_H2 / PLANCK_H**2, PLANCK_H
    )
    planck_cal = integrate_sound_horizon(
        planck_history, PLANCK_OMEGA_M_H2, calibrated_drag=True
    )
    planck_raw = integrate_sound_horizon(
        planck_history, PLANCK_OMEGA_M_H2, calibrated_drag=False
    )

    winner_checks = []
    for row in e4_payload["results"]:
        seed = int(row["seed"])
        omega_m_h2 = float(row["om_m_h2"])
        alpha = float(row["alpha"])
        history = verify.integrate_model1(seed, omega_m_h2, alpha)
        if history is None:
            continue
        calibrated = integrate_sound_horizon(
            history, omega_m_h2, calibrated_drag=True
        )
        raw = integrate_sound_horizon(
            history, omega_m_h2, calibrated_drag=False
        )
        no_early = integrate_sound_horizon(
            history,
            omega_m_h2,
            calibrated_drag=True,
            include_early_completion=False,
        )
        low_baryon = integrate_sound_horizon(
            history,
            omega_m_h2,
            omega_b_h2=0.02137,
            calibrated_drag=True,
        )
        high_baryon = integrate_sound_horizon(
            history,
            omega_m_h2,
            omega_b_h2=0.02337,
            calibrated_drag=True,
        )
        no_lambda_history = lcdm_history(
            omega_m=omega_m_h2 / history.h**2,
            h=history.h,
        )
        matter_radiation_rd = integrate_sound_horizon(
            no_lambda_history,
            omega_m_h2,
            calibrated_drag=True,
        )
        winner_checks.append(
            {
                "seed": seed,
                "calibrated_rd": calibrated[0],
                "raw_drag_rd": raw[0],
                "early_completion_contribution": calibrated[1],
                "without_early_completion_rd": no_early[0],
                "low_baryon_rd": low_baryon[0],
                "high_baryon_rd": high_baryon[0],
                "same_matter_no_stochastic_lambda_rd": matter_radiation_rd[0],
                "stochastic_lambda_rd_shift": (
                    calibrated[0] - matter_radiation_rd[0]
                ),
                "bao_chi2_calibrated": bao.chi2(history, calibrated[0]),
                "bao_chi2_raw_drag": bao.chi2(history, raw[0]),
            }
        )
    return {
        "planck": {
            "calibrated_rd": planck_cal[0],
            "calibrated_z_drag": planck_cal[3],
            "raw_drag_rd": planck_raw[0],
            "raw_z_drag": planck_raw[3],
            "target_rd": PLANCK_R_DRAG_MPC,
        },
        "winners": winner_checks,
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pantheon-dir", type=Path, required=True)
    parser.add_argument(
        "--pantheon-convention",
        choices=("legacy", "official"),
        default="legacy",
    )
    parser.add_argument("--chronometers", type=Path, required=True)
    parser.add_argument("--bao-mean", type=Path, required=True)
    parser.add_argument("--bao-covariance", type=Path, required=True)
    parser.add_argument("--winner-artifact", type=Path, required=True)
    parser.add_argument("--e4-artifact", type=Path, required=True)
    parser.add_argument("--cc-upstream-data", type=Path)
    parser.add_argument("--cc-systematics", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--skip-refit",
        action="store_true",
        help="Run fixed-point and robustness checks without joint refits",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    likelihood = PantheonJointLikelihood.from_release(
        args.pantheon_dir, args.pantheon_convention
    )
    if args.cc_upstream_data is None and args.cc_systematics is None:
        chronometers = verify.Chronometers.from_markdown(args.chronometers)
    elif (
        args.cc_upstream_data is not None
        and args.cc_systematics is not None
    ):
        chronometers = verify.Chronometers.from_upstream_repository(
            args.cc_upstream_data, args.cc_systematics
        )
    else:
        raise ValueError(
            "Both --cc-upstream-data and --cc-systematics are required"
        )
    bao = BAOLikelihood.from_official_files(
        args.bao_mean, args.bao_covariance
    )
    winner_payload = json.loads(args.winner_artifact.read_text())
    e4_payload = json.loads(args.e4_artifact.read_text())
    selected_winners = winner_rows(
        winner_payload, args.pantheon_convention
    )

    fixed = fixed_e4_points(
        likelihood, chronometers, bao, e4_payload
    )
    robust = robustness_checks(bao, e4_payload)
    fixed_winner_audit = fixed_winner_sn_audit(
        likelihood, selected_winners
    )
    fixed_winner_tolerance = 1e-6
    output: dict[str, Any] = {
        "configuration": {
            "pantheon_rows": len(likelihood.z),
            "pantheon_convention": args.pantheon_convention,
            "pantheon_integral_redshift": "zHD",
            "pantheon_luminosity_factor_redshift": (
                "zHD"
                if args.pantheon_convention == "legacy"
                else "zHEL"
            ),
            "chronometer_covariance": chronometers.covariance_type,
            "chronometer_data_sha256": (
                sha256(args.cc_upstream_data)
                if args.cc_upstream_data is not None
                else sha256(args.chronometers)
            ),
            "chronometer_systematics_sha256": (
                sha256(args.cc_systematics)
                if args.cc_systematics is not None
                else None
            ),
            "bao_rows": len(bao.redshift),
            "bao_mean_sha256": sha256(args.bao_mean),
            "bao_covariance_sha256": sha256(args.bao_covariance),
            "omega_b_h2": OMEGA_B_H2,
            "omega_gamma_h2": OMEGA_GAMMA_H2,
            "omega_r_h2": verify.OMEGA_R_H2,
            "drag_formula": "EH98 raw shape with Planck z_drag calibration",
            "optimizer": "independent multi-start Nelder-Mead plus Powell",
        },
        "artifact_audit": {
            "stored_planck_rd_gate": e4_payload.get("planck_rd_gate"),
            "paper_planck_rd_gate": 146.8,
            "stored_gate_matches_paper": (
                abs(float(e4_payload.get("planck_rd_gate", np.nan)) - 146.8)
                <= 0.5
            ),
        },
        "fixed_e4_points": fixed,
        "fixed_winner_sn_audit": fixed_winner_audit,
        "integrity_checks": {
            "fixed_winner_sn_tolerance": fixed_winner_tolerance,
            "full_scan_algebra_matches": all(
                abs(row["full_scan_algebra_difference"])
                <= fixed_winner_tolerance
                for row in fixed_winner_audit
                if not row.get("crashed", False)
            ),
            "maximum_full_scan_algebra_difference": max(
                abs(row["full_scan_algebra_difference"])
                for row in fixed_winner_audit
                if not row.get("crashed", False)
            ),
            "maximum_cholesky_difference": max(
                abs(row["cholesky_difference"])
                for row in fixed_winner_audit
                if not row.get("crashed", False)
            ),
            "scoring_note": (
                "The joint fit uses Cholesky solves. The full scan used an "
                "explicit covariance inverse; both values are retained."
            ),
        },
        "robustness": robust,
    }

    if not args.skip_refit:
        lcdm = fit_lcdm_joint(likelihood, chronometers, bao)
        output["lcdm_joint"] = lcdm
        winner_by_seed = {
            int(row["seed"]): row for row in selected_winners
        }
        refits = []
        for e4_row in e4_payload["results"]:
            seed = int(e4_row["seed"])
            sn_row = winner_by_seed[seed]
            sn_omega_m_h2 = float(
                sn_row["omega_m_h2"]
                if "omega_m_h2" in sn_row
                else sn_row["om_m_h2"]
            )
            starts = [
                (
                    float(e4_row["om_m_h2"]),
                    float(e4_row["alpha"]),
                ),
                (
                    sn_omega_m_h2,
                    float(sn_row["alpha"]),
                ),
            ]
            result = fit_seed_joint(
                likelihood, chronometers, bao, seed, starts
            )
            result["dchi2"] = result["chi2"] - lcdm["chi2"]
            refits.append(result)
        output["joint_refits"] = refits
        output["n_survivors"] = sum(
            row["dchi2"] <= 0.0 for row in refits
        )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
