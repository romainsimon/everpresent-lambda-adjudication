"""Independent full 90,000-seed Everpresent Lambda selection.

The scan uses the frozen E2 grid and seed map but no implementation from
tools/inhomogeneous-cosmology. It scores two Pantheon+ conventions from the
same histories:

  legacy: zHD is used in both the distance integral and luminosity factor,
  official: zHD is used in the integral and zHEL in the luminosity factor.

Run one or more scan shards, then combine and refine:

  python verify_full_90k.py scan ... --seed-start 0 --seed-stop 22500
  python verify_full_90k.py combine ... --shards shard0.npz ...
"""

from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import time
from pathlib import Path
from typing import Any

import numpy as np
from numba import njit, prange
from scipy.optimize import minimize

import verify


OMEGA_GRID = np.round(np.geomspace(0.02, 0.90, 14), 4)
ALPHA_GRID = np.round(
    np.concatenate(
        [
            np.linspace(0.001, 0.004, 3),
            np.linspace(0.005, 0.015, 11),
            np.linspace(0.017, 0.025, 4),
        ]
    ),
    4,
)
H_BAND = (0.55, 0.95)
REFINE_BAND = 25.0
_WORKER_LIKELIHOOD: DualPantheonLikelihood | None = None


class DualPantheonLikelihood:
    """Vectorized anchored likelihood for legacy and official redshift factors."""

    def __init__(self, release_dir: Path):
        base = verify.PantheonLikelihood.from_release(release_dir)
        table = np.genfromtxt(
            release_dir / "Pantheon+SH0ES.dat",
            names=True,
            dtype=None,
            encoding="utf-8",
        )
        full_calibrator = np.asarray(
            table["IS_CALIBRATOR"], dtype=int
        ) == 1
        keep = full_calibrator | (
            np.asarray(table["zHD"], dtype=float) > 0.01
        )
        self.z_hd = base.z
        self.z_hel = np.asarray(table["zHEL"], dtype=float)[keep]
        self.apparent_magnitude = base.apparent_magnitude
        self.calibrator = base.is_calibrator
        self.cepheid_distance = base.cepheid_distance_modulus
        self.covariance_inverse = np.linalg.inv(base.covariance)
        one = np.ones(len(self.z_hd))
        self.inverse_one = self.covariance_inverse @ one
        self.one_inverse_one = float(one @ self.inverse_one)

        a = np.geomspace(verify.A_INITIAL, 1.0, verify.N_STEPS)
        history_z = 1.0 / a - 1.0
        ascending_z = history_z[::-1]
        indices = np.searchsorted(ascending_z, self.z_hd, side="left")
        indices = np.clip(indices, 1, len(ascending_z) - 1)
        low = ascending_z[indices - 1]
        high = ascending_z[indices]
        self.interpolation_weight = (
            self.z_hd - low
        ) / np.maximum(high - low, 1e-300)
        self.interpolation_index = indices

    def score_mu(self, model_mu: np.ndarray) -> np.ndarray:
        residual_base = self.apparent_magnitude[None, :] - model_mu
        absolute_magnitude = (
            residual_base @ self.inverse_one / self.one_inverse_one
        )
        residual = residual_base - absolute_magnitude[:, None]
        return np.einsum(
            "si,si->s",
            residual @ self.covariance_inverse,
            residual,
        )

    def chi2_histories(
        self,
        scale_factor: np.ndarray,
        hubble: np.ndarray,
        crashed: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray]:
        integrand = 1.0 / (scale_factor[None, :] ** 2 * hubble)
        segments = (
            0.5
            * (integrand[:, 1:] + integrand[:, :-1])
            * np.diff(scale_factor)[None, :]
        )
        cumulative = np.concatenate(
            [
                np.zeros((hubble.shape[0], 1)),
                np.cumsum(segments, axis=1),
            ],
            axis=1,
        )
        comoving = (
            verify.C_KM_S
            / 100.0
            * (cumulative[:, -1:] - cumulative)
        )
        ascending_comoving = comoving[:, ::-1]
        distance = (
            ascending_comoving[:, self.interpolation_index - 1]
            * (1.0 - self.interpolation_weight)[None, :]
            + ascending_comoving[:, self.interpolation_index]
            * self.interpolation_weight[None, :]
        )

        legacy_mu = (
            5.0
            * np.log10(
                np.maximum(
                    (1.0 + self.z_hd)[None, :] * distance,
                    1e-8,
                )
            )
            + 25.0
        )
        official_mu = (
            5.0
            * np.log10(
                np.maximum(
                    (1.0 + self.z_hel)[None, :] * distance,
                    1e-8,
                )
            )
            + 25.0
        )
        for model_mu in (legacy_mu, official_mu):
            model_mu[:, self.calibrator] = self.cepheid_distance[
                self.calibrator
            ][None, :]
        legacy = self.score_mu(legacy_mu)
        official = self.score_mu(official_mu)
        legacy[crashed] = np.inf
        official[crashed] = np.inf
        return legacy, official

    def lcdm_references(self) -> dict[str, dict[str, float]]:
        def objective(parameters: np.ndarray, official: bool) -> float:
            omega_m, h = parameters
            if not (0.1 <= omega_m <= 0.6 and 0.5 <= h <= 0.9):
                return 1e100
            mu = verify.lcdm_distance_modulus(self.z_hd, omega_m, h)
            if official:
                mu = mu + 5.0 * np.log10(
                    (1.0 + self.z_hel) / (1.0 + self.z_hd)
                )
            mu = mu[None, :]
            mu[:, self.calibrator] = self.cepheid_distance[
                self.calibrator
            ][None, :]
            return float(self.score_mu(mu)[0])

        output = {}
        for name, official in (("legacy", False), ("official", True)):
            candidates = [
                minimize(
                    objective,
                    np.asarray(start),
                    args=(official,),
                    method="Nelder-Mead",
                    options={
                        "xatol": 1e-9,
                        "fatol": 1e-7,
                        "maxiter": 500,
                    },
                )
                for start in ([0.33, 0.735], [0.25, 0.70], [0.45, 0.78])
            ]
            best = min(candidates, key=lambda result: result.fun)
            output[name] = {
                "chi2": float(best.fun),
                "omega_m": float(best.x[0]),
                "h": float(best.x[1]),
            }
        return output


def gaussian_matrix(seeds: np.ndarray) -> np.ndarray:
    output = np.empty((len(seeds), verify.N_STEPS - 1))
    for index, seed in enumerate(seeds):
        output[index] = np.random.default_rng(
            int(seed)
        ).standard_normal(verify.N_STEPS - 1)
    return output


@njit(parallel=True, cache=True)
def _integrate_kernel(
    gaussian_draws: np.ndarray,
    alpha: float,
    omega_m_h2: float,
    a: np.ndarray,
    delta_log_a: float,
    initial_conformal_time: float,
    initial_volume_integrals: np.ndarray,
    initial_volume: float,
) -> tuple[np.ndarray, np.ndarray]:
    n_seed = gaussian_draws.shape[0]
    hubble = np.zeros((n_seed, verify.N_STEPS))
    crashed = np.zeros(n_seed, dtype=np.bool_)
    initial_hubble = np.sqrt(
        omega_m_h2 / a[0] ** 3
        + verify.OMEGA_R_H2 / a[0] ** 4
    )
    for seed_index in prange(n_seed):
        hubble[seed_index, 0] = initial_hubble
        conformal_time = initial_conformal_time
        i0 = initial_volume_integrals[0]
        i1 = initial_volume_integrals[1]
        i2 = initial_volume_integrals[2]
        i3 = initial_volume_integrals[3]
        previous_volume = initial_volume
        action = 0.0
        for index in range(1, verify.N_STEPS):
            delta_t = delta_log_a / hubble[seed_index, index - 1]
            new_conformal_time = (
                conformal_time + delta_t / a[index - 1]
            )
            previous_a3 = a[index - 1] ** 3
            current_a3 = a[index] ** 3
            conformal_time2 = conformal_time * conformal_time
            conformal_time3 = conformal_time2 * conformal_time
            new_conformal_time2 = (
                new_conformal_time * new_conformal_time
            )
            new_conformal_time3 = (
                new_conformal_time2 * new_conformal_time
            )
            i0 += 0.5 * (previous_a3 + current_a3) * delta_t
            i1 += 0.5 * (
                previous_a3 * conformal_time
                + current_a3 * new_conformal_time
            ) * delta_t
            i2 += 0.5 * (
                previous_a3 * conformal_time2
                + current_a3 * new_conformal_time2
            ) * delta_t
            i3 += 0.5 * (
                previous_a3 * conformal_time3
                + current_a3 * new_conformal_time3
            ) * delta_t
            conformal_time = new_conformal_time
            conformal_time2 = conformal_time * conformal_time
            conformal_time3 = conformal_time2 * conformal_time
            volume = (4.0 * np.pi / 3.0) * (
                conformal_time3 * i0
                - 3.0 * conformal_time2 * i1
                + 3.0 * conformal_time * i2
                - i3
            )
            volume_increment = max(volume - previous_volume, 0.0)
            action += (
                8.0
                * np.pi
                * alpha
                * np.sqrt(volume_increment)
                * gaussian_draws[seed_index, index - 1]
            )
            cosmological_constant = action / max(volume, 1e-300)
            previous_volume = volume
            hubble_squared = (
                omega_m_h2 / a[index] ** 3
                + verify.OMEGA_R_H2 / a[index] ** 4
                + cosmological_constant / 3.0
            )
            if hubble_squared <= 0.0 or not np.isfinite(hubble_squared):
                crashed[seed_index] = True
                for remainder in range(index, verify.N_STEPS):
                    hubble[seed_index, remainder] = hubble[
                        seed_index, index - 1
                    ]
                break
            hubble[seed_index, index] = np.sqrt(hubble_squared)
    return hubble, crashed


def integrate_batch(
    gaussian_draws: np.ndarray,
    alpha: float,
    omega_m_h2: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Independent compiled batch form of the scalar Model-1 integrator."""

    log_a = np.linspace(
        np.log(verify.A_INITIAL), 0.0, verify.N_STEPS
    )
    a = np.exp(log_a)
    initial = verify.radiation_era_initial_state(
        omega_m_h2=omega_m_h2,
        omega_r_h2=verify.OMEGA_R_H2,
        a_initial=verify.A_INITIAL,
    )
    hubble, crashed = _integrate_kernel(
        gaussian_draws,
        alpha,
        omega_m_h2,
        a,
        log_a[1] - log_a[0],
        initial.conformal_time,
        initial.volume_integrals,
        initial.volume,
    )
    return a, hubble, crashed


def scan_shard(args: argparse.Namespace) -> None:
    likelihood = DualPantheonLikelihood(args.pantheon_dir)
    references = likelihood.lcdm_references()
    seeds = np.arange(args.seed_start, args.seed_stop)
    draws = gaussian_matrix(seeds)
    n = len(seeds)
    best_legacy = np.full(n, np.inf)
    best_official = np.full(n, np.inf)
    best_legacy_omega = np.zeros(n)
    best_legacy_alpha = np.zeros(n)
    best_official_omega = np.zeros(n)
    best_official_alpha = np.zeros(n)
    best_legacy_h = np.zeros(n)
    best_official_h = np.zeros(n)

    start_time = time.time()
    point = 0
    n_points = len(OMEGA_GRID) * len(ALPHA_GRID)
    for omega_m_h2 in OMEGA_GRID:
        for alpha in ALPHA_GRID:
            point += 1
            a, hubble, crashed = integrate_batch(
                draws, float(alpha), float(omega_m_h2)
            )
            h = hubble[:, -1]
            selected = (
                ~crashed
                & (h > H_BAND[0])
                & (h < H_BAND[1])
            )
            if np.any(selected):
                legacy, official = likelihood.chi2_histories(
                    a,
                    hubble[selected],
                    np.zeros(int(selected.sum()), dtype=bool),
                )
                indices = np.flatnonzero(selected)
                improve_legacy = legacy < best_legacy[indices]
                improve_official = official < best_official[indices]
                legacy_indices = indices[improve_legacy]
                official_indices = indices[improve_official]
                best_legacy[legacy_indices] = legacy[improve_legacy]
                best_official[official_indices] = official[improve_official]
                best_legacy_omega[legacy_indices] = omega_m_h2
                best_legacy_alpha[legacy_indices] = alpha
                best_official_omega[official_indices] = omega_m_h2
                best_official_alpha[official_indices] = alpha
                best_legacy_h[legacy_indices] = h[legacy_indices]
                best_official_h[official_indices] = h[official_indices]
            if point % 10 == 0 or point == n_points:
                legacy_delta = (
                    best_legacy - references["legacy"]["chi2"]
                )
                official_delta = (
                    best_official - references["official"]["chi2"]
                )
                print(
                    f"{args.seed_start}:{args.seed_stop} "
                    f"{point}/{n_points} {time.time() - start_time:.0f}s "
                    f"legacy best {np.min(legacy_delta):+.2f} "
                    f"official best {np.min(official_delta):+.2f}",
                    flush=True,
                )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        args.output,
        seeds=seeds,
        references_json=json.dumps(references),
        best_legacy=best_legacy,
        best_official=best_official,
        best_legacy_omega=best_legacy_omega,
        best_legacy_alpha=best_legacy_alpha,
        best_official_omega=best_official_omega,
        best_official_alpha=best_official_alpha,
        best_legacy_h=best_legacy_h,
        best_official_h=best_official_h,
    )


def score_one(
    likelihood: DualPantheonLikelihood,
    seed: int,
    omega_m_h2: float,
    alpha: float,
    convention: str,
) -> tuple[float, verify.History | None]:
    history = verify.integrate_model1(seed, omega_m_h2, alpha)
    if history is None:
        return np.inf, None
    legacy, official = likelihood.chi2_histories(
        history.scale_factor,
        history.hubble_over_100[None, :],
        np.zeros(1, dtype=bool),
    )
    score = legacy[0] if convention == "legacy" else official[0]
    return float(score), history


def refine_candidate(
    likelihood: DualPantheonLikelihood,
    seed: int,
    start_omega: float,
    start_alpha: float,
    convention: str,
) -> dict[str, float]:
    def objective(log_parameters: np.ndarray) -> float:
        omega_m_h2, alpha = np.exp(log_parameters)
        if not (0.01 <= omega_m_h2 <= 1.0):
            return 1e100
        if not (0.001 <= alpha <= 0.025):
            return 1e100
        return score_one(
            likelihood,
            seed,
            float(omega_m_h2),
            float(alpha),
            convention,
        )[0]

    candidates = [
        minimize(
            objective,
            np.log([start_omega, start_alpha]),
            method=method,
            options=options,
        )
        for method, options in (
            (
                "Nelder-Mead",
                {"xatol": 1e-4, "fatol": 1e-3, "maxiter": 300},
            ),
            (
                "Powell",
                {"xtol": 1e-5, "ftol": 1e-5, "maxiter": 300},
            ),
        )
    ]
    best = min(candidates, key=lambda result: result.fun)
    omega_m_h2, alpha = np.exp(best.x)
    score, history = score_one(
        likelihood,
        seed,
        float(omega_m_h2),
        float(alpha),
        convention,
    )
    if history is None:
        raise RuntimeError(f"Seed {seed} refinement crashed")
    return {
        "seed": seed,
        "chi2": score,
        "omega_m_h2": float(omega_m_h2),
        "alpha": float(alpha),
        "h": history.h,
        "omega_m": float(omega_m_h2 / history.h**2),
    }


def initialize_refinement_worker(release_dir: str) -> None:
    global _WORKER_LIKELIHOOD
    _WORKER_LIKELIHOOD = DualPantheonLikelihood(Path(release_dir))


def refine_candidate_worker(
    task: tuple[int, float, float, str],
) -> dict[str, float]:
    if _WORKER_LIKELIHOOD is None:
        raise RuntimeError("Refinement worker was not initialized")
    seed, omega_m_h2, alpha, convention = task
    return refine_candidate(
        _WORKER_LIKELIHOOD,
        seed,
        omega_m_h2,
        alpha,
        convention,
    )


def combine_and_refine(args: argparse.Namespace) -> None:
    likelihood = DualPantheonLikelihood(args.pantheon_dir)
    references = likelihood.lcdm_references()
    loaded = [np.load(path) for path in args.shards]
    order = np.argsort(np.concatenate([item["seeds"] for item in loaded]))
    combined: dict[str, np.ndarray] = {}
    for key in (
        "seeds",
        "best_legacy",
        "best_official",
        "best_legacy_omega",
        "best_legacy_alpha",
        "best_official_omega",
        "best_official_alpha",
        "best_legacy_h",
        "best_official_h",
    ):
        combined[key] = np.concatenate(
            [item[key] for item in loaded]
        )[order]
    if not np.array_equal(
        combined["seeds"], np.arange(90000)
    ):
        raise ValueError("Shards do not cover seeds 0 through 89999 exactly")

    output: dict[str, Any] = {
        "n_seeds": 90000,
        "grid_points": int(len(OMEGA_GRID) * len(ALPHA_GRID)),
        "references": references,
        "h_band": list(H_BAND),
        "conventions": {},
    }
    for convention in ("legacy", "official"):
        best = combined[f"best_{convention}"]
        omega = combined[f"best_{convention}_omega"]
        alpha = combined[f"best_{convention}_alpha"]
        reference = references[convention]["chi2"]
        delta = best - reference
        candidate_indices = np.flatnonzero(
            np.isfinite(best) & (delta < REFINE_BAND)
        )
        ordered_indices = candidate_indices[
            np.argsort(best[candidate_indices])
        ]
        tasks = [
            (
                int(combined["seeds"][index]),
                float(omega[index]),
                float(alpha[index]),
                convention,
            )
            for index in ordered_indices
        ]
        refined = []
        context = mp.get_context("spawn")
        with context.Pool(
            processes=args.workers,
            initializer=initialize_refinement_worker,
            initargs=(str(args.pantheon_dir),),
        ) as pool:
            rows = pool.imap(refine_candidate_worker, tasks)
            for count, row in enumerate(rows, start=1):
                row["dchi2"] = row["chi2"] - reference
                refined.append(row)
                if count % 25 == 0:
                    print(
                        f"{convention}: refined {count}/"
                        f"{len(candidate_indices)}",
                        flush=True,
                    )
        winners = [row for row in refined if row["dchi2"] <= 0.0]
        output["conventions"][convention] = {
            "fraction_below_plus_265_grid": float(
                np.mean(delta < 265.0)
            ),
            "fraction_below_plus_15_grid": float(
                np.mean(delta < 15.0)
            ),
            "n_grid_winners": int(np.sum(delta <= 0.0)),
            "n_candidates_refined": len(candidate_indices),
            "n_winners": len(winners),
            "winners": winners,
            "refined_all": refined,
        }

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps(output, indent=2))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    subparsers = parser.add_subparsers(dest="mode", required=True)

    scan = subparsers.add_parser("scan")
    scan.add_argument("--pantheon-dir", type=Path, required=True)
    scan.add_argument("--seed-start", type=int, required=True)
    scan.add_argument("--seed-stop", type=int, required=True)
    scan.add_argument("--output", type=Path, required=True)

    combine = subparsers.add_parser("combine")
    combine.add_argument("--pantheon-dir", type=Path, required=True)
    combine.add_argument("--shards", type=Path, nargs="+", required=True)
    combine.add_argument("--output", type=Path, required=True)
    combine.add_argument("--workers", type=int, default=8)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.mode == "scan":
        scan_shard(args)
    else:
        combine_and_refine(args)


if __name__ == "__main__":
    main()
