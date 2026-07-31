"""
E5-official: the r_d stress test on the official verification stack,
versioned and serialized. This is the script that produces the paper's +83.

WHAT IT DOES
For each of the six supernova winners (official Pantheon+ convention, full
chronometer IMF+SPS covariance, DESI DR2 BAO), it:
  1. computes a per-winner envelope on r_d with the official sound-horizon
     machinery: drag redshift shifted by +/- 20 (via the calibration factor),
     Omega_b h^2 freed by +/- 0.002, and the Lambda-free early completion
     bounded by the winner's own measured fluctuation fraction in its
     earliest computed decade;
  2. re-optimizes (Omega_m^0 h^2, alpha, delta_rd) jointly, with delta_rd
     free inside the closed envelope, multi-start Nelder-Mead plus Powell;
  3. serializes everything to JSON.

PRE-REGISTERED CRITERION (inherited from E5, unchanged)
  ENVELOPE HOLDS if every winner's most-favorable penalty stays above +30
  against the official joint LCDM reference. The independent verification's
  own recomputation reported a minimum of +83.46; this script must agree to
  within a few units or the discrepancy must be explained.

The envelope terms are heuristic allowances, not recombination outputs:
this is a stress test, not a physical bound.

USAGE
  .venv/bin/python tools/inhomogeneous-cosmology/e5_official_refit.py \
    --pantheon-dir output/computations/holographic-de-desi/pantheon_plus_data \
    --output output/computations/inhomogeneous-cosmology/e5_official_refit.json
All other data paths default to the pinned files under raw/datasets/.
"""

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "tools", "inhomogeneous-cosmology-codex-verify"))

import verify  # noqa: E402
import verify_bao as vb  # noqa: E402


def winner_envelope(history, omega_m_h2):
    """Envelope in Mpc from the official sound-horizon machinery."""
    rd0, _, _, zd0 = vb.integrate_sound_horizon(history, omega_m_h2)

    # z_d +/- 20 via a temporary rescale of the calibration factor
    old = vb.Z_DRAG_CALIBRATION
    dr_zd = 0.0
    for dz in (+20.0, -20.0):
        vb.Z_DRAG_CALIBRATION = old * (zd0 + dz) / zd0
        rd, _, _, _ = vb.integrate_sound_horizon(history, omega_m_h2)
        dr_zd = max(dr_zd, abs(rd - rd0))
        vb.Z_DRAG_CALIBRATION = old

    # Omega_b h^2 +/- 0.002
    dr_ob = 0.0
    for db in (+0.002, -0.002):
        rd, _, _, _ = vb.integrate_sound_horizon(
            history, omega_m_h2, omega_b_h2=vb.OMEGA_B_H2 + db
        )
        dr_ob = max(dr_ob, abs(rd - rd0))

    # early completion bounded by the winner's own fluctuation fraction in
    # its earliest computed decade, applied to the early piece of r_d
    a = history.scale_factor
    h2 = history.hubble_over_100**2
    rho_l = np.abs(h2 - omega_m_h2 / a**3 - verify.OMEGA_R_H2 / a**4)
    m = (a >= a[0]) & (a <= a[0] * 10.0)
    frac = float(np.median((rho_l / h2)[m]))
    _, early_piece, _, _ = vb.integrate_sound_horizon(history, omega_m_h2)
    dr_early = 0.5 * frac * early_piece

    return rd0, zd0, dr_zd, dr_ob, dr_early, dr_zd + dr_ob + dr_early


def fit_winner_with_envelope(likelihood, chronometers, bao, seed, starts):
    """Joint refit over (log om, log alpha, delta_rd in [-B, B])."""

    def evaluate(params):
        lg_om, lg_al, drd_raw = params
        omega_m_h2, alpha = np.exp(lg_om), np.exp(lg_al)
        if not (0.005 <= omega_m_h2 <= 1.2 and 5e-4 <= alpha <= 0.03):
            return None
        history = verify.integrate_model1(seed, float(omega_m_h2), float(alpha))
        if history is None:
            return None
        rd0, zd0, dz, dob, dearly, budget = winner_envelope(history, omega_m_h2)
        drd = float(np.clip(drd_raw, -budget, budget))
        sn, m_b = likelihood.score_model_distance(
            likelihood.distance_modulus(history)
        )
        cc = chronometers.chi2(verify.history_hubble(history, chronometers.z))
        bao_chi2 = bao.chi2(history, rd0 + drd)
        return {"chi2": sn + cc + bao_chi2, "sn": sn, "cc": cc,
                "bao": bao_chi2, "rd": rd0, "rd_used": rd0 + drd,
                "budget": budget, "dr_zd": dz, "dr_ob": dob,
                "dr_early": dearly, "z_drag": zd0,
                "omega_m_h2": float(omega_m_h2), "alpha": float(alpha),
                "h": history.h, "delta_rd": drd}

    def objective(params):
        r = evaluate(params)
        return 1e100 if r is None else r["chi2"]

    candidates = []
    for om0, al0 in starts:
        for drd0 in (0.0, 3.0, -3.0):
            x0 = np.array([np.log(om0), np.log(al0), drd0])
            for method, opts in (
                ("Nelder-Mead", {"xatol": 2e-5, "fatol": 2e-3, "maxiter": 600}),
                ("Powell", {"xtol": 2e-5, "ftol": 2e-5, "maxiter": 400}),
            ):
                candidates.append(minimize(objective, x0, method=method,
                                           options=opts))
    best = min(candidates, key=lambda r: r.fun)
    out = evaluate(best.x)
    out["seed"] = seed
    out["n_function_evaluations"] = int(sum(c.nfev for c in candidates))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pantheon-dir", type=Path, required=True)
    ap.add_argument("--chronometers-data", type=Path,
                    default=Path(REPO) / "raw/datasets/moresco-HzTable_MM_BC03.dat")
    ap.add_argument("--chronometers-systematics", type=Path,
                    default=Path(REPO) / "raw/datasets/moresco-data_MM20.dat")
    ap.add_argument("--bao-artifact", type=Path,
                    default=Path(REPO) / "raw/datasets/desi-dr2-bao-gaussian.md")
    ap.add_argument("--official-artifact", type=Path,
                    default=Path(REPO) / "output/computations/"
                    "inhomogeneous-cosmology-codex-verify/"
                    "bao_official_full_cc_verification.json")
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--seeds", type=str, default=None,
                    help="comma-separated subset of winner seeds (for tests)")
    args = ap.parse_args()

    likelihood = vb.PantheonJointLikelihood.from_release(
        args.pantheon_dir, "official"
    )
    chronometers = verify.Chronometers.from_upstream_repository(
        args.chronometers_data, args.chronometers_systematics
    )
    # BAO mean/cov from the provenance-tracked markdown
    txt = args.bao_artifact.read_text()
    mean_block = txt.split("## mean\n")[1].split("\n## covariance")[0]
    import tempfile
    td = tempfile.mkdtemp()
    mp, cp = Path(td) / "mean.txt", Path(td) / "cov.txt"
    mp.write_text(mean_block)
    cp.write_text(txt.split("## covariance (13x13, row per line)\n")[1])
    bao = vb.BAOLikelihood.from_official_files(mp, cp)

    official = json.loads(args.official_artifact.read_text())
    ref = official["lcdm_joint"]["chi2"]
    print(f"official joint LCDM reference: {ref:.4f}", flush=True)

    subset = ({int(x) for x in args.seeds.split(",")} if args.seeds else None)
    rows = []
    for w in official["joint_refits"]:
        seed = int(w["seed"])
        if subset is not None and seed not in subset:
            continue
        starts = [(w["omega_m_h2"], w["alpha"]), (0.21, 0.0085)]
        r = fit_winner_with_envelope(likelihood, chronometers, bao, seed, starts)
        r["joint_dchi2_nominal"] = float(w["chi2"] - ref)
        r["joint_dchi2_envelope"] = float(r["chi2"] - ref)
        rows.append(r)
        print(f"  seed {seed}: nominal {r['joint_dchi2_nominal']:+.2f} -> "
              f"envelope-refit {r['joint_dchi2_envelope']:+.2f} "
              f"(budget {r['budget']:.2f} Mpc, delta_rd used "
              f"{r['delta_rd']:+.2f})", flush=True)

    min_pen = min(r["joint_dchi2_envelope"] for r in rows)
    verdict = "ENVELOPE HOLDS" if min_pen > 30 else "ENVELOPE FAILS"
    print(f"\nminimum envelope-refit penalty: {min_pen:+.2f}  ->  {verdict}")
    out = {"reference": ref, "threshold": 30,
           "min_envelope_penalty": float(min_pen), "verdict": verdict,
           "verification_reported_minimum": 83.46,
           "rows": rows}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=2))
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
