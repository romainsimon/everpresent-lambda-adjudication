"""
E5: stress test of the r_d prescription. Can plausible variations rescue any
supernova winner? An envelope per winner, then a most-favorable-case test.

STATUS NOTE, 2026-07-29. This module is the LEGACY-CONVENTION consistency
check. The authoritative numbers are from the official-stack recomputation by
the independent verification (continuous minimization over delta r_d within
the envelope, with full re-optimization of (Omega_m h^2, alpha)): minimum
most-favorable penalty +83.46, so the pre-registered +30 threshold holds with
a factor 2.8. The first version of this module tested only the interval
ENDPOINTS r_d +/- B, which is a bug: the minimum over the closed interval can
never exceed the nominal value, and the "best cases worse than nominal"
pattern the first report described was an artifact of that bug. The envelope
terms (z_d +/- 20, the early completion proxy) are heuristic allowances, not
outputs of a recombination calculation, hence "stress test", not "bound".

CONTEXT
The E4/official joint table excludes all six SN winners with penalties +128 to
+1974, but the referee synthesis (major issue 1) correctly notes the sound
horizon uses a calibrated Eisenstein-Hu drag epoch, fixed Omega_b h^2, and a
Lambda-free completion below a = 1e-4, not a Boltzmann treatment of
recombination in a fluctuating-Lambda cosmology. This module asks whether that
matters, by bounding each simplification and then granting every winner its
ENTIRE budget in the most favorable direction.

ERROR BUDGET TERMS, each computed per winner from its own history
  B1  drag redshift: recompute r_d with z_d shifted by +/- 20, which generously
      covers (i) the residual shape error of the calibrated EH98 formula over
      the winners' omega_m range and (ii) the shift of the drag epoch induced
      by the realization's own H perturbation at z ~ 1060 (measured in B4).
  B2  baryon density: Omega_b h^2 freed by +/- 0.002, roughly 4 times the BBN
      and Planck uncertainty, affecting both the sound speed and z_d.
  B3  early completion: below a = 1e-4 the pipeline uses a Lambda-free
      radiation history. Bound: the early-piece contribution to r_d (about
      27 Mpc) times half the winner's own |rho_L / rho_tot| measured over its
      earliest computed decade (a in [1e-4, 1e-3]), taken as an upper proxy
      for the pre-start fluctuation fraction, since the model's envelope decays
      toward earlier times relative to radiation in this implementation's
      units and the paper's own simulations start at z = 1e5 with the same
      assumption.
  B4  local drag-epoch expansion: the realization's |delta H / H| at
      z in [900, 1300] relative to a Lambda-free history with the same
      omega_m, reported for transparency; its z_d effect is inside B1.

PRE-REGISTERED CRITERION, written before running
  For each winner, the entire budget |dr(B1)| + |dr(B2)| + |dr(B3)| is
  applied in WHICHEVER direction lowers that winner's penalty (tested both
  ways), which is physically over-generous since the terms are not aligned
  and cannot all point the helpful way. Recompute
  the official-convention joint chi^2 with r_d_best at the winner's joint
  optimum parameters (no refit; the SN and CC terms are unchanged by r_d).
    BOUND HOLDS   every winner's most-favorable penalty stays above +30
                  (about 5 sigma-equivalent for one degree of freedom).
    BOUND FAILS   any winner drops below +30; then point 1 genuinely requires
                  a Boltzmann-level treatment and the paper must say so.
  My expectation, stated in advance: the bound holds easily, because the
  deficits are 22 to 53 Mpc while the budget should total a few Mpc.

WHAT THIS DOES NOT BOUND, stated plainly
  Perturbation-level effects on the BAO peak location (the ruler is treated as
  the background sound horizon), and any exotic recombination history. These
  remain assumptions of the paper, stated as such; this module reduces the
  conditionality to exactly those two items.

Outputs
  output/computations/inhomogeneous-cosmology/e5_rd_bound.json
"""

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e2_dense_search as e2  # noqa: E402
import e4_bao_verdict as e4  # noqa: E402

OUT = os.path.join(
    e2.REPO, "output/computations/inhomogeneous-cosmology/e5_rd_bound.json"
)


def rd_variants(a, H, om_h2):
    """r_d under the budget variations. Returns dict of shifts in Mpc."""
    rd0, zd0 = e4.sound_horizon(a, H, om_h2)

    # B1: z_d +/- 20 via temporary recalibration of the drag formula
    old = e4._ZD_CAL
    shifts = {}
    for dz, tag in ((+20, "zd_plus"), (-20, "zd_minus")):
        e4._ZD_CAL = old * (zd0 + dz) / zd0
        rd, _ = e4.sound_horizon(a, H, om_h2)
        shifts[tag] = rd - rd0
        e4._ZD_CAL = old

    # B2: Omega_b h^2 +/- 0.002 (affects c_s and z_d)
    old_ob = e4.OMB_H2
    for db, tag in ((+0.002, "ob_plus"), (-0.002, "ob_minus")):
        e4.OMB_H2 = old_ob + db
        rd, _ = e4.sound_horizon(a, H, om_h2)
        shifts[tag] = rd - rd0
        e4.OMB_H2 = old_ob

    return rd0, zd0, shifts


def main():
    like = e2.Likelihood()
    bao = e4.BAOLike()

    d = json.load(open(os.path.join(
        e2.REPO,
        "output/computations/inhomogeneous-cosmology/e4_bao_verdict.json")))
    ref = d["reference"]["chi2"]
    rows = []
    for w in sorted(d["results"], key=lambda r: r["joint_dchi2"]):
        xi = e2.xi_matrix([w["seed"]], e2.N_STEPS - 1)
        a, H, crashed = e2.integrate_batch(xi, w["alpha"], w["om_m_h2"])
        z = 1.0 / a - 1.0
        rd0, zd0, sh = rd_variants(a, H[0], w["om_m_h2"])

        # B3: early-completion bound from the winner's own earliest decade
        m_early = (a >= 1e-4) & (a <= 1e-3)
        rho_l = np.abs(H[0] ** 2 - w["om_m_h2"] / a ** 3
                       - e2.OM_R0_H2 / a ** 4)
        frac = np.median((rho_l / H[0] ** 2)[m_early])
        b3 = 27.0 * 0.5 * frac

        # B4: local dH/H at the drag epoch vs Lambda-free
        m_d = (z > 900) & (z < 1300)
        H_free = np.sqrt(w["om_m_h2"] / a ** 3 + e2.OM_R0_H2 / a ** 4)
        b4 = float(np.max(np.abs((H[0] - H_free) / H_free)[m_d]))

        budget = (max(abs(sh["zd_plus"]), abs(sh["zd_minus"]))
                  + max(abs(sh["ob_plus"]), abs(sh["ob_minus"])) + b3)

        # penalties at the joint optimum, r_d minimized CONTINUOUSLY over
        # the closed interval [rd0 - budget, rd0 + budget]; by construction
        # the result is <= the nominal penalty
        from scipy.optimize import minimize_scalar
        res = minimize_scalar(lambda r: bao.chi2(a, H[0], r),
                              bounds=(rd0 - budget, rd0 + budget),
                              method="bounded")
        bao0 = bao.chi2(a, H[0], rd0)
        joint_shift = min(float(res.fun), bao0) - bao0
        rd_best = float(res.x)
        row = {"seed": w["seed"], "rd": rd0, "zd": zd0,
               "dr_zd": max(abs(sh["zd_plus"]), abs(sh["zd_minus"])),
               "dr_ob": max(abs(sh["ob_plus"]), abs(sh["ob_minus"])),
               "dr_early": b3, "dHoverH_drag": b4,
               "budget_mpc": budget, "rd_best": rd_best,
               "joint_dchi2": w["joint_dchi2"],
               "joint_dchi2_best_case": w["joint_dchi2"] + joint_shift}
        rows.append(row)
        print(f"seed {w['seed']}: r_d {rd0:.1f} -> budget +{budget:.2f} Mpc "
              f"(zd {row['dr_zd']:.2f}, ob {row['dr_ob']:.2f}, "
              f"early {b3:.2f}; dH/H@drag {b4:.3f}) | joint "
              f"{w['joint_dchi2']:+.1f} -> best case "
              f"{row['joint_dchi2_best_case']:+.1f}", flush=True)

    min_pen = min(r["joint_dchi2_best_case"] for r in rows)
    verdict = "ENVELOPE HOLDS" if min_pen > 30 else "ENVELOPE FAILS"
    print(f"\nminimum most-favorable penalty: {min_pen:+.1f}  ->  {verdict}")
    out = {"reference": ref, "criterion_threshold": 30,
           "min_best_case_penalty": min_pen, "verdict": verdict,
           "rows": rows}
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=2)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
