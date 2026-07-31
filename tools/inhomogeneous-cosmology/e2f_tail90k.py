"""
E2f: the tail at the authors' own scale. 90,000 seeds, anchored treatment.

E2b established at 20,000 seeds that the anchored (Cepheid-substituted)
treatment reproduces the published distribution quantiles, and E2c's continuous
refinement produced 1 winner against 3.6 expected. This run measures the winner
RATE at the authors' own seed count, which is the last quantitative piece of
the adjudication.

PRE-REGISTERED CRITERIA, written before the run
  Das et al. report 16 winners (chi^2 better than LCDM) in 90,000 seeds. The
  Poisson 95 per cent interval around 16 is roughly [9, 26]. After the dense
  grid PLUS continuous refinement of every seed that lands within +25 of the
  reference:
    REPRODUCED   n_winners in [9, 26]
    PARTIAL      n_winners in [1, 8] or [27, 48]; rate differs but the
                 phenomenon (rare stochastic winners under an H0-anchored
                 likelihood) is confirmed. A deficit is expected to be the
                 likelier direction because a grid-plus-local-refinement
                 search is strictly weaker than a per-seed MCMC.
    NOT          n_winners = 0, which would reopen the structural question.
  Winners' parameters are predicted (from E2b's near-winners and their Fig 1b)
  to satisfy h in [0.65, 0.80], Om_m in [0.3, 0.9], alpha in [0.005, 0.013].

COST CONTROL, decided before running
  chi^2 is evaluated only for seeds with derived h in [0.55, 0.95] at each grid
  point. Every anchored near-winner in E2b sat at h in [0.69, 0.75], and the
  Cepheid anchor makes h far outside the SH0ES range hopeless by construction:
  at h = 0.55 the 77 calibrator residuals alone contribute hundreds to chi^2.
  This is a computational filter, not a physical claim; its edge is far from
  the winner population.

Outputs
  output/computations/inhomogeneous-cosmology/e2f_tail90k.json
"""

import json
import os
import sys
import time

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e2_dense_search as e2  # noqa: E402

OUT = os.path.join(
    e2.REPO, "output/computations/inhomogeneous-cosmology/e2f_tail90k.json"
)
N_SEEDS = 90000
H_BAND = (0.55, 0.95)
REFINE_BAND = 25.0
CHUNK = 30000          # seeds per integration chunk, for memory


def main():
    like = e2.Likelihood()
    ref_a, arg_a, _, _ = like.lcdm_references()
    print(f"reference ANCHORED {ref_a:.3f} at Om={arg_a[0]:.3f} h={arg_a[1]:.3f}",
          flush=True)

    best = np.full(N_SEEDS, np.inf)
    bom = np.zeros(N_SEEDS)
    bal = np.zeros(N_SEEDS)
    bh = np.zeros(N_SEEDS)

    npts = len(e2.OM_GRID) * len(e2.ALPHA_GRID)
    t0 = time.time()
    k = 0
    for om in e2.OM_GRID:
        for al in e2.ALPHA_GRID:
            k += 1
            for lo in range(0, N_SEEDS, CHUNK):
                hi = min(lo + CHUNK, N_SEEDS)
                xi = e2.xi_matrix(np.arange(lo, hi), e2.N_STEPS - 1)
                a, H, crashed = e2.integrate_batch(xi, float(al), float(om))
                h_now = H[:, -1]
                sel = (~crashed) & (h_now > H_BAND[0]) & (h_now < H_BAND[1])
                if not sel.any():
                    continue
                ca, _ = like.chi2(a, H[sel], np.zeros(int(sel.sum()), dtype=bool))
                idx = np.arange(lo, hi)[sel]
                imp = ca < best[idx]
                best[idx] = np.where(imp, ca, best[idx])
                bom[idx] = np.where(imp, om, bom[idx])
                bal[idx] = np.where(imp, al, bal[idx])
                bh[idx] = np.where(imp, h_now[sel], bh[idx])
            if k % 10 == 0 or k == npts:
                fin = np.isfinite(best)
                if not fin.any():
                    print(f"  {k:3d}/{npts} pts {time.time()-t0:6.0f}s | in-band 0",
                          flush=True)
                    continue
                d = best[fin] - ref_a
                print(f"  {k:3d}/{npts} pts {time.time()-t0:6.0f}s | in-band "
                      f"{fin.sum():6d} | best {d.min():+7.2f} | n<+15 "
                      f"{int((d < 15).sum()):3d} | n<=0 {int((d <= 0).sum()):2d} "
                      f"| n<+25 {int((d < REFINE_BAND).sum()):3d}", flush=True)

    fin = np.isfinite(best)
    d = best - ref_a
    cand = np.where(fin & (d < REFINE_BAND))[0]
    print(f"\nrefining {len(cand)} candidates within +{REFINE_BAND}", flush=True)

    winners, refined = [], []
    for j, sd in enumerate(sorted(cand, key=lambda i: best[i])):
        xi = e2.xi_matrix([int(sd)], e2.N_STEPS - 1)

        def obj(p):
            omv, alv = np.exp(p)
            if not (0.005 <= omv <= 1.2 and 5e-4 <= alv <= 0.03):
                return 1e9
            a, H, crashed = e2.integrate_batch(xi, float(alv), float(omv))
            ca, _ = like.chi2(a, H, crashed)
            return ca[0] if np.isfinite(ca[0]) else 1e9

        res = minimize(obj, np.log([bom[sd], bal[sd]]), method="Nelder-Mead",
                       options={"xatol": 1e-4, "fatol": 1e-3, "maxfev": 220})
        omv, alv = np.exp(res.x)
        a, H, crashed = e2.integrate_batch(xi, float(alv), float(omv))
        h = float(H[0, -1]) if not crashed[0] else float("nan")
        row = {"seed": int(sd), "grid_dchi2": float(best[sd] - ref_a),
               "refined_dchi2": float(res.fun - ref_a),
               "om_m_h2": float(omv), "alpha": float(alv), "h": h}
        refined.append(row)
        if row["refined_dchi2"] <= 0:
            winners.append(row)
            print(f"  WINNER seed {sd}: {row['refined_dchi2']:+.3f} "
                  f"(h={h:.3f}, Om={omv/h**2:.3f}, alpha={alv:.4f})", flush=True)
        if (j + 1) % 25 == 0:
            print(f"  {j+1}/{len(cand)} refined, {len(winners)} winners", flush=True)

    n_w = len(winners)
    verdict = ("REPRODUCED" if 9 <= n_w <= 26 else
               "PARTIAL" if (1 <= n_w <= 8 or 27 <= n_w <= 48) else
               "NOT")
    out = {"n_seeds": N_SEEDS, "reference": ref_a, "h_band": H_BAND,
           "n_in_band_ever": int(fin.sum()),
           "n_candidates_refined": len(cand),
           "n_winners": n_w, "published_winners": 16,
           "verdict_preregistered": verdict,
           "winners": winners, "refined_all": refined}
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=2)
    print(f"\n{n_w} winners in {N_SEEDS} seeds (published: 16)  ->  {verdict}")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
