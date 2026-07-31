"""
E2c: continuous per-seed refinement of the dense-grid best fits.

Takes the top seeds from e2_dense_search (both treatments) and refines
(Om_m0 h^2, alpha) continuously per seed with Nelder-Mead, mirroring the
freedom of Das et al.'s per-seed MCMC (their Appendix A works from 20 stored
alpha histories interpolated continuously, plus an exact scaling in Om_m0 h^2,
so their effective search is continuous in both parameters).

PRE-REGISTERED QUESTION
Does continuous refinement change the dense-grid verdict in either treatment?
The dense grid has 252 points; their effective resolution is comparable, so my
expectation, stated before running, is that refinement gains are of order a few
units of chi^2 and do not move the quantile table materially. If refinement
gains exceed ~20 on many seeds, the grid was too coarse and the E2 quantile
tables must be recomputed from refined values.

Outputs
  output/computations/inhomogeneous-cosmology/e2c_refine.json
"""

import json
import os
import sys

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e2_dense_search as e2  # noqa: E402

OUT = os.path.join(
    e2.REPO, "output/computations/inhomogeneous-cosmology/e2c_refine.json"
)
N_TOP = 150


def refine_seed(like, seed, om0, al0, treatment):
    """Nelder-Mead in (log om_m_h2, log alpha) from the grid best."""
    xi = e2.xi_matrix([seed], e2.N_STEPS - 1)

    def obj(p):
        om, al = np.exp(p)
        if not (0.005 <= om <= 1.2 and 5e-4 <= al <= 0.03):
            return 1e9
        a, H, crashed = e2.integrate_batch(xi, float(al), float(om))
        ca, cs = like.chi2(a, H, crashed)
        v = ca[0] if treatment == "anchored" else cs[0]
        return v if np.isfinite(v) else 1e9

    res = minimize(obj, np.log([om0, al0]), method="Nelder-Mead",
                   options={"xatol": 1e-4, "fatol": 1e-3, "maxfev": 220})
    om, al = np.exp(res.x)
    # h at the optimum, for characterisation
    a, H, crashed = e2.integrate_batch(xi, float(al), float(om))
    h = float(H[0, -1]) if not crashed[0] else float("nan")
    return float(res.fun), float(om), float(al), h


def main():
    like = e2.Likelihood()
    ref_a, arg_a, ref_s, arg_s = like.lcdm_references()
    print(f"references: ANCHORED {ref_a:.3f}, SHAPE {ref_s:.3f}", flush=True)

    d = json.load(open(e2.OUT_JSON))
    out = {"references": d["references"], "n_top": N_TOP}
    for t, ref in (("anchored", ref_a), ("shape", ref_s)):
        rows = []
        tops = d[t]["top50"] if N_TOP <= 50 else d[t]["top50"]
        # top50 from the JSON; the npy holds everyone if more are wanted
        arr = np.load(e2.OUT_NPY)
        seeds = arr[:, 0].astype(int)
        col = 1 if t == "anchored" else 5
        best, om, al = arr[:, col], arr[:, col + 1], arr[:, col + 2]
        fin = np.isfinite(best)
        order = np.argsort(best[fin])[:N_TOP]
        idx = np.where(fin)[0][order]
        for i in idx:
            v0 = best[i]
            v, omr, alr, h = refine_seed(like, int(seeds[i]), om[i], al[i], t)
            rows.append({"seed": int(seeds[i]), "grid": float(v0 - ref),
                         "refined": float(v - ref), "gain": float(v0 - v),
                         "om_m_h2": omr, "alpha": alr, "h": h})
            if len(rows) % 25 == 0:
                g = [r["gain"] for r in rows]
                print(f"  {t}: {len(rows)}/{N_TOP}, median gain {np.median(g):.2f}, "
                      f"best refined {min(r['refined'] for r in rows):+.2f}",
                      flush=True)
        rows.sort(key=lambda r: r["refined"])
        out[t] = {
            "lcdm_ref": ref,
            "best_refined_dchi2": rows[0]["refined"],
            "n_below_0_refined": sum(r["refined"] <= 0 for r in rows),
            "median_gain": float(np.median([r["gain"] for r in rows])),
            "max_gain": float(np.max([r["gain"] for r in rows])),
            "rows": rows,
        }
        print(f"{t}: best refined {rows[0]['refined']:+.3f}, "
              f"{out[t]['n_below_0_refined']} below 0 among top {N_TOP}, "
              f"median gain {out[t]['median_gain']:.2f}", flush=True)

    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=2)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
