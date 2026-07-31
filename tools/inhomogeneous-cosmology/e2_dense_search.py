"""
E2: dense per-seed optimization of Everpresent Lambda Model 1, vectorized.

WHY THIS EXISTS
The E1c 20,000-seed run found zero seeds beating flat LCDM and a best that sat
198 above it, where Das et al. report winners within 4. E1c called the gap
structural. Re-reading paper II section 4.1 overturns the framing on two points:

  1. Their per-seed MCMC optimizes (Om_m0 h^2, alpha, M_B) CONTINUOUSLY. My grid
     had 9 points, and a 15-seed rescan used 286. If the per-seed chi^2 landscape
     is sharp in alpha (each realization's noise amplitude scales with alpha, so
     tuning alpha can nearly cancel the low-z wander of a particular seed), a
     coarse grid understates every seed's best fit by a large margin.
  2. Their Figure 1a is a DISTRIBUTION-level target, far stronger than the
     16/90,000 tail: 18.6 per cent of seeds reach best-fit chi^2 < 1750
     (LCDM + 265), 0.3 per cent reach < 1500 (LCDM + 15), 0.018 per cent reach
     LCDM itself. Quantiles this size are testable with thousands of seeds, no
     tail luck required. Their Fig 1b also shows best-fit H0 in [65, 82.5] with
     typical chi^2 1500 to 1700, and their Bayesian model average is
     H0 = 73.27 +/- 1.27, Om_m0 = 0.58 +/- 0.19.

WHAT THE VALIDATION GATE FOUND BEFORE PRODUCTION, 2026-07-28
Comparing this module's chi^2 against the e1c scalar path seed by seed found
differences of 3000 to 4000. The cause is a bug in E1C, not here: e1c scored
seeds with the model distance modulus at the 77 calibrator redshifts (no Cepheid
substitution) while its LCDM reference DID substitute. With model mu everywhere
and a free offset, h cancels exactly, so e1c's seed side was a shape-only
likelihood scored against a Cepheid-anchored reference. Like-for-like without
substitution LCDM is about 1683, and the best 20k seed was 1660: the best seed
BEAT the honest shape-only reference by 23. E1c sections 8 and 9 are therefore
retracted as unsafe, and this module carries BOTH treatments side by side, each
against its own like-for-like reference computed through this same pipeline:
  ANCHORED  Cepheid distances substituted for calibrators; h is physical.
  SHAPE     model mu everywhere, offset free; h cancels; tests shape only.

PRE-REGISTERED CRITERIA, written before the production sweep was first run
  Targets, from their Fig 1a, expressed as Delta chi^2 against LCDM in the SAME
  likelihood (mine: 1452.65 with calibrators Cepheid-substituted and H0 free):
    T1  fraction of seeds with best Delta chi^2 < +265   target 0.186
    T2  fraction of seeds with best Delta chi^2 < +15    target 0.003
    T3  fraction of seeds with best Delta chi^2 <= 0     target 0.00018
  RESOLVED-AS-RESOLUTION  if T1 and T2 come out within a factor of ~3 of the
      targets after dense-grid plus continuous refinement. Then E1c's
      "structural gap" verdict is RETRACTED in favour of optimizer resolution,
      and the reproduction is declared successful at the distribution level.
  NOT-RESOLUTION  if after dense grid AND continuous refinement of the best
      seeds the minimum Delta chi^2 across >= 10,000 seeds remains above +100.
      Then optimizer resolution is eliminated and the data-treatment arm (E2d)
      carries the burden.
  AMBIGUOUS  anything between; report both quantile tables and do not pick.

  The three targets apply PER TREATMENT. Whichever treatment matches the
  authors' Figure 1a quantiles is the treatment they effectively ran, and that
  identification is itself a result.

  My honest priors, stated in advance, per treatment:
    SHAPE     winners expected. e1b found +9.2 with 300 seeds and a fixed grid;
              the 20k coarse-grid best already beat the shape reference by 23.
    ANCHORED  unknown, and this is the scientifically loaded arm: if no seed
              beats the anchored reference while the shape arm reproduces their
              quantiles, then the published selection claim rests on the H0
              freedom left by their M_B treatment, and Everpresent Lambda
              Model 1 has no seeds compatible with both the SN shape and the
              Cepheid-calibrated H0.

WHAT IS COMPARED
Same likelihood family as e1c_pantheon_fit_corrected: Pantheon+SH0ES, 1657 SNe
(calibrators or z > 0.01), Cepheid distances substituted for the 77 calibrators,
full STAT+SYS covariance, M_B profiled analytically per seed and grid point.
The 2 to 3 per cent ambiguity against their absolute 1485.3 is documented in
E1c section 8b and does not affect within-likelihood Delta chi^2.

VECTORIZATION
All seeds evolve simultaneously as numpy arrays on a shared ln-a grid; the
update rule is the same as e1c's scalar integrator, verified against it seed by
seed before production. RNG: seed s uses default_rng(s).standard_normal(n-1),
which is draw-for-draw the sequence the scalar loop consumes.

Outputs
  output/computations/inhomogeneous-cosmology/e2_dense_search.json
  output/computations/inhomogeneous-cosmology/e2_dense_best_per_seed.npy
"""

import json
import os
import sys
import time

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import e1_everpresent_model1 as e1  # noqa: E402
import e1c_pantheon_fit_corrected as e1c  # noqa: E402

C_KM_S = 299792.458
OM_R0_H2 = 4.15e-5
OUT_JSON = os.path.join(
    REPO, "output/computations/inhomogeneous-cosmology/e2_dense_search.json"
)
OUT_NPY = os.path.join(
    REPO, "output/computations/inhomogeneous-cosmology/e2_dense_best_per_seed.npy"
)

# Grid spanning the authors' full prior. Geometric in Om_m h^2 because h scales
# as its square root; linear in alpha across their prior, denser where their
# winners' alpha histogram lives (0.005 to 0.015).
OM_GRID = np.round(np.geomspace(0.02, 0.90, 14), 4)
ALPHA_GRID = np.round(
    np.concatenate([np.linspace(0.001, 0.004, 3),
                    np.linspace(0.005, 0.015, 11),
                    np.linspace(0.017, 0.025, 4)]), 4)
N_SEEDS = 20000
N_STEPS = 2000
A_INIT = 1e-4


def xi_matrix(seeds, n_draws):
    """Per-seed standard-normal sequences, draw-for-draw what the scalar uses."""
    out = np.empty((len(seeds), n_draws))
    for i, s in enumerate(seeds):
        out[i] = np.random.default_rng(int(s)).standard_normal(n_draws)
    return out


def integrate_batch(xi, alpha, om_m_h2, n_steps=N_STEPS, a_init=A_INIT):
    """Evolve all seeds at once. Returns H (S x N) and a sticky crash mask.

    Identical update rule to e1c_pantheon_fit_corrected.realization, with every
    scalar replaced by an S-vector. Crashed seeds are frozen and masked.
    """
    S = xi.shape[0]
    lna = np.linspace(np.log(a_init), 0.0, n_steps)
    a = np.exp(lna)
    dlna = lna[1] - lna[0]

    v0, eta0, i_init = e1.radiation_initial_volume(a_init, om_m_h2, OM_R0_H2)

    H = np.zeros((S, n_steps))
    eta = np.full(S, eta0)
    lam = np.zeros(S)
    s_acc = np.zeros(S)
    integ = np.tile(np.asarray(i_init, dtype=float)[:, None], (1, S))  # 4 x S
    v_prev = np.full(S, v0)
    crashed = np.zeros(S, dtype=bool)

    H[:, 0] = np.sqrt(om_m_h2 / a[0] ** 3 + OM_R0_H2 / a[0] ** 4)
    coef = 8.0 * np.pi * alpha

    for n in range(1, n_steps):
        h_prev = H[:, n - 1]
        dt = dlna / np.where(crashed, 1.0, h_prev)
        eta_new = eta + dt / a[n - 1]
        for k in range(4):
            integ[k] += 0.5 * (
                a[n - 1] ** 3 * eta ** k + a[n] ** 3 * eta_new ** k
            ) * dt
        eta = eta_new
        v = e1.lightcone_volume(eta, integ[0], integ[1], integ[2], integ[3])
        dv = np.maximum(v - v_prev, 0.0)
        s_acc += coef * np.sqrt(dv) * xi[:, n - 1]
        lam = np.where(v > 0, s_acc / np.maximum(v, 1e-300), 0.0)
        v_prev = v

        h2 = om_m_h2 / a[n] ** 3 + OM_R0_H2 / a[n] ** 4 + lam / 3.0
        newly = (h2 <= 0) & ~crashed
        crashed |= newly
        H[:, n] = np.where(crashed, H[:, n - 1], np.sqrt(np.maximum(h2, 1e-300)))

    return a, H, crashed


class Likelihood:
    """Pantheon+SH0ES chi^2 for a batch of H(a) histories, M_B profiled."""

    def __init__(self, n_steps=N_STEPS, a_init=A_INIT):
        z, mb, cal, cep, cinv = e1c.load_pantheon()
        self.z, self.mb, self.cal, self.cep, self.cinv = z, mb, cal, cep, cinv
        self.cd = cinv @ np.ones_like(mb)
        self.cd_sum = float(np.ones_like(mb) @ self.cd)

        lna = np.linspace(np.log(a_init), 0.0, n_steps)
        a = np.exp(lna)
        self.a = a
        zg = 1.0 / a - 1.0                      # descending in index
        self.zg_asc = zg[::-1]
        idx = np.searchsorted(self.zg_asc, z, side="left")
        idx = np.clip(idx, 1, len(zg) - 1)
        lo, hi = self.zg_asc[idx - 1], self.zg_asc[idx]
        self.w = (z - lo) / np.maximum(hi - lo, 1e-300)
        self.idx = idx
        self.ncal = ~self.cal

    def chi2(self, a, H, crashed):
        """Both treatments per seed: (anchored, shape). inf for crashed seeds."""
        integrand = 1.0 / (a[None, :] ** 2 * H)
        # cumulative trapezoid along the a axis
        seg = 0.5 * (integrand[:, 1:] + integrand[:, :-1]) * np.diff(a)[None, :]
        cum = np.concatenate([np.zeros((H.shape[0], 1)), np.cumsum(seg, axis=1)], axis=1)
        dc = (C_KM_S / 100.0) * (cum[:, -1:] - cum)      # Mpc from today, index as a
        dc_asc = dc[:, ::-1]                              # index as zg_asc
        dl_obs = (1.0 + self.z)[None, :] * (
            dc_asc[:, self.idx - 1] * (1.0 - self.w)[None, :]
            + dc_asc[:, self.idx] * self.w[None, :]
        )
        with np.errstate(divide="ignore", invalid="ignore"):
            mu = 5.0 * np.log10(np.maximum(dl_obs, 1e-8)) + 25.0

        def _chi2(mu_used):
            r = self.mb[None, :] - mu_used
            m_b = (r @ self.cd) / self.cd_sum
            q = r - m_b[:, None]
            c = np.einsum("si,si->s", q @ self.cinv, q)
            c = np.where(crashed, np.inf, c)
            return np.where(np.isfinite(c), c, np.inf)

        chi2_shape = _chi2(mu)
        mu_anch = mu.copy()
        mu_anch[:, self.cal] = self.cep[self.cal][None, :]
        chi2_anch = _chi2(mu_anch)
        return chi2_anch, chi2_shape

    def lcdm_references(self):
        """Like-for-like LCDM minima through this same pipeline.

        ANCHORED scans (Om, h); SHAPE scans Om only (h cancels, fixed 0.7).
        """
        best_a, arg_a = np.inf, None
        best_s, arg_s = np.inf, None
        no_crash = np.zeros(1, dtype=bool)
        for om_frac in np.linspace(0.20, 0.50, 61):
            for h in np.linspace(0.60, 0.85, 51):
                om_h2 = om_frac * h * h
                ol_h2 = (1.0 - om_frac) * h * h
                Hg = np.sqrt(om_h2 / self.a**3 + OM_R0_H2 / self.a**4 + ol_h2)
                ca, cs = self.chi2(self.a, Hg[None, :], no_crash)
                if ca[0] < best_a:
                    best_a, arg_a = float(ca[0]), (om_frac, h)
                if cs[0] < best_s:
                    best_s, arg_s = float(cs[0]), (om_frac, h)
        return best_a, arg_a, best_s, arg_s


def validate(like):
    """Gate 1: match the scalar integrator. Gate 2: the Figure 2 anchors."""
    print("== validation ==")
    seeds = np.arange(5)
    xi = xi_matrix(seeds, N_STEPS - 1)
    ok = True
    for om, al in ((0.14, 0.010), (0.12, 0.008), (0.16, 0.012)):
        a, Hb, crash = integrate_batch(xi, al, om)
        ca, cs = like.chi2(a, Hb, crash)
        for i, s in enumerate(seeds):
            r = e1c.realization(int(s), al, om, n_steps=N_STEPS)
            if r is None:
                if not crash[i]:
                    print(f"  MISMATCH seed {s}: scalar crashed, batch did not")
                    ok = False
                continue
            if crash[i]:
                print(f"  MISMATCH seed {s}: batch crashed, scalar did not")
                ok = False
                continue
            rel = np.max(np.abs(r[1] - Hb[i]) / np.abs(r[1]))
            # corrected scalar reference: Cepheid substitution applied
            mu_sc = e1c.mu_model(*r, like.z)
            mu_sc[like.cal] = like.cep[like.cal]
            v_sc, _ = e1c.chi2_profiled(like.mb, mu_sc, like.cinv)
            dchi = abs(v_sc - ca[i])
            # tolerance 2.0 on chi2: e1c's mu_model interpolates D_L on the
            # z grid while this pipeline interpolates D_C then applies (1+z);
            # both are self-consistent linear schemes and differ by O(dz^2),
            # about 1 in chi2 on a 2000-point grid. All production comparisons
            # happen within THIS pipeline, references included.
            if rel > 1e-9 or dchi > 2.0:
                print(f"  MISMATCH seed {s} (om={om}, al={al}): "
                      f"rel|dH| = {rel:.2e}, |dchi2| = {dchi:.2e}")
                ok = False
    print(f"  scalar match (corrected reference): {'PASS' if ok else 'FAIL'}")

    xi2 = xi_matrix(np.arange(2000), N_STEPS - 1)
    print(f"  {'alpha':>7} {'surv publie':>12} {'surv ici':>9} {'H0 moy':>7}")
    anchors = ((0.005, 0.999), (0.010, 0.3228), (0.012, 0.0535))
    for al, pub in anchors:
        a, Hb, crash = integrate_batch(xi2, al, 0.14)
        h0 = Hb[~crash, -1] * 100.0
        print(f"  {al:7.3f} {pub:12.1%} {(~crash).mean():9.1%} {h0.mean():7.1f}")
    return ok


def production(like, refs, n_seeds=N_SEEDS):
    """Dense sweep. Tracks the best chi^2 per seed for BOTH treatments."""
    ref_a, ref_s = refs
    seeds = np.arange(n_seeds)
    xi = xi_matrix(seeds, N_STEPS - 1)
    out = {}
    for t in ("anchored", "shape"):
        out[t] = {"best": np.full(n_seeds, np.inf), "om": np.zeros(n_seeds),
                  "al": np.zeros(n_seeds), "h": np.zeros(n_seeds)}

    npts = len(OM_GRID) * len(ALPHA_GRID)
    t0 = time.time()
    k = 0
    for om in OM_GRID:
        for al in ALPHA_GRID:
            k += 1
            a, H, crashed = integrate_batch(xi, float(al), float(om))
            ca, cs = like.chi2(a, H, crashed)
            for t, c in (("anchored", ca), ("shape", cs)):
                o = out[t]
                imp = c < o["best"]
                o["best"] = np.where(imp, c, o["best"])
                o["om"] = np.where(imp, om, o["om"])
                o["al"] = np.where(imp, al, o["al"])
                o["h"] = np.where(imp, H[:, -1], o["h"])
            if k % 20 == 0 or k == npts:
                el = time.time() - t0
                ba, bs = out["anchored"]["best"], out["shape"]["best"]
                fa, fs = np.isfinite(ba), np.isfinite(bs)
                print(f"  {k:3d}/{npts} pts {el:5.0f}s | ANCH best "
                      f"{ba[fa].min()-ref_a:+.2f} n<+15 {int((ba[fa]-ref_a<15).sum())} "
                      f"n<=0 {int((ba[fa]-ref_a<=0).sum())} | SHAPE best "
                      f"{bs[fs].min()-ref_s:+.2f} n<+15 {int((bs[fs]-ref_s<15).sum())} "
                      f"n<=0 {int((bs[fs]-ref_s<=0).sum())}",
                      flush=True)
    return seeds, out


def main():
    like = Likelihood()
    if not validate(like):
        print("validation FAILED, refusing to run production")
        sys.exit(1)
    ref_a, arg_a, ref_s, arg_s = like.lcdm_references()
    print(f"\nreferences: ANCHORED {ref_a:.3f} at Om={arg_a[0]:.3f} h={arg_a[1]:.3f}; "
          f"SHAPE {ref_s:.3f} at Om={arg_s[0]:.3f}", flush=True)
    print("\n== production sweep ==", flush=True)
    seeds, out = production(like, (ref_a, ref_s))

    quant = {"n_seeds": int(len(seeds)),
             "targets": {"p265": 0.186, "p15": 0.003, "p0": 0.00018},
             "references": {"anchored": {"chi2": ref_a, "om": arg_a[0], "h": arg_a[1]},
                            "shape": {"chi2": ref_s, "om": arg_s[0]}},
             "om_grid": OM_GRID.tolist(), "alpha_grid": ALPHA_GRID.tolist()}
    cols = [seeds]
    for t, ref in (("anchored", ref_a), ("shape", ref_s)):
        o = out[t]
        fin = np.isfinite(o["best"])
        d = o["best"][fin] - ref
        quant[t] = {
            "n_usable": int(fin.sum()),
            "lcdm_ref": ref,
            "best_dchi2": float(d.min()),
            "n_below_0": int((d <= 0).sum()),
            "frac_below_p265": float(np.mean(d < 265)),
            "frac_below_p15": float(np.mean(d < 15)),
            "frac_below_0": float(np.mean(d <= 0)),
            "quantiles_dchi2": {str(q): float(np.percentile(d, q))
                                for q in (0.1, 0.5, 1, 5, 10, 25, 50)},
            "top50": [
                {"seed": int(seeds[fin][i]), "dchi2": float(d[i]),
                 "om_m_h2": float(o["om"][fin][i]), "alpha": float(o["al"][fin][i]),
                 "h": float(o["h"][fin][i])}
                for i in np.argsort(d)[:50]
            ],
        }
        cols += [o["best"], o["om"], o["al"], o["h"]]
    np.save(OUT_NPY, np.column_stack(cols))
    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    with open(OUT_JSON, "w") as fh:
        json.dump(quant, fh, indent=2)
    for t in ("anchored", "shape"):
        q = dict(quant[t]); q.pop("top50")
        print(t, json.dumps(q, indent=2))
    print(f"wrote {OUT_JSON}")


if __name__ == "__main__":
    main()
