"""
E4: the BAO arm. Does any Model 1 realization survive SN + H(z) + DESI DR2 BAO?

CONTEXT
E2 reproduced the Das et al. supernova claim (6 winners in 90,000 in the
Cepheid-anchored likelihood). E3-B added the Moresco BC03 chronometers and
killed five of the six; seed 57684 survived jointly at -1.53. DESI DR2 BAO
(1 to 2 per cent on D/r_d) is the last late-time test, reopened by D33.

THE r_d SUBTLETY, handled rather than ignored
BAO constrains D/r_d and each realization has its own sound horizon, because
Lambda fluctuates before recombination too. r_d is therefore computed PER
REALIZATION through the same integrator: numerically from a = 1e-4 down to the
drag epoch using the realization's own H(a), plus a Lambda-free radiation
piece below a = 1e-4, which is exactly the assumption the model's own
initial-volume prescription (paper II section 2.1) makes about the pre-start
era. The drag redshift uses the Eisenstein-Hu 1998 fitting formula at the
realization's Omega_m0 h^2 with Omega_b h^2 fixed.

FIXED INPUTS, stated before running
  Omega_b h^2   = 0.02237  (Planck 2018; the SN/CC fit does not constrain it)
  Omega_gamma h^2 = 2.469e-5 (photons only, for the baryon loading R)
  Omega_r h^2   = 4.15e-5  (photons + neutrinos, in H, as everywhere in E1-E3)

VALIDATION GATE, before any realization is scored
  Flat LCDM at Planck 2018 parameters (Omega_m h^2 = 0.1430, h = 0.6736) must
  give r_d within 1.5 Mpc of 147.09 Mpc through this pipeline. If it does
  not, stop; nothing downstream counts.

PRE-REGISTERED CRITERIA, written before the run
  For each of the six E2f winners, joint chi^2 = SN(anchored) + CC + BAO with
  (Omega_m0 h^2, alpha) re-optimized per seed, against flat LCDM fitted
  jointly through the same pipeline (its r_d computed the same way).
    SURVIVES   joint Delta chi^2 <= 0
    DIES       otherwise
  My expectation, stated in advance: seed 57684 DIES. Its H(z) rms wiggle is
  about 5 per cent against DESI's 1 to 2 per cent per bin, and unlike the
  chronometers the DESI covariance is tight. The interesting outcome is the
  margin, and any surprise survival would be the most interesting result of
  the whole series. Both outcomes close D33.

Outputs
  output/computations/inhomogeneous-cosmology/e4_bao_verdict.json
"""

import json
import os
import sys

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e2_dense_search as e2  # noqa: E402

C = 299792.458
OMB_H2 = 0.02237
OMG_H2 = 2.469e-5
OUT = os.path.join(
    e2.REPO, "output/computations/inhomogeneous-cosmology/e4_bao_verdict.json"
)


def z_drag_eh98_raw(om_h2, ob_h2=OMB_H2):
    """Eisenstein & Hu 1998 eq. 4 drag-epoch fitting formula, uncalibrated."""
    b1 = 0.313 * om_h2 ** (-0.419) * (1 + 0.607 * om_h2 ** 0.674)
    b2 = 0.238 * om_h2 ** 0.223
    return (1291 * om_h2 ** 0.251 / (1 + 0.659 * om_h2 ** 0.828)
            * (1 + b1 * ob_h2 ** b2))


# The raw EH98 formula returns z_d ~ 1021 at Planck parameters where the
# Boltzmann value is 1059.94; a known offset of the fitting formula. We keep
# its (weak) Omega_m h^2 dependence and calibrate the normalisation once on
# Planck, which the validation gate then checks end to end against r_d = 147.09.
_ZD_CAL = 1059.94 / z_drag_eh98_raw(0.1430, 0.02237)


def z_drag_eh98(om_h2, ob_h2=OMB_H2):
    """Drag epoch: EH98 shape, normalisation calibrated to Planck 2018."""
    return _ZD_CAL * z_drag_eh98_raw(om_h2, ob_h2)


def sound_horizon(a_grid, H_grid, om_h2, a_start=1e-4, n_early=4000):
    """r_d in Mpc: radiation-only piece below a_start + realization piece above.

    H_grid is in units of 100 km/s/Mpc on a_grid (ascending). The early piece
    integrates a Lambda-free radiation+matter H from a = 1e-9 to a_start.
    """
    zd = z_drag_eh98(om_h2)
    ad = 1.0 / (1.0 + zd)

    def cs(a):
        R = 0.75 * (OMB_H2 / OMG_H2) * a
        return C / np.sqrt(3.0 * (1.0 + R))

    # early, Lambda-free
    ae = np.geomspace(1e-9, a_start, n_early)
    He = np.sqrt(om_h2 / ae ** 3 + e2.OM_R0_H2 / ae ** 4)
    fe = cs(ae) / (100.0 * ae ** 2 * He)
    r = np.trapezoid(fe, ae)
    # realization piece from a_start to a_drag
    m = (a_grid >= a_start) & (a_grid <= ad)
    aa, HH = a_grid[m], H_grid[m]
    if len(aa) > 1:
        r += np.trapezoid(cs(aa) / (100.0 * aa ** 2 * HH), aa)
    return r, zd


class BAOLike:
    def __init__(self):
        txt = open(os.path.join(
            e2.REPO, "raw/datasets/desi-dr2-bao-gaussian.md")).read()
        mean_block = txt.split("## mean\n")[1].split("\n## covariance")[0]
        rows = [l.split() for l in mean_block.strip().split("\n")
                if l and not l.startswith("#")]
        self.z = np.array([float(r[0]) for r in rows])
        self.val = np.array([float(r[1]) for r in rows])
        self.kind = [r[2] for r in rows]
        cov_block = txt.split("## covariance (13x13, row per line)\n")[1]
        cov = np.array([[float(x) for x in l.split()]
                        for l in cov_block.strip().split("\n")])
        self.cinv = np.linalg.inv(cov)

    def chi2(self, a_grid, H_grid, rd):
        """Model D_M/rd, D_H/rd, D_V/rd at the measured z."""
        z = 1.0 / a_grid - 1.0
        integ = 1.0 / (a_grid ** 2 * H_grid)
        seg = 0.5 * (integ[1:] + integ[:-1]) * np.diff(a_grid)
        cum = np.concatenate([[0.0], np.cumsum(seg)])
        dc = (C / 100.0) * (cum[-1] - cum)          # Mpc, comoving from today
        order = np.argsort(z)
        zs, dcs = z[order], dc[order]
        Hs = H_grid[order]
        model = np.empty(len(self.z))
        for i, (zz, kind) in enumerate(zip(self.z, self.kind)):
            dm = np.interp(zz, zs, dcs)
            hh = np.interp(zz, zs, Hs) * 100.0
            dh = C / hh
            if kind == "DM_over_rs":
                model[i] = dm / rd
            elif kind == "DH_over_rs":
                model[i] = dh / rd
            else:                                    # DV_over_rs
                model[i] = (zz * dm ** 2 * dh) ** (1.0 / 3.0) / rd
        r = model - self.val
        return float(r @ self.cinv @ r)


def main():
    like = e2.Likelihood()
    bao = BAOLike()

    # chronometers
    rows = [l.split() for l in open(os.path.join(
        e2.REPO, "raw/datasets/moresco-cc-hz-bc03.md")).read()
        .split("z H err\n")[1].strip().split("\n")]
    zc = np.array([float(r[0]) for r in rows])
    Hc = np.array([float(r[1]) for r in rows])
    sc = np.array([float(r[2]) for r in rows])

    lna = np.linspace(np.log(e2.A_INIT), 0.0, e2.N_STEPS)
    ag = np.exp(lna)
    zg = 1.0 / ag - 1.0
    order = np.argsort(zg)

    def cc_chi2(H):
        Hm = np.interp(zc, zg[order], (H * 100.0)[order])
        return float((((Hm - Hc) / sc) ** 2).sum())

    # VALIDATION GATE
    om_h2_p, h_p = 0.1430, 0.6736
    Hg = np.sqrt(om_h2_p / ag ** 3 + e2.OM_R0_H2 / ag ** 4
                 + (h_p ** 2 - om_h2_p - e2.OM_R0_H2))
    rd_gate, zd = sound_horizon(ag, Hg, om_h2_p)
    print(f"gate: Planck LCDM r_d = {rd_gate:.2f} Mpc (target 147.09, z_d = {zd:.1f})",
          flush=True)
    if abs(rd_gate - 147.09) > 1.5:
        print("VALIDATION GATE FAILED, stopping")
        sys.exit(1)

    # joint LCDM reference (Om, h), r_d through the same pipeline
    nc = np.zeros(1, dtype=bool)
    best = (np.inf,) * 4
    for om in np.linspace(0.27, 0.38, 23):
        for h in np.linspace(0.66, 0.76, 21):
            om_h2 = om * h * h
            Hg = np.sqrt(om_h2 / ag ** 3 + e2.OM_R0_H2 / ag ** 4
                         + (1 - om) * h * h)
            ca, _ = like.chi2(ag, Hg[None, :], nc)
            rd_l, _ = sound_horizon(ag, Hg, om_h2)
            v = ca[0] + cc_chi2(Hg) + bao.chi2(ag, Hg, rd_l)
            if v < best[0]:
                best = (v, om, h, rd_l)
    ref, omr, hr, rdr = best
    print(f"LCDM joint SN+CC+BAO: {ref:.2f} at Om={omr:.3f} h={hr:.3f} "
          f"r_d={rdr:.2f}", flush=True)

    d = json.load(open(os.path.join(
        e2.REPO, "output/computations/inhomogeneous-cosmology/e2f_tail90k.json")))
    winners = sorted(d["winners"], key=lambda r: r["refined_dchi2"])
    res = []
    for w in winners:
        xi = e2.xi_matrix([w["seed"]], e2.N_STEPS - 1)

        def obj(p):
            om_h2, al = np.exp(p)
            if not (0.005 <= om_h2 <= 1.2 and 5e-4 <= al <= 0.03):
                return 1e9
            a, H, c = e2.integrate_batch(xi, float(al), float(om_h2))
            if c[0]:
                return 1e9
            ca, _ = like.chi2(a, H, c)
            rd_i, _ = sound_horizon(a, H[0], om_h2)
            return ca[0] + cc_chi2(H[0]) + bao.chi2(a, H[0], rd_i)

        r0 = minimize(obj, np.log([w["om_m_h2"], w["alpha"]]),
                      method="Nelder-Mead",
                      options={"xatol": 3e-4, "fatol": 1e-2, "maxfev": 80})
        om_h2, al = np.exp(r0.x)
        a, H, c = e2.integrate_batch(xi, float(al), float(om_h2))
        ca, _ = like.chi2(a, H, c)
        rd_i, zd_i = sound_horizon(a, H[0], om_h2)
        row = {"seed": w["seed"], "sn_only": w["refined_dchi2"],
               "joint_dchi2": float(r0.fun - ref),
               "sn": float(ca[0]), "cc": cc_chi2(H[0]),
               "bao": bao.chi2(a, H[0], rd_i), "rd": rd_i,
               "h": float(H[0, -1]), "om_m_h2": float(om_h2),
               "alpha": float(al)}
        res.append(row)
        print(f"  seed {w['seed']}: SN-only {w['refined_dchi2']:+.2f} -> "
              f"FULL JOINT {row['joint_dchi2']:+.2f} "
              f"(SN {row['sn']:.1f}, CC {row['cc']:.1f}, BAO {row['bao']:.1f}, "
              f"r_d {rd_i:.1f})", flush=True)

    n_surv = sum(1 for r in res if r["joint_dchi2"] <= 0)
    print(f"\nsurvivors of SN+CC+BAO: {n_surv} of {len(res)}")
    out = {"reference": {"chi2": ref, "om": omr, "h": hr, "rd": rdr},
           "planck_rd_gate": rd_gate, "n_survivors": n_surv, "results": res}
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=2)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
