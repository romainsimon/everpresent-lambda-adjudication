"""
E1: independent reimplementation of Everpresent Lambda "Model 1".

WHAT THIS IS
Das, Nasiri and Yazdi (arXiv:2304.03819, arXiv:2307.13743) implement a stochastic
cosmological constant arising from causal-set discreteness. There is NO public
code. This is a reimplementation from the papers alone, to be compared against a
second, independent reimplementation by a Codex thread that has not seen this
file. The comparison is the point; agreement between two independent builds is
the only evidence available that either is right.

THE MODEL, from arXiv:2304.03819 section 3.1, transcribed not invented

  Each causal set element contributes a mean-zero random variable to Lambda with
  standard deviation 8 pi alpha / l_cs^2, where alpha = (1/2)(l_p / l_cs)^2 is the
  single free parameter (eq 3.9, 3.10).

  Summing over the N elements in the past lightcone of a point x, of 4-volume
  V(x), gives Lambda(x) distributed as N(0, 8 pi alpha / sqrt(V))   (eq 3.13).

  The recursion, eq 3.15, which is what is actually integrated here:

      Lambda(x_n) = [ Lambda(x_{n-1}) V(x_{n-1}) + 8 pi alpha sqrt(dV_n) xi_n ]
                    / V(x_n)

  with dV_n = V(x_n) - V(x_{n-1}) and xi_n a standard normal draw. The numerator
  is an accumulating random walk; the division by a growing V is what makes
  |Lambda| track 1 / sqrt(V), hence the ambient density, and what makes the sign
  flip on roughly a Hubble time.

  V is the 4-volume of the PAST LIGHTCONE, not a spatial volume. That choice is
  theirs and is causally motivated: V is then parametrised by the observer's
  point.

THE COUPLING, and the one piece of real numerical work
V depends on the expansion history, which depends on Lambda, which depends on V.
Written naively V(t) is a double integral evaluated afresh at every step, which is
O(N^2). Expanding the comoving radius makes it O(N). With conformal time
eta(t) = int_0^t dt'/a(t'), the past lightcone comoving radius from t' to t is
eta(t) - eta(t'), so

  V(t) = (4 pi / 3) int_0^t dt' a^3(t') [eta(t) - eta(t')]^3
       = (4 pi / 3) [ eta^3 I0 - 3 eta^2 I1 + 3 eta I2 - I3 ]

with I_k(t) = int_0^t dt' a^3(t') eta(t')^k, all four accumulable in a single
forward pass. This identity is the only nontrivial step in this file and it is
unit-tested against direct quadrature.

UNITS
c = 1, lengths in c/H0_fiducial, times in 1/H0_fiducial, so Lambda is in units of
H0_fiducial^2 and V in (c/H0_fiducial)^4. H0 is an OUTPUT of the model, not an
input: the run starts in the radiation era and integrates forward, and what H and
Omega_Lambda are at a = 1 depends on the seed. Das et al. state plainly that the
observed values "are not typical outcomes of the model" but occur in a modest
number of runs, so this is expected behaviour and not a bug.

PRE-REGISTRATION, written before the first run
The gate for E1 is reproducing a published qualitative result, not producing a new
one. Das et al. (paper II) report that for a SMALL FRACTION of seeds, Model 1 fits
Type Ia supernovae better than flat LCDM, and that the successful realizations are
those whose fluctuations at z < 1.5 are small and do not closely track the matter
density.

  REPRODUCED      a small but nonzero fraction of seeds beats flat LCDM on
                  Pantheon+, and those seeds show visibly smaller low-z Lambda
                  excursions than the ensemble.
  NOT REPRODUCED  no seed beats LCDM, or a large majority do, or the winning
                  seeds show no low-z structure. Then this implementation is
                  wrong or the model is not what I have understood it to be, and
                  the honest move is to say so and stop, NOT to tune alpha until
                  the published number appears.

The second outcome is the one I must not talk myself out of. Tuning until a
published result reappears is not reproduction.

KNOWN CHOICES THE PAPERS DO NOT FIX
Listed because they are exactly where two independent implementations diverge, and
because the Codex reimplementation is asked for the same list:
  1. Integration variable and step count. Uniform in ln a here.
  2. Starting scale factor, and the initial accumulated numerator taken as zero.
     The initial four-volume is NOT zero: it is computed from a radiation-only
     universe as paper II section 2.1 specifies, without which every realization
     crashes in the radiation era because Lambda = S / V diverges. That
     divergence is acknowledged by the authors and this is their fix, not mine.
  3. Radiation content, included with a fixed Omega_r0 h^2, since the past
     lightcone volume integral reaches into the radiation era.
  4. What to do when H^2 goes negative. The papers describe these as "crashes";
     here the realization is terminated and recorded as crashed rather than
     clipped.
  5. Whether Lambda enters the Friedmann equation as Lambda/3 with Lambda able to
     be negative. It does here, which is the whole point of a fluctuating sign.

Outputs
  output/computations/inhomogeneous-cosmology/e1_everpresent_model1.json
"""

import json
import os

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

OUT = os.path.join(
    REPO, "output/computations/inhomogeneous-cosmology/e1_everpresent_model1.json"
)

OM_M0_H2 = 0.14      # Das et al. section 5 fix this
OM_R0_H2 = 4.15e-5   # standard photon + neutrino radiation density
H_FID = 0.7          # fiducial h used only to convert the fixed physical densities
FOUR_PI_3 = 4.0 * np.pi / 3.0


def lightcone_volume_terms(a, eta, dt):
    """Accumulate I_k = int a^3 eta^k dt for k = 0..3 by cumulative trapezoid.

    Returns arrays I0..I3 aligned with the input grid. The past lightcone
    4-volume then follows from the cubic expansion in the module docstring.
    """
    out = []
    for k in range(4):
        f = a**3 * eta**k
        c = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * dt)])
        out.append(c)
    return out


def lightcone_volume(eta, I0, I1, I2, I3):
    """V(t) = (4 pi / 3) [eta^3 I0 - 3 eta^2 I1 + 3 eta I2 - I3]."""
    return FOUR_PI_3 * (eta**3 * I0 - 3 * eta**2 * I1 + 3 * eta * I2 - I3)


def lightcone_volume_direct(a, eta, dt, i):
    """Reference implementation by direct double quadrature, for the unit test.

    O(N) per call and only used to check `lightcone_volume` at a few indices.
    """
    if i == 0:
        return 0.0
    tp = slice(0, i + 1)
    f = a[tp] ** 3 * (eta[i] - eta[tp]) ** 3
    return FOUR_PI_3 * np.trapezoid(f, dx=dt)


def radiation_initial_volume(a_init, om_m, om_r, n=20000, a_floor=1e-10):
    """Past lightcone 4-volume at a_init in a radiation universe with no Lambda.

    Das et al. (paper II, section 2.1) specify exactly this: "instead of taking
    the initial condition to be at the Big Bang singularity, we set it during the
    radiation-dominated era by specifying an initial non-zero four-volume V0
    (calculated using a radiation-dominated universe without dark energy)."

    Without it, V starts at zero, Lambda = S / V diverges, and every realization
    crashes in the radiation era. The authors flag that divergence themselves.

    Returns (V0, eta0, I0..I3) so the stochastic run can start from a consistent
    state rather than from zero.
    """
    lna = np.linspace(np.log(a_floor), np.log(a_init), n)
    a = np.exp(lna)
    dlna = lna[1] - lna[0]
    H = np.sqrt(om_m / a**3 + om_r / a**4)
    dt = dlna / H
    eta = np.concatenate([[0.0], np.cumsum(0.5 * (1 / a[1:] + 1 / a[:-1]) * dt[:-1])])
    I = []
    for k in range(4):
        f = a**3 * eta**k
        I.append(float(np.sum(0.5 * (f[1:] + f[:-1]) * dt[:-1])))
    V0 = lightcone_volume(eta[-1], I[0], I[1], I[2], I[3])
    return float(V0), float(eta[-1]), I


def run_realization_conformal(seed, alpha, d_tau, a_init=1e-4, a_end=1.0,
                              max_steps=400000):
    """Same model, but stepped uniformly in CONFORMAL TIME, as Das et al. do.

    Paper I section 5 uses "a constant time step in the conformal time domain,
    Delta tau" and reports that shrinking it makes the crashing fraction DECREASE.
    The ln a stepping in `run_realization` finds the opposite trend, so this
    variant removes the stepping choice as an explanation before the discrepancy
    is attributed to anything else.

    Integration: dtau = dt / a, so da/dtau = a^2 H.
    """
    rng = np.random.default_rng(seed)
    om_m = OM_M0_H2 / H_FID**2
    om_r = OM_R0_H2 / H_FID**2
    V0, eta0, I_init = radiation_initial_volume(a_init, om_m, om_r)

    a = a_init
    eta = eta0
    I = np.array(I_init, dtype=float)
    V_prev = V0
    S = 0.0
    lam = 0.0
    n = 0
    while a < a_end and n < max_steps:
        h2 = om_m / a**3 + om_r / a**4 + lam / 3.0
        if h2 <= 0:
            return {"crashed": True, "a_end": a, "n_steps": n}
        H = np.sqrt(h2)
        a_next = a + a**2 * H * d_tau
        if a_next > a_end:
            a_next = a_end
        eta_next = eta + d_tau
        dt = a * d_tau
        for k in range(4):
            I[k] += 0.5 * (a**3 * eta**k + a_next**3 * eta_next**k) * dt
        V = lightcone_volume(eta_next, I[0], I[1], I[2], I[3])
        S += 8.0 * np.pi * alpha * np.sqrt(max(V - V_prev, 0.0)) * rng.standard_normal()
        lam = S / V if V > 0 else 0.0
        V_prev = V
        a, eta = a_next, eta_next
        n += 1
    return {"crashed": False, "a_end": a, "n_steps": n, "lam": lam,
            "H": np.sqrt(om_m / a**3 + om_r / a**4 + lam / 3.0)}


def run_realization(seed, alpha, n_steps=4000, a_init=1e-4, a_end=1.0):
    """Integrate one seeded Everpresent Lambda history forward in ln a.

    The initial four-volume is set from a radiation-dominated universe without
    dark energy, per Das et al. paper II section 2.1, rather than from zero.
    Realizations whose H^2 goes negative are discarded, as the authors also do.

    Returns a dict with the history and a `crashed` flag. H is in units of the
    fiducial H0 that sets the length unit; Lambda is in the same squared units.
    """
    rng = np.random.default_rng(seed)
    lna = np.linspace(np.log(a_init), np.log(a_end), n_steps)
    a = np.exp(lna)
    dlna = lna[1] - lna[0]

    om_m = OM_M0_H2 / H_FID**2
    om_r = OM_R0_H2 / H_FID**2

    V0, eta0, I_init = radiation_initial_volume(a_init, om_m, om_r)

    H = np.zeros(n_steps)
    eta = np.zeros(n_steps)
    lam = np.zeros(n_steps)
    eta[0] = eta0
    S = 0.0                      # accumulated numerator, Lambda * V; S_0 = 0
    I = np.array(I_init, dtype=float)
    V_prev = V0
    crashed = False

    h2 = om_m / a[0] ** 3 + om_r / a[0] ** 4
    H[0] = np.sqrt(h2)

    for n in range(1, n_steps):
        dt = dlna / H[n - 1]
        eta[n] = eta[n - 1] + dt / a[n - 1]

        # advance the four volume integrals with one trapezoid step
        for k in range(4):
            f_prev = a[n - 1] ** 3 * eta[n - 1] ** k
            f_now = a[n] ** 3 * eta[n] ** k
            I[k] += 0.5 * (f_prev + f_now) * dt

        V = lightcone_volume(eta[n], I[0], I[1], I[2], I[3])
        dV = max(V - V_prev, 0.0)

        S += 8.0 * np.pi * alpha * np.sqrt(dV) * rng.standard_normal()
        lam[n] = S / V if V > 0 else 0.0
        V_prev = V

        h2 = om_m / a[n] ** 3 + om_r / a[n] ** 4 + lam[n] / 3.0
        if h2 <= 0:
            crashed = True
            return {"seed": seed, "alpha": alpha, "crashed": True,
                    "a": a[: n + 1], "H": H[: n + 1], "lam": lam[: n + 1],
                    "crash_a": float(a[n])}
        H[n] = np.sqrt(h2)

    return {"seed": seed, "alpha": alpha, "crashed": crashed,
            "a": a, "H": H, "lam": lam, "crash_a": None}


def omega_lambda_today(run):
    """Omega_Lambda at a = 1 for a completed run."""
    if run["crashed"]:
        return None
    return float(run["lam"][-1] / (3.0 * run["H"][-1] ** 2))


def main():
    alphas = (0.005, 0.01, 0.012)
    n_seeds = 200
    results = {"om_m0_h2": OM_M0_H2, "n_seeds": n_seeds, "alphas": {}}
    print(f"{'alpha':>7} {'crashed':>9} {'|Om_L|<1':>10} "
          f"{'median Om_L':>12} {'frac Om_L>0.5':>14}")
    print("-" * 58)
    for alpha in alphas:
        runs = [run_realization(s, alpha) for s in range(n_seeds)]
        ok = [r for r in runs if not r["crashed"]]
        oml = np.array([omega_lambda_today(r) for r in ok]) if ok else np.array([])
        rec = {
            "n_crashed": int(len(runs) - len(ok)),
            "n_completed": int(len(ok)),
            "omega_lambda_median": float(np.median(oml)) if len(oml) else None,
            "omega_lambda_p16": float(np.percentile(oml, 16)) if len(oml) else None,
            "omega_lambda_p84": float(np.percentile(oml, 84)) if len(oml) else None,
            "frac_above_0p5": float((oml > 0.5).mean()) if len(oml) else None,
            "frac_negative": float((oml < 0).mean()) if len(oml) else None,
        }
        results["alphas"][str(alpha)] = rec
        print(f"{alpha:7.3f} {rec['n_crashed']:9d} {len(oml):10d} "
              f"{str(rec['omega_lambda_median'])[:12]:>12} "
              f"{str(rec['frac_above_0p5'])[:14]:>14}")
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(results, open(OUT, "w"), indent=2)
    print(f"\nwrote {OUT}")
    print("\nThis is the model only. Fitting against Pantheon+ is the next step,")
    print("and the pre-registered gate is reproduction of Das et al., not a new result.")


if __name__ == "__main__":
    main()
