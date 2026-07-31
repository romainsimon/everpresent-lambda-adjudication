# E4: the BAO arm executes all six winners, and the sound horizon is the axe

> Pre-registered question: does any SN-winning realization of Everpresent
> Lambda Model 1 survive SN + H(z) + DESI DR2 BAO jointly? **No. Zero of six.**
> The margins are not close: joint $\Delta\chi^2$ from $+188$ to $+2252$
> against a jointly-fitted flat $\Lambda$CDM. Seed 57684, the E3-B survivor,
> dies at $+555$. And the dominant killer is not the late-time wiggles: it is
> the **sound horizon**. The winners' own early histories give
> $r_d = 93$ to $124$ Mpc where the data want $\approx 146$, because an
> everpresent component that tracks the ambient density perturbs the
> pre-recombination expansion too, and because the high matter density the SN
> win requires shrinks $r_d$ further. The niche the model needs at low
> redshift destroys it at the drag epoch.

**Date:** 2026-07-28
**Stage:** E4, closing D33; final arm of the E-series
**Status:** `model-checked`
**Review:** `[unreviewed]`
**Reviewed:** false
**Artifacts:** `tools/inhomogeneous-cosmology/e4_bao_verdict.py`,
`output/computations/inhomogeneous-cosmology/e4_bao_verdict.json`,
`raw/datasets/desi-dr2-bao-gaussian.md` (DESI DR2 official likelihood files,
13 measurements, full covariance, provenance recorded)

---

## 1. Setup, gates, and what was fixed in advance

Per-realization sound horizon through the same integrator: numerically from
$a = 10^{-4}$ to the drag epoch with the realization's own $H(a)$, plus a
$\Lambda$-free radiation piece below $a = 10^{-4}$ (the same assumption the
model's own initial-volume prescription makes about the pre-start era). Drag
redshift from the EH98 formula with its normalisation calibrated once to the
Planck Boltzmann value (the raw formula's known $\sim$40-unit offset is
documented in the module). Fixed inputs declared before running:
$\Omega_b h^2 = 0.02237$, $\Omega_\gamma h^2 = 2.469\times10^{-5}$.

**Validation gate (passed):** Planck $\Lambda$CDM through this pipeline gives
$r_d = 146.81$ Mpc against the target 147.09, within 0.3 Mpc. The gate failed
once on the way (raw EH98 $z_d$), stopped the run, and was fixed before any
realization was scored; both states are in the git history.

Joint reference: flat $\Lambda$CDM fitted to SN + CC + BAO through the same
pipeline: $\chi^2 = 1492.72$ at $\Omega_m = 0.305$, $h = 0.695$,
$r_d = 145.71$ Mpc.

## 2. Result

Pre-registered expectation: seed 57684 dies. Outcome:

| seed | SN-only | full joint $\Delta\chi^2$ | SN | CC | BAO | $r_d$ (Mpc) |
|---|---|---|---|---|---|---|
| 52987 | $-3.64$ | $+798.6$ | 1471.1 | 58.2 | 762.0 | 124.3 |
| **57684** | $-2.45$ | $\mathbf{+555.4}$ | 1539.8 | 89.4 | 419.0 | 117.1 |
| 5009 | $-1.38$ | $+188.4$ | 1509.5 | 73.1 | 98.6 | 121.0 |
| 87017 | $-1.09$ | $+360.8$ | 1573.8 | 132.1 | 147.7 | 111.9 |
| 36050 | $-0.97$ | $+2251.8$ | 2028.9 | 355.3 | 1360.3 | 93.5 |
| 72489 | $-0.20$ | $+1205.6$ | 1610.8 | 185.5 | 902.1 | 105.2 |

**Zero survivors.** The joint optimizer, free to move $(\Omega_m^0h^2,
\alpha)$ per seed, cannot find a compromise: pulling toward BAO wrecks the SN
fit (SN columns rise 20 to 500 above their SN-only optima) and the BAO
penalty still lands in the hundreds.

## 3. The mechanism, and it is the interesting part

The late-time $H(z)$ wiggles of E3-A are real but secondary here. The axe is
$r_d$, through a three-way vice:

1. **The SN win requires high matter density.** Winners sit at
   $\Omega_m^0h^2 \approx 0.19$ to 0.41 to reach $h \approx 0.73$ with a
   modest stochastic $\Omega_\Lambda$. High $\omega_m$ alone drags $r_d$ from
   147 toward $\sim$135 Mpc and below.
2. **An everpresent component does not switch off before recombination.** By
   construction $|\rho_\Lambda|$ tracks the ambient density at every epoch,
   so it perturbs $H$ during the sound-horizon integral as well; the winners
   lose a further $\sim$10 per cent of $r_d$ to their own early histories.
3. **BAO measures $D/r_d$ at 1 to 2 per cent.** With $r_d$ 15 to 35 per cent
   low, every $D/r_d$ point is off by the same factor, and 13 tight,
   correlated measurements turn that into hundreds of $\chi^2$.

The compact statement of the whole E-series:

> A sign-fluctuating $\Lambda$ can buy the supernova Hubble diagram with a
> lucky late-time excursion, and can even ride out sparse direct $H(z)$ data.
> It cannot simultaneously buy the sound horizon, because the same
> "everpresent" property that makes the model attractive (tracking the
> ambient density at all epochs) makes the drag-epoch scale a casualty of the
> late-time win. **Distances integrate, chronometers sample, but the BAO
> standard ruler remembers the whole early history.**

## 4. Caveats

- **Corrections from the second Codex verification pass (post-publication of
  this report):** (a) the stored JSON gate value was corrupted by a variable
  overwrite (bug fixed; the run-time gate was 146.81 Mpc and the independent
  check gives 147.21; realization r_d values agree to ~0.2 Mpc); (b) under
  the FULL chronometer systematic covariance the joint reference is 1494.7
  and the penalties become +130 to +1978, same verdict; (c) the "winners
  lose a further ~10 per cent" statement in section 3 is too general: the
  stochastic contribution to r_d is seed-dependent in sign and size, and
  only the high-matter-density depression is systematic; (d) the phrase
  "with late-time data alone" is withdrawn, since r_d is calibrated against
  early-universe physics; (e) the exclusion statement is scoped to the six
  winners under the stated calibration assumptions, not to all realizations
  or variants.

- **From the Codex independent verification, arrived after this report:** the
  E3-B chronometer-survivor stage that motivated D33 was itself
  covariance-conditional (seed 57684 loses at $+1.03$ under the upstream
  Moresco full covariance, C13). E4's role is therefore confirmation with two
  orders of magnitude of margin rather than sole executioner. The
  verification also notes joint references fitted on grids sit within about
  0.1 of the continuous optimum; irrelevant at these margins.

- The joint optimization is local (Nelder-Mead from the SN optimum, 80
  evaluations). E2c measured typical refinement gains of 4 and a maximum of
  19; the smallest margin here is 188. No plausible optimizer weakness closes
  that.
- Only the six E2f winners were tested, per D33's scope. Seeds that lose on
  SN but might do better jointly were not searched; the question posed was
  about the SN winners, and a broader joint search would face the same
  $r_d$ vice.
- $z_d$ per realization uses a calibrated fitting formula, not a Boltzmann
  solve of the realization; the calibration is end-to-end validated on
  Planck and the winners' $r_d$ deficits (15 to 35 per cent) dwarf any
  plausible $z_d$ refinement.
- $\Omega_b h^2$ fixed at Planck; freeing it within any reasonable prior
  moves $r_d$ by a few per cent, not tens.

## 5. Ledger consequences

- D33 closes: **no realization survives; the E-series is over for Model 1.**
- CLM-20260728-everpresent-hz-exposure is superseded in its corrected form by
  this result: the full late-time exclusion it deferred to the BAO arm is now
  done, and the exclusion holds with margin.
- The E-series answer is upgraded: not just "the expansion rate sees what
  distances smooth", but "the standard ruler convicts what the expansion
  rate merely suspects".

## 6. Tool and computational resource disclosure

Claude Opus 5 (Claude Code), local computation under `.venv` (numpy, scipy).
DESI DR2 BAO means and covariance are the official Gaussian likelihood files
from the CobayaSampler/bao_data repository (provenance in the dataset file);
chronometers as in E3-B; SN likelihood as in E2. Pre-registration, fixed
inputs and the validation gate were written in the module docstring before
the first run; the gate's one failure (raw EH98 drag redshift) and its fix
are in the git history. The expectation "seed 57684 dies" was written before
the run and confirmed; the $r_d$ mechanism was not anticipated in the
pre-registration and was found in the output.

No human has reviewed this report and `Reviewed: false` stands.
