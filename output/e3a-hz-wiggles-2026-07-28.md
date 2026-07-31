# E3-A: every supernova-winning Everpresent Lambda realization is exposed by H(z)

> The E2 adjudication reproduced Das et al.'s claim that rare Model 1 seeds fit
> Pantheon+SH0ES as well as flat $\Lambda$CDM. This note runs the first E3 kill
> test from the design doc: do those winners survive direct expansion-rate data?
> **No. All 20 top anchored seeds carry $H(z)$ wiggles of rms 4.2 to 16.4 per
> cent (median 7.0) against their best-matched $\Lambda$CDM over $z < 2$,
> versus 1 to 2 per cent DESI BAO precision and 5 to 10 per cent cosmic
> chronometer errors.** The supernova mimicry lives entirely in the integral:
> $d_L$ smooths the sign-changing $\Lambda$'s wiggles, $H(z)$ exposes them.

**Date:** 2026-07-28
**Stage:** E3-A prototype, from the design at
`docs/superpowers/specs/2026-07-28-e3-sign-change-observable-design.md`
**Status:** `model-checked` for the wiggle amplitudes and for the joint SN+CC
fit of section 4b; the full-exclusion statement of section 4 is CORRECTED by
section 4b (one winner survives chronometers; BAO arm undone)
**Review:** `[unreviewed]`
**Reviewed:** false

---

## 1. The test

For each of the 20 best anchored seeds from E2c (the SN near-winners and the
winner), integrate the realization at its refined $(\Omega_m^0h^2, \alpha)$,
then find the flat $\Lambda$CDM $(\Omega_m, h)$ minimizing the rms fractional
difference in $H(z)$ over $0 < z < 2$. The residual is the part of the
expansion history that **no** $\Lambda$CDM can absorb.

## 2. Result

| statistic over the 20 seeds | value |
|---|---|
| median rms $\delta H/H$, $z<2$ | **7.0 %** |
| quietest seed (13708) | rms 4.2 %, max 14.1 % |
| loudest seed (14404) | rms 16.4 %, max 84 % |
| SN winner (5009, $\Delta\chi^2_{SN} = -1.38$) | rms 6.0 %, max 23 % at $z \approx 1$ |
| $q(z)$ stationary points for seed 5009, $z<2.5$ | 136 |

Reference precisions: DESI DR2 BAO constrains $H(z)$ (via $D_H/r_d$) to 1 to 2
per cent per bin across $0.3 < z < 2.3$; cosmic chronometers give direct,
$r_d$-free $H(z)$ at 5 to 10 per cent per point.

**Seed 5009 fits the Pantheon+SH0ES Hubble diagram better than $\Lambda$CDM
while deviating from every $\Lambda$CDM expansion history by 23 per cent at
$z = 1$.** The luminosity distance integrates $1/H$, so the positive and
negative excursions of the sign-changing $\Lambda$ cancel in $d_L$ while
remaining fully exposed in $H$ itself. This is why the SN mimicry is possible
at all, and why it cannot survive expansion-rate data.

## 3. Caveats, stated before anyone else states them

- **This is an amplitude comparison, not a fit.** A real exclusion requires a
  joint SN + BAO (or SN + chronometer) likelihood per seed. The margin is why
  the conclusion is stated with confidence anyway: the median rms wiggle
  (6.99 per cent) is 3.5 times the 2 per cent DESI precision, every one of the
  20 seeds exceeds the DESI figure (minimum rms 4.24 per cent), and against
  the 5 to 10 per cent chronometer errors the quietest seeds are comparable
  per point while exceeding through their maxima (14 to 84 per cent).
- **BAO carries an $r_d$ caveat**: Everpresent $\Lambda$ fluctuates in the
  early universe too, so each realization has its own sound horizon, and a
  per-realization $r_d$ rescales $D_H/r_d$ uniformly. A constant rescale
  cannot absorb wiggles *within* the DESI redshift range, and the chronometer
  argument is $r_d$-free entirely, so the caveat does not rescue the model.
- The matched-$\Lambda$CDM search grid is $(\Omega_m, h)$ only; adding more
  fluid freedom (e.g. $w_0 w_a$) would absorb slightly more, but smooth fluids
  cannot track 10-plus zero crossings.

## 4. What this closes and what it opens

Combined with the authors' own CMB analysis (paper II section 5.2: no viable
seeds, best $+157$), the picture is now closed from two independent sides:

- **Early universe (theirs):** the CMB rejects every seed tested.
- **Late universe (this note):** direct $H(z)$ data reject every SN-winning
  seed, without any early-universe input.

The published supernova success of Everpresent Lambda Model 1 is therefore
real but fragile in a specific, quantified way: it exists only in observables
that integrate over the expansion history. Any observable that samples $H(z)$
locally, at better than roughly 5 per cent, breaks it. That is the answer to
the E-series question "what observable distinguishes a sign-changing
$\Lambda$": **the expansion rate itself, at any redshift where the data are
better than the wiggle amplitude.**

E3-B (growth through negative-$\Lambda$ epochs) remains open but is no longer
needed for the viability question; it would only sharpen the margin.

## 4b. CORRECTION FROM THE JOINT FIT, run the same day, and it weakens section 4

The `heuristic` gate on the exclusion statement did its job. Running the actual
joint likelihood (anchored SN + the 15-point Moresco BC03 cosmic chronometer
compilation, ingested with provenance at `raw/datasets/moresco-cc-hz-bc03.md`),
with per-seed joint re-optimization over $(\Omega_m^0h^2, \alpha)$, against a
jointly-fitted $\Lambda$CDM reference (SN 1455.62 + CC 12.23 at
$\Omega_m = 0.320$, $h = 0.720$):

| seed | SN-only $\Delta\chi^2$ | JOINT $\Delta\chi^2$ | CC $\chi^2$ (LCDM: 12.2) |
|---|---|---|---|
| **57684** | $-2.45$ | $\mathbf{-1.53}$ | 14.8 |
| 87017 | $-1.09$ | $+1.54$ | 15.5 |
| 5009 | $-1.38$ | $+4.02$ | 18.7 |

**One of the six SN winners survives the joint test.** The chronometer errors
in the conservative BC03 table run 5 to 27 per cent per point, weaker than the
5 to 10 per cent this note quoted, and 15 weak points cannot always overcome a
2.5-unit SN head start. Five of six winners die; seed 57684 does not.

The corrected statement: **current chronometer data kill most but not all
SN-winning realizations; a full exclusion requires the 1 to 2 per cent BAO arm,
which demands per-realization sound-horizon treatment and remains undone.**
Section 4's "closed from two independent sides" is therefore downgraded on the
late-time side to "five-sixths closed, pending BAO". The wiggle amplitudes of
section 2 stand unchanged; what changes is what today's weakest direct-H(z)
data can do with them.

> **SECOND CORRECTION, from the Codex independent verification (C13).** The
> survival of seed 57684 is **covariance-conditional**. Two fixes: (i) the
> $-1.53$ used a non-optimal grid reference; against the continuous joint
> optimum it is $-1.43$; (ii) this note's joint fit used diagonal CC errors,
> and the upstream Moresco repository's full IMF plus SPS covariance moves
> 57684 to $+1.03$: **all six winners lose under the full covariance.** The
> diagonal result stands as a reproducible conditional statement; the
> "sharpest object" framing does not survive. The E4 BAO arm subsequently
> killed all six with margins two orders of magnitude larger, so the final
> exclusion never rested on this stage.

## 5. Tool and computational resource disclosure

Claude Opus 5 (Claude Code), local computation under `.venv` (numpy, scipy),
using the E2 artifacts (`e2c_refine.json` winner list, `e2_dense_search.py`
integrator). DESI and chronometer precisions are quoted from the corpus
ingested during the timescape B-series (DESI 2024 III, arXiv:2404.03000) and
standard chronometer compilations; no new data files were fit. The exclusion
statement is deliberately kept at `heuristic` until a joint likelihood is run.

No human has reviewed this note and `Reviewed: false` stands.
