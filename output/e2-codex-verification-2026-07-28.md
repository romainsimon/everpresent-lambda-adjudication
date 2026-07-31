# Independent verification of the E2 and E3 Everpresent Lambda adjudication

**Reviewed:** false
**Date:** 2026-07-28
**Status:** model-checked, mixed verdict
**Review:** [reviewed: mathematical + physical, AI only]
**Source branch:** `claude/everpresent-adjudication`
**Verification branch:** `codex/e2-verification`

## Question and falsification rule

The question is whether the reported supernova winners and the surviving joint supernova plus cosmic-chronometer seed follow from the methodology in Das et al., rather than from a shared likelihood or calibrator mistake.

The verification stops if any of the following occurs:

1. My paper reading disagrees materially with the implementation used for R1.
2. My independent likelihood does not recover the published Pantheon+SH0ES flat LCDM scale and parameters.
3. The six fixed-convention seeds do not beat my independently fitted LCDM reference.
4. Seed 57684 does not beat my independently fitted joint LCDM reference.

No convention or parameter range will be changed to improve agreement after a gate fails.

## Step 0: reading note written before inspecting the adjudication

Source read: Das, Nasiri, and Yazdi, "Aspects of Everpresent Lambda (II): Cosmological Tests of Current Models", Section 4.1 and Appendix A, from `raw/papers/das-nasiri-yazdi-2023-everpresent-lambda-ii-cosmological-tests.md`.

### What is optimized for each seed

The seed is held fixed. For that seed, the paper independently samples or optimizes the three continuous parameters

$$
(\Omega_{0m} h^2,\ \alpha,\ M_B).
$$

The flat priors reported in Section 4.1 are

$$
\Omega_{0m} h^2 \in [0.01,1],\qquad
\alpha \in [0.001,0.025],\qquad
M_B \in [-30,-10].
$$

Appendix A explicitly rejects treating an effectively unbounded seed as an ordinary continuously explored MCMC coordinate. Its Method 3 keeps each seed fixed, obtains the conditional posterior for that seed, and only later combines seed-conditioned results. Therefore the relevant seed-level comparison is each seed's own minimum chi-squared after fitting its continuous parameters.

### How \(M_B\) and the SH0ES calibrators enter

The supernova relation is

$$
\mu = m_B-M_B=5\log_{10}d_L+25.
$$

My reading is that \(M_B\) is a nuisance parameter shared by the Hubble-flow and calibrator supernovae. Hubble-flow rows compare \(m_B-M_B\) with the model distance modulus. Calibrator rows instead constrain the same \(M_B\) using host distances measured from Cepheids. Thus a cosmological distance prediction at a calibrator redshift must not replace the independently measured Cepheid distance in the calibrator residual.

Section 4.1 describes the sample as 1550 supernovae with \(z\geq0.01\), together with 42 calibrator supernovae. It does not provide the exact release-row mask, explain whether multiple light-curve rows correspond to those 42 objects, or write the final residual vector in matrix form. Those are implementation choices to audit, not details to infer silently.

### LCDM reference and data vector

The paper states that flat LCDM gives

$$
\chi^2 \simeq 1485.3
$$

for the Pantheon+SH0ES data. In the surrounding text, that data means the joint supernova vector consisting of the \(z\geq0.01\) Hubble-flow sample plus the Cepheid-host calibrator sample, with \(M_B\) constrained by the calibrators. It is not a Hubble-flow-only reference and it is not a reference that scores calibrators at their cosmological redshifts.

The paper does not state the fitted flat-LCDM parameter point associated with 1485.3 in Section 4.1, nor does it fully specify release-version row counting there.

## Preregistered interpretation

- R3 is supported if the earlier seed likelihood used model distances for calibrators while the LCDM reference used Cepheid distances.
- R1 is confirmed only if an independently constructed anchored likelihood first recovers the expected flat-LCDM parameter region, then reproduces all six fixed seed chi-squared values to within a few tenths and finds them below its own LCDM minimum.
- R2 is confirmed only if an independently constructed CC term, with checked source values, preserves seed 57684 below an independently optimized joint LCDM minimum.
- A paper or report claim will be downgraded if it states more than the weakest verified evidence gate.

## Step 1: R3 code audit

**Verdict: confirmed.**

In `tools/inhomogeneous-cosmology/e1c_pantheon_fit_corrected.py`, the flat-LCDM branch constructs

```python
mu = np.where(cal, cep, cosmological_mu)
```

before profiling \(M_B\). The seed branch instead passes

```python
mu_model(a, hh, z)
```

for every retained row. It does not substitute `cep` on calibrator rows. The two sides therefore use different residual vectors: the LCDM reference is Cepheid anchored, while each seed is scored as a free-offset Hubble-diagram shape fit.

The E1c \(+198\) gap is not a like-for-like model comparison. Its retraction and contradiction C12 are justified.

## Step 2: independent supernova likelihood

The independent implementation is in `tools/inhomogeneous-cosmology-codex-verify/verify.py`. It imports no code from `tools/inhomogeneous-cosmology/`.

### Release and baseline gate

The release contains 1701 rows. Applying `IS_CALIBRATOR == 1 or zHD > 0.01` retains 1657 rows, including 77 calibrator light-curve rows and 1580 non-calibrator rows. The 77 calibrator rows correspond to 43 unique `CID` values. This does not map transparently onto the paper's prose count of 42 calibrator supernovae and 1550 Hubble-flow events.

Using `m_b_corr`, `zHD`, `CEPH_DIST`, and the full 1657 by 1657 STAT+SYS covariance, with \(M_B\) profiled analytically, the continuous flat-LCDM fit gives:

| quantity | independent result | gate target |
|---|---:|---:|
| \(\chi^2_{\rm SN}\) | 1452.6444 | local adjudication 1452.6609 |
| \(\Omega_m\) | 0.33084 | about 0.33 |
| \(h\) | 0.73528 | about 0.735 |
| \(M_B\) | -19.2442 | about -19.25 |

F2 passes. The parameter point reproduces the published Pantheon+SH0ES region. The paper's quoted \(\chi^2 \simeq 1485.3\) is not recovered from this public release configuration, so comparisons below use the independently fitted like-for-like release reference.

### Six fixed winner seeds

The six seeds were integrated once at the exact \((\Omega_m^0h^2,\alpha)\) values stored in `e2f_tail90k.json`. No seed parameter was refitted for this check.

| seed | independent \(\chi^2_{\rm SN}\) | claimed \(\chi^2_{\rm SN}\) | difference | independent \(\Delta\chi^2_{\rm SN}\) |
|---:|---:|---:|---:|---:|
| 52987 | 1448.9699 | 1449.0220 | -0.0521 | -3.6745 |
| 57684 | 1450.1969 | 1450.2076 | -0.0107 | -2.4475 |
| 5009 | 1451.3235 | 1451.2799 | +0.0436 | -1.3209 |
| 87017 | 1451.6122 | 1451.5666 | +0.0456 | -1.0322 |
| 36050 | 1451.6169 | 1451.6861 | -0.0692 | -1.0275 |
| 72489 | 1452.4280 | 1452.4610 | -0.0330 | -0.2164 |

Every absolute chi-squared difference is below 0.07. All six beat the independent LCDM reference. Their derived \(h\), \(\Omega_m\), and ordering also agree with the artifact.

**R1 seed-level verdict: confirmed. F3 passes.**

The independent run did not repeat the full 90,000-seed grid and refinement search. Therefore it confirms that all six reported winners are genuine under the fixed convention, but it does not independently prove that there are exactly six and no additional winners. The 90,000-seed count and the Fig. 1a quantiles remain artifact-audited results from the original adjudication implementation. The claim ledger should keep that distinction visible.

## Step 3: R2 joint supernova plus chronometer fit

### Source check

The 15 \((z,H,\sigma)\) rows in `raw/datasets/moresco-cc-hz-bc03.md` match the upstream `HzTable_MM_BC03.dat` values exactly at GitLab commit `881413330a7f1e1e5203607d6964db49b4c6c461`.

The upstream repository also provides `data_MM20.dat` and an example notebook that constructs

$$
C_{\rm full}=C_{\rm diag}+C_{\rm IMF}+C_{\rm SPS}.
$$

The independently reconstructed determinant is \(4.5597911\times10^{33}\), matching the notebook's displayed \(4.560\times10^{33}\). This is an important sensitivity because the night artifact used only \(C_{\rm diag}\).

### Reproduction with the night's diagonal-error likelihood

The diagonal-error continuous joint LCDM optimum is

$$
(\Omega_m,h)=(0.31741,0.72256),
$$

with

$$
\chi^2_{\rm SN}=1455.1100,\qquad
\chi^2_{\rm CC}=12.6447,\qquad
\chi^2_{\rm joint}=1467.7547.
$$

The reported point \((0.320,0.720)\), with total \(1467.8547\), is not the continuous optimum. It is worse by 0.1000.

Re-optimizing each fixed seed over \((\Omega_m^0h^2,\alpha)\) gives:

| seed | diagonal CC joint \(\Delta\chi^2\) |
|---:|---:|
| 57684 | -1.4337 |
| 87017 | +1.6875 |
| 5009 | +4.1726 |
| 52987 | +10.5267 |
| 72489 | +15.9361 |
| 36050 | +17.7333 |

Under the same diagonal approximation as the artifact, seed 57684 survives. The quoted \(-1.53\) should be corrected to about \(-1.43\) against the actual continuous joint LCDM optimum.

### Adversarial fit with the upstream full covariance

Using the upstream repository's full IMF plus SPS covariance, the continuous joint LCDM optimum is

$$
(\Omega_m,h)=(0.32656,0.73179),
$$

with total \(\chi^2_{\rm joint}=1461.1482\). The six seed results become:

| seed | full-covariance joint \(\Delta\chi^2\) |
|---:|---:|
| 57684 | +1.0301 |
| 87017 | +1.3160 |
| 5009 | +4.5452 |
| 52987 | +8.6473 |
| 72489 | +12.5578 |
| 36050 | +18.1103 |

All six lose. Seed 57684 does not survive this independently reconstructed upstream likelihood.

**R2 verdict: the diagonal artifact reproduces after a 0.10 correction to the reference, but the unqualified scientific claim fails F4.** Survival is conditional on omitting the upstream correlated systematic covariance. No tuning was performed after this failure.

## Step 4: claims-ledger audit

### `CLM-20260728-everpresent-sn-reproduction`

The fixed-seed numerical core is faithful: an independent likelihood and integrator confirm all six reported winners to within 0.07 in chi-squared, and R3's calibrator diagnosis is correct.

The row should still say explicitly that the second implementation did not rerun the 90,000-seed selection. The exact count of six and the distribution quantiles remain single-pipeline results, while the six winner scores now have an independent cross-check. The existing `model-checked` gate is acceptable if this limitation remains attached.

### `CLM-20260728-everpresent-hz-exposure`

This row sits above its evidence in four places:

1. The corrected \(-1.53\) value uses a non-optimal grid point for the joint LCDM reference. The continuous value is about \(-1.43\).
2. "Current chronometers kill most but not all winners" is only true for the diagonal-error approximation. The upstream full covariance kills all six.
3. The limitation "Joint SN+H(z) per-seed likelihood not run" is obsolete and contradicts the corrected claim in the same row.
4. The supporting artifacts omit `raw/datasets/moresco-cc-hz-bc03.md` and `output/computations/inhomogeneous-cosmology/e3b_joint_cc.json`.

The unqualified survival statement should be superseded, not silently edited away: the diagonal calculation is a reproducible conditional result, and the full-covariance failure is equally important negative evidence.

## Overall verdict

| result | verdict |
|---|---|
| R1, rare fixed seeds beat local-release flat LCDM | confirmed for all six fixed points |
| R1, exactly 6 winners in 90,000 and distribution quantiles | artifact audited, not independently rerun |
| R2, seed 57684 survives diagonal SN+CC | conditionally confirmed at \(-1.43\), not \(-1.53\) |
| R2, seed 57684 survives the upstream full-covariance CC likelihood | falsified, \(+1.03\) |
| R3, E1c \(+198\) gap came from inconsistent calibrator treatment | confirmed directly in code |

The night's central supernova correction stands. Its chronometer-survival conclusion does not stand without the missing covariance qualifier.

## Implementation choices not fully specified by the papers or reports

1. The public release mask yields 1657 rows and 77 calibrator light-curve rows, while the paper describes 1550 plus 42 supernovae.
2. Calibrator substitution uses `CEPH_DIST`, not `MU_SH0ES`.
3. Hubble-flow distances use `zHD` rather than `zCMB` or `zHEL`.
4. The full STAT+SYS covariance is subset before factorization.
5. \(M_B\) is profiled analytically rather than sampled.
6. Flat LCDM is integrated as matter plus Lambda without a radiation term at supernova redshifts.
7. LCDM luminosity distances use a 50,000-point trapezoid grid.
8. Model 1 uses \(\Omega_rh^2=4.15\times10^{-5}\), which the paper does not numerically fix.
9. The stochastic grid is uniform in \(\ln a\), with 2000 points from \(a=10^{-4}\) to 1, as fixed by the verification brief rather than paper I's equal-\(a\) recipe.
10. The initial no-Lambda state includes matter and radiation from \(a=10^{-10}\) to \(10^{-4}\) on 20,000 log-spaced points, despite the shorthand "radiation-era initial volume."
11. Each stochastic time increment uses the previous-step Hubble value; four-volume integrals use trapezoid updates.
12. Random draws are generated once as `default_rng(seed).standard_normal(1999)`.
13. A realization is discarded immediately if \(H^2\leq0\).
14. Distances and chronometer predictions are linearly interpolated from the 2000-point history.
15. R1 uses the exact recorded winner parameters without refitting.
16. Joint seed fits use two local optimizers from the recorded supernova optimum and select the lower objective.
17. The night artifact uses diagonal CC errors, while the upstream repository demonstrates a correlated IMF plus SPS covariance.
18. The local release reproduces the published Pantheon+SH0ES parameter region but not the paper's quoted reference \(\chi^2\simeq1485.3\).
19. The independent verification does not rerun the full 90,000-seed search, so it cannot exclude missed winners.

## Tool and computational resource disclosure

Codex wrote the preregistration, independent Python likelihood and integrator, tests, report, and claim audit. Local Python 3.14.3, NumPy 2.4.4, and SciPy 1.17.1 performed the numerical calculations. Four local tests check analytic radiation-era volume, exact nuisance profiling, fixed-seed determinism, and the \(H(z=0)=H_0\) limit.

The Pantheon+SH0ES release files were read from the existing local data cache. Their SHA-256 values are `1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8` for the table and `abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc` for the covariance.

The Moresco CCcovariance repository was checked at commit `881413330a7f1e1e5203607d6964db49b4c6c461`. The source data and systematic-table SHA-256 values are recorded in the JSON artifact. The upstream notebook's covariance determinant was reproduced.

Automated checks do not establish correctness of the paper, the stochastic model, or the 90,000-seed selection procedure. The verification has not been human reviewed. `Reviewed: false` remains.
