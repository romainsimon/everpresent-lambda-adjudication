# Physical Review D submission-gate review

**Manuscript:** *Supernova success and sound-horizon failure of Everpresent Lambda: an independent test of stochastic dark energy*

**Review date:** 2026-07-31

**Intended section:** D15 — Cosmology

**Article type:** Research Article

**Review status:** AI-assisted proxy review; not an APS or human referee report

## Assessment

| Dimension | Rating |
|---|---|
| Quality of presentation | Good |
| Quality of research | Good within its explicitly conditional scope |

## Summary and significance

The manuscript independently reproduces the rare-tail existence and parameter
population of an Everpresent Lambda Model 1 supernova selection, recovering
six winners in two independently coded 90,000-seed scans and under two
Pantheon+ redshift conventions. It then tests those six selected histories
against chronometer and DESI DR2 background observables with a
per-realization sound horizon. The result is a strong conditional exclusion
of those six histories under the declared drag calibration.

The contribution is specialist rather than field-defining, but it is original
enough for a PRD Research Article: it combines a distribution-level independent
reproduction with a new, reproducible low-redshift adjudication of the selected
tail. The manuscript correctly distinguishes this from earlier BAO/CMB work
and retains “to our knowledge” for its priority claim.

## Technical and physical review

- The official Pantheon+ convention and the one-redshift robustness convention
  recover the same six seeds.
- Two implementations agree on the selected set and independently implement
  the sound-horizon and DESI likelihood calculations.
- The fixed-point ruler control and full-covariance chronometer checks are
  documented.
- The six-versus-16 rate discrepancy and the unreproduced source reference
  chi-square remain explicit rather than being explained post hoc.
- The background drag prescription is not represented as a recombination or
  perturbation calculation. The title, abstract, mechanism discussion, and
  conclusion bound the result to the six recovered winners and the stated
  calibration.
- The public Zenodo DOI now contains code, environment, checksums, data pins,
  outputs, and the correction trail.
- The manuscript now contains a complete Data Availability Statement and an
  APS-style substantive AI disclosure with logged model identifiers, roles,
  human direction, and verification procedures.

## Remaining limitations

The absence of a self-consistent recombination and perturbation treatment is
the main physical limitation. It prevents promotion of the result to a
universal no-go theorem, but it does not invalidate the manuscript's narrower
background-level claim. A joint search over all Model 1 histories also remains
future work. These limitations are prominent and quantitatively stress-tested.

## Recommendation: ACCEPT

The five scientific and reproducibility changes required by the previous PRD
gate have been addressed: bounded scope, explicit early-universe limitation,
permanent archive, unresolved discrepancies retained, and novelty clarified
against prior work. No critical mathematical or physical inconsistency is
identified within the paper's stated claim. Submission as a standard PRD
Research Article is justified.

This recommendation does not cross the human gate. Before submission, the
author must read and approve the final PDF, add an active contact email, verify
the ORCID association, and confirm funding, competing-interest, and AI-use
declarations in the APS portal.

## Tool and computational resource disclosure

OpenAI Codex applied the local PRD checklist to the revised manuscript,
reproducibility record, prior review findings, and APS submission requirements.
The underlying numerical work used the tools and checks disclosed in the
manuscript and public archive. This is an automated skeptical review, not an
impersonation of a referee and not evidence of acceptance by Physical Review D.
