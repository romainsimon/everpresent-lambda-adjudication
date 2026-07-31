# Public-release provenance

This repository was constructed from the reproducibility archive published in
Zenodo record [10.5281/zenodo.21721755](https://doi.org/10.5281/zenodo.21721755).

## Source archive

- File: `reproducibility-archive.tar.gz`
- SHA-256:
  `9ff8ed7b22c6f66def60f6984a9646105c97690c7593a4e3e1eb7eb7e7b589b4`
- Publication date: 2026-07-31

The analysis code, declared machine-readable outputs, manuscript source, pinned
download script, checksums, and stage reports originated in that already-public
archive.

## Public-repository cleanup

Before the first GitHub commit:

1. A public-facing README, minimal runtime requirements, citation metadata, and
   ignore rules were added.
2. A generic third-party notice containing references to unrelated projects was
   replaced by an Everpresent-specific notice.
3. References to private workspace indexes were replaced by links to the public
   stage reports included here.
4. Preliminary Timescape-comparison scripts that depended on an unrelated,
   unpublished helper were omitted.
5. The shared Pantheon likelihood module was made standalone by replacing its
   unused private-helper import in the command-line entry point with a local
   flat-Lambda-CDM distance calculation. The functions used by the published
   seed scans are otherwise unchanged.

No file from the private research workspace was copied outside the Zenodo
allowlist, and no repository history from that workspace is present here.
