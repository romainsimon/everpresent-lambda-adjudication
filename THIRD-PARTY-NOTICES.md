# Third-party notices

This repository contains original analysis code and derived artifacts together
with a small number of externally governed inputs.

## Included external material

- `raw/datasets/moresco-HzTable_MM_BC03.dat`
- `raw/datasets/moresco-data_MM20.dat`

These Moresco cosmic-chronometer tables originate from the public
`mmoresco/CCcovariance` repository at pinned commit
`881413330a7f1e1e5203607d6964db49b4c6c461`. They retain their upstream
terms and are not relicensed by this repository.

Bibliographic descriptions under `raw/datasets/*.md` identify the scientific
sources used by the analysis.

## External material downloaded on demand

The pinned script
`output/papers/everpresent-adjudication/download_data.sh` downloads:

- the Pantheon+SH0ES data and covariance from
  `PantheonPlusSH0ES/DataRelease` at commit
  `c447f0fea703fcd0fff57de5000947b5ca81286b`;
- the DESI DR2 Gaussian BAO mean and covariance from
  `CobayaSampler/bao_data` at commit
  `b7b8a36e9bccb063081f811f323cada21ab5fbdd`;
- the two Moresco tables above from their pinned upstream commit.

Large Pantheon+ and DESI files are intentionally not committed to this
repository. Users are responsible for complying with the upstream terms. The
downloaded bytes are checked against the SHA-256 values in
`output/papers/everpresent-adjudication/checksums.sha256`.

## Original material

Subject to the split described in `LICENSE` and `LICENSE.text-data.md`,
original scripts, manuscript source, reports, and generated JSON summaries are
authored for this research release.
