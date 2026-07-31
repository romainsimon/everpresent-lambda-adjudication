# Reproducibility package: Everpresent Lambda adjudication

Paper: `output/papers/everpresent-adjudication/main.tex`

DOI: [10.5281/zenodo.21721755](https://doi.org/10.5281/zenodo.21721755)

Public repository:
[romainsimon/everpresent-lambda-adjudication](https://github.com/romainsimon/everpresent-lambda-adjudication)

Created 2026-07-29 and corrected 2026-07-31. The author authorized public
release on 2026-07-31; the manuscript remains a non-peer-reviewed preprint.

## Environment (frozen)
- Python 3.14.3
- numpy 2.4.4
- scipy 1.17.1
- full package list: requirements.lock.txt (pip freeze)

## Data acquisition
`download_data.sh` (this directory) downloads every external input from
pinned upstream commits (Moresco CCcovariance `8814133`, CobayaSampler
bao_data `b7b8a36`, PantheonPlusSH0ES DataRelease `c447f0f`) into the exact
paths the pipeline expects. Run it from any directory; it resolves the
archive/repository root from its own location. Verify with
`shasum -a 256 -c output/papers/everpresent-adjudication/checksums.sha256`.

## Input data, SHA-256 (also machine-readable in checksums.sha256)
- `output/computations/holographic-de-desi/pantheon_plus_data/Pantheon+SH0ES.dat`
  `1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8`
- `output/computations/holographic-de-desi/pantheon_plus_data/Pantheon+SH0ES_STAT+SYS.cov`
  `abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc`
- `raw/datasets/moresco-cc-hz-bc03.md`
  `ba1597fd4d517bb7a0bffffccfa645930c1cd6d8145fb7dd35678ce5ccc0a299`
- `raw/datasets/moresco-HzTable_MM_BC03.dat`
  `32ce92caf251cb60a7a837c71f1856bea2b44fa5c1041f85410d11cb8164da98`
- `raw/datasets/moresco-data_MM20.dat`
  `577ac2f346e346fe7cf94daa7b7000c05d04ebc8a029cda31e0d8643b956a485`
- `raw/datasets/desi-dr2-bao-gaussian.md`
  `82985f8471600eeab9ec82a33bda4c09f05f7b2a434ba55170dc47127a54b759`
- `raw/datasets/desi_gaussian_bao_ALL_GCcomb_mean.txt`
  `9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585`
- `raw/datasets/desi_gaussian_bao_ALL_GCcomb_cov.txt`
  `252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509`

## Pipeline commands, complete with arguments
```
# 1. Dense two-treatment sweep, 20k seeds (validation gates run first)
.venv/bin/python tools/inhomogeneous-cosmology/e2_dense_search.py
# 2. Continuous per-seed refinement
.venv/bin/python tools/inhomogeneous-cosmology/e2c_refine.py
# 3. Tail at the authors' scale, 90k seeds
.venv/bin/python tools/inhomogeneous-cosmology/e2f_tail90k.py
# 4. Joint SN+CC+BAO, legacy convention (historical)
.venv/bin/python tools/inhomogeneous-cosmology/e4_bao_verdict.py
# 5. Official-stack verification (second implementation)
.venv/bin/python tools/inhomogeneous-cosmology-codex-verify/verify_bao.py \
  --pantheon-dir output/computations/holographic-de-desi/pantheon_plus_data \
  --pantheon-convention official \
  --chronometers raw/datasets/moresco-cc-hz-bc03.md \
  --cc-upstream-data raw/datasets/moresco-HzTable_MM_BC03.dat \
  --cc-systematics raw/datasets/moresco-data_MM20.dat \
  --bao-mean raw/datasets/desi_gaussian_bao_ALL_GCcomb_mean.txt \
  --bao-covariance raw/datasets/desi_gaussian_bao_ALL_GCcomb_cov.txt \
  --winner-artifact output/computations/inhomogeneous-cosmology-codex-verify/full90k_verification.json \
  --e4-artifact output/computations/inhomogeneous-cosmology/e4_bao_verdict.json \
  --output output/computations/inhomogeneous-cosmology-codex-verify/bao_official_recheck.json
# 6. r_d stress test, official stack (produces the paper's +83)
.venv/bin/python tools/inhomogeneous-cosmology/e5_official_refit.py \
  --pantheon-dir output/computations/holographic-de-desi/pantheon_plus_data \
  --output output/computations/inhomogeneous-cosmology/e5_official_refit.json
# Automated archive test (extraction -> checksums -> E5 on seed 5009)
./output/papers/everpresent-adjudication/test_archive.sh \
  output/papers/everpresent-adjudication/reproducibility-archive.tar.gz
```

## Load-bearing machine-readable outputs, SHA-256
- `output/computations/inhomogeneous-cosmology/e2_dense_search.json`
  `2211a7a512d446e2cbc5532aa7cf9403bf1bfd3415b4f81bd5678d4a22d3d04a`
- `output/computations/inhomogeneous-cosmology/e2c_refine.json`
  `3803c8b97ac4bc0d8969d7cadf3fe3522c81f279387040dc330705952f1df41c`
- `output/computations/inhomogeneous-cosmology/e2f_tail90k.json`
  `a1d18e526d97fd1a2399228d1f11319af83188ba7e3ef514203a61d5c7c747c3`
- `output/computations/inhomogeneous-cosmology/e4_bao_verdict.json`
  `74e8df88498759f8c7cfe78d54c9b7e7016fd5240b1f2c955105d7fc6313b674`
- `output/computations/inhomogeneous-cosmology/e5_rd_bound.json`
  `4be8bbf8d4d79557cd8011a1a26627f8d07f9bfb675e2e2ac17d8b0316d53b48`
- `output/computations/inhomogeneous-cosmology/e5_official_refit.json`
  `3eb0ee7054ee7fe245309aa28a9ffd4fac35e46f841e0fa0564a26fc2761fb87`
- `output/computations/inhomogeneous-cosmology-codex-verify/e2_e3_verification.json`
  `5a67247e11a2bb20fd3f63e6fd7e30c117c8a5718182cf0c81964adf1f3d7092`
- `output/computations/inhomogeneous-cosmology-codex-verify/full90k_verification.json`
  `a72ab81d50e63e137c0570d135dcde401149e83b687d1da2f1b07f14dabe3c1c`
- `output/computations/inhomogeneous-cosmology-codex-verify/bao_official_full_cc_verification.json`
  `b65b3e4afc33364c8ae27d9c36bf63e3959702737a6cebbd09e4b1d4363b42c7`

## Random-number convention
Seed s: numpy.random.default_rng(s).standard_normal(n_steps-1), uniform
ln-a grid, 2000 steps from a = 1e-4 to 1, radiation-era initial
four-volume per Das et al. paper II section 2.1.

## Key result reproduced by two implementations
Official-stack r_d stress test minimum penalty: +82.59 (this pipeline,
e5_official_refit.py) vs +83.46 (independent verification stack);
agreement to about 1 unit on penalties of order 100.

## Public audit trail
The public stage reports are included under `output/`:
`e2-everpresent-adjudication-2026-07-28.md`,
`e2-codex-verification-2026-07-28.md`,
`e3a-hz-wiggles-2026-07-28.md`,
`e4-bao-verdict-2026-07-28.md`, and
`e5-rd-bound-2026-07-29.md`.

## Archive construction

`archive-files.txt` is the allowlist for the public archive. It intentionally
excludes downloaded Pantheon+ files and Python caches. Rebuild it from the
repository root:

```sh
./output/papers/everpresent-adjudication/build_archive.sh
```

The script verifies every allowlisted path, rejects cache files in the
resulting tarball, and prints the final archive SHA-256. The separate
`test_archive.sh` then exercises extraction, pinned downloads, all declared
checksums, and the official E5 smoke test in a fresh temporary directory.
