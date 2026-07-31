#!/bin/bash
# Pinned data downloads for the Everpresent Lambda adjudication.
# Writes files to the exact paths the pipeline expects, relative to the
# repository (or archive extraction) root. Verify every file against the
# SHA-256 values in REPRODUCIBILITY.md before running anything.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"
cd "$ROOT"

MORESCO_COMMIT=881413330a7f1e1e5203607d6964db49b4c6c461
BAODATA_COMMIT=b7b8a36e9bccb063081f811f323cada21ab5fbdd
PANTHEON_COMMIT=c447f0fea703fcd0fff57de5000947b5ca81286b

mkdir -p raw/datasets output/computations/holographic-de-desi/pantheon_plus_data

# Moresco cosmic chronometers, pinned commit: data table + systematics table
curl -sL "https://gitlab.com/mmoresco/CCcovariance/-/raw/$MORESCO_COMMIT/data/HzTable_MM_BC03.dat" \
  -o raw/datasets/moresco-HzTable_MM_BC03.dat
curl -sL "https://gitlab.com/mmoresco/CCcovariance/-/raw/$MORESCO_COMMIT/data/data_MM20.dat" \
  -o raw/datasets/moresco-data_MM20.dat

# DESI DR2 official Gaussian BAO likelihood files, pinned commit
for f in desi_gaussian_bao_ALL_GCcomb_mean.txt desi_gaussian_bao_ALL_GCcomb_cov.txt; do
  curl -sL "https://raw.githubusercontent.com/CobayaSampler/bao_data/$BAODATA_COMMIT/desi_bao_dr2/$f" \
    -o "raw/datasets/$f"
done

# Pantheon+SH0ES release, pinned commit
curl -sL "https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/$PANTHEON_COMMIT/Pantheon%2B_Data/4_DISTANCES_AND_COVAR/Pantheon%2BSH0ES.dat" \
  -o "output/computations/holographic-de-desi/pantheon_plus_data/Pantheon+SH0ES.dat"
curl -sL "https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/$PANTHEON_COMMIT/Pantheon%2B_Data/4_DISTANCES_AND_COVAR/Pantheon%2BSH0ES_STAT%2BSYS.cov" \
  -o "output/computations/holographic-de-desi/pantheon_plus_data/Pantheon+SH0ES_STAT+SYS.cov"

echo "Downloads complete. Verify checksums: shasum -a 256 -c checksums.sha256"
