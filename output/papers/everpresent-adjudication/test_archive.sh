#!/bin/bash
# Automated archive test: extraction -> checksums -> official E5 (one seed).
# Usage: ./test_archive.sh /path/to/reproducibility-archive.tar.gz [python]
# Large Pantheon+ files: if absent after extraction, run download_data.sh
# first (or copy them in); this test verifies them by checksum either way.
set -euo pipefail
ARCHIVE="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"; PY="${2:-python3}"
T="$(mktemp -d)"; trap 'rm -rf "$T"' EXIT; echo "extracting to $T"
tar -xzf "$ARCHIVE" -C "$T"; cd "$T"
cp output/papers/everpresent-adjudication/checksums.sha256 .
PP=output/computations/holographic-de-desi/pantheon_plus_data
if [ ! -f "$PP/Pantheon+SH0ES.dat" ]; then
  echo "Pantheon+ files not in archive (size); downloading via pinned script"
  bash output/papers/everpresent-adjudication/download_data.sh
fi
echo "-- verifying checksums"; shasum -a 256 -c checksums.sha256
echo "-- running official E5 on seed 5009 (expect about +83.3)"
E5_TEST_OUTPUT="$T/e5_test.json"
"$PY" tools/inhomogeneous-cosmology/e5_official_refit.py \
  --pantheon-dir "$PP" --seeds 5009 \
  --output "$E5_TEST_OUTPUT"
E5_TEST_OUTPUT="$E5_TEST_OUTPUT" "$PY" - <<'PYEOF'
import json
import os
r=json.load(open(os.environ["E5_TEST_OUTPUT"]))["rows"][0]
v=r["joint_dchi2_envelope"]
assert 75 < v < 92, f"seed 5009 envelope penalty {v} outside [75, 92]"
print(f"TEST PASS: seed 5009 envelope-refit penalty = {v:+.2f}")
PYEOF
echo "ARCHIVE TEST PASS"
