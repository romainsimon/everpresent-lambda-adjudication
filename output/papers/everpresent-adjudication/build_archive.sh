#!/bin/bash
# Build the public reproducibility archive from an explicit allowlist.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"
PAPER_DIR="$ROOT/output/papers/everpresent-adjudication"
ALLOWLIST="$PAPER_DIR/archive-files.txt"
ARCHIVE="$PAPER_DIR/reproducibility-archive.tar.gz"
TMP_ARCHIVE="$ARCHIVE.tmp"

cd "$ROOT"
while IFS= read -r path; do
  [ -z "$path" ] && continue
  if [ ! -e "$path" ]; then
    echo "missing allowlisted path: $path" >&2
    exit 1
  fi
done < "$ALLOWLIST"

rm -f "$TMP_ARCHIVE"
tar -czf "$TMP_ARCHIVE" \
  --exclude='*/__pycache__' \
  --exclude='*/__pycache__/*' \
  --exclude='*.pyc' \
  --exclude='*.pyo' \
  --exclude='*.nbi' \
  --exclude='*.nbc' \
  -T "$ALLOWLIST"

if tar -tzf "$TMP_ARCHIVE" | grep -E '(__pycache__|\.py[co]$|\.nb[ci]$)' >/dev/null; then
  echo "archive contains a forbidden cache file" >&2
  exit 1
fi

mv "$TMP_ARCHIVE" "$ARCHIVE"
shasum -a 256 "$ARCHIVE"
