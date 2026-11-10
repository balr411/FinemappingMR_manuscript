#!/usr/bin/env bash
# Download the simulation inputs (00.inputs/) from Zenodo and verify them.
#
# Usage: scripts/download_inputs.sh [zenodo_record_id]
#   INPUTS_URL=<url or file://path> overrides the download location.
set -euo pipefail
cd "$(dirname "$0")/.."

# Zenodo record holding the inputs archive (set after uploading)
ZENODO_RECORD="${1:-}"
ARCHIVE=finemappingMR_manuscript_inputs.tar.gz
MANIFEST=config/inputs.sha256

URL="${INPUTS_URL:-}"
if [ -z "$URL" ]; then
    if [ -z "$ZENODO_RECORD" ]; then
        echo "Usage: $0 <zenodo_record_id>   (or set INPUTS_URL)" >&2
        exit 1
    fi
    URL="https://zenodo.org/records/${ZENODO_RECORD}/files/${ARCHIVE}?download=1"
fi

if [ -e 00.inputs ] && [ ! -L 00.inputs ] && [ -n "$(ls -A 00.inputs 2>/dev/null)" ]; then
    echo "00.inputs/ already exists and is not empty; remove it first to re-download." >&2
    exit 1
fi

TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

echo "Downloading $URL"
curl -fL --retry 3 -o "$TMP/$ARCHIVE" "$URL"

echo "Extracting"
tar -xzf "$TMP/$ARCHIVE"

echo "Verifying checksums"
sha256sum --quiet -c "$MANIFEST"

echo "00.inputs/ is ready ($(wc -l < "$MANIFEST") files verified)."
