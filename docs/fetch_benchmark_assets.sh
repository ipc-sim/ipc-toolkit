#!/usr/bin/env bash
# We keep the benchmark page's recordings, chart data, and lighting map in a
# GitHub Release instead of git, so that regenerating them doesn't grow the
# repo's history. The page itself, its CSS, and its JS are tracked in git.
#
# To update them, publish a new tag (never replace a released file, or older
# docs stop building), bump URL and SHA256 below, and commit that with the
# regenerated page so the two stay matched. Pack it from docs/source:
#
#   COPYFILE_DISABLE=1 tar --no-xattrs -czf rigid-ipc-docs.tar.gz \
#       _static/benchmark/*.glb _static/benchmark/*.hdr _static/benchmark/plots.js
#
# Note that this overwrites any recordings and chart data you generated locally.
set -euo pipefail
cd "$(dirname "$0")/source"

URL="https://github.com/ipc-sim/ipc-toolkit-test-data/releases/download/rigid-ipc-docs-v1/rigid-ipc-docs.tar.gz"
SHA256="9ef225b9daffbdc41526a3c3633db1aa3a4962d033b387f3602957293052ce0c"

archive=$(mktemp)
curl -fsSL "$URL" -o "$archive"
echo "$SHA256  $archive" | shasum -a 256 -c -
rm -f _static/benchmark/*.glb _static/benchmark/*.hdr _static/benchmark/plots.js
tar -xzf "$archive"
rm "$archive"
