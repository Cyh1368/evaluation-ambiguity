#!/usr/bin/env bash
# Verify the distributed files before replaying any computation.
set -euo pipefail
cd -- "$(dirname -- "$0")"
sha256sum --check --quiet MANIFEST.sha256
exec bash scripts/m221/verify.sh
