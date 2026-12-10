#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd -- "$(dirname -- "$0")" && pwd)"
if [ ! -x "$ROOT/cedar" ]; then "$ROOT/build.sh"; fi
exec "$ROOT/cedar" "$@"
