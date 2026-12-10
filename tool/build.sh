#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd -- "$(dirname -- "$0")" && pwd)"
g++ -O3 -DNDEBUG -std=c++17 -pthread "$ROOT/cedar.cpp" -o "$ROOT/cedar"
