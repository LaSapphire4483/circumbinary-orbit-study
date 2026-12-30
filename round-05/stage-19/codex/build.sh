#!/usr/bin/env bash
set -euo pipefail
g++ -std=c++17 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -shared -fPIC -I"$R/round-05/stage-12/shared" -I"$R/round-05/stage-18/codex/src" tangent.cpp -o "$WORK19/tangent.so"
