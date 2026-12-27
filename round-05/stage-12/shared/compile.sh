#!/bin/sh
set -eu
cc=${CC:-gcc}
"$cc" -std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra "$@" -lm
