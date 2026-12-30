#!/bin/bash
set -eu
for i in 18 19; do
 src="$V/neon/src/rk8_s18.c"; if [ "$i" = 19 ]; then src="$N/src/rk8_var_s19.c"; fi
 gcc -std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -I"$V/neon/src" -shared -fPIC "$src" -lm -o "$WORK19/n$i.so"
done
