set -eu
# Resolve the original relative includes against the released sibling directories.
gcc -std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror -shared -fPIC -I"$U/neon/src" "$N/src/rk8_s20.c" -lm -o "$W/kernel.so"
(cd "$P";bash build.sh)
