set -eu
gcc -std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror -shared -fPIC -I"$U/neon/src" "$N/src/rk8_s21.c" -lm -o "$W/s21.so"
gcc -std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror -shared -fPIC "$T/neon/src/rk8_s20.c" -lm -o "$W/kernel.so"
(cd "$P";bash build.sh)
