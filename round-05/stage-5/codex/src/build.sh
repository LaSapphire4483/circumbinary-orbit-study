set -eu
gcc -O3 -march=native -fno-math-errno -ffp-contract=off -fPIC -shared src/deviation.c -o src/dev.so -lm
