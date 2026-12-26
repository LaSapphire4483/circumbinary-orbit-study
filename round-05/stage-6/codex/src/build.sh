set -eu
python3 src/coeff.py
sed 's/#define N 10/#define N 15/' inputs/planar.c > src/planar15.h
gcc -O3 -march=native -fno-math-errno -ffp-contract=off -fPIC -shared src/modify.c -o src/stage.so -lm
