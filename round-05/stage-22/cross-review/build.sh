set -euo pipefail
for j in 21 22;do
  src=$N
  if [ "$j" = 21 ];then src=$N21;fi
  gcc -std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror -shared -fPIC -I"$F/stage-19/neon/src" "$src/src/rk8_s$j.c" -lm -o "$W/s$j.so"
done
(export P=$U;cd "$C";bash build.sh)
(cd "$W";python3 "$B/engine.py" > probes.log)
