set -euo pipefail
mkdir -p "$S/round-05/stage-8/neon/src" "$S/round-05/stage-12/shared" "$L/lib"
cp "$EP12"/*.h "$S/round-05/stage-12/shared/"
cp "$F/stage-8/neon/src/hansen_s8_L20.h" "$S/round-05/stage-8/neon/src/"
for i in stage-15/cross-review/base.py stage-15/cross-review/replay.py stage-8/neon/src/hansen_s8_L20.h;do
    git -C "$R" show "$U:round-05/$i" |cmp - "$F/$i"
done
cp "$F/stage-15/cross-review"/{base,replay}.py "$L/lib/"
sh "$EP12/compile.sh" -shared -fPIC -I"$EP12" "$C/src/lanes.c" -o "$L/ck.so"
cat > "$L/neon.c" <<'END'
#define run_cont_rk8_s18 run_cont_rk8_s15b
#include "rk8_s18.c"
double eval_harm_s15b_d(double x,double y,double u,double v,double s,double b,int k,double dw,double *g){
   return eval_Hk_grad_d(x,y,u,v,s,b,k,dw,NULL,NULL,g);
}
END
sh "$EP12/compile.sh" -shared -fPIC -I"$N/src" "$L/neon.c" -o "$L/nk.so"
for path in "$EP12" "$EP15" "$F/stage-15/codex" "$P17/shared" "$F/stage-16/codex";do (cd "$path";sha256sum -c --quiet MANIFEST.sha256);done
(cd "$R";sha256sum --quiet -c round-05/stage-16/neon/seal_final.txt)
(cd "$R/round-05/stage-18/shared";sha256sum --quiet -c MANIFEST.sha256;python design.py)
for f in "$H"/*;do cmp "$f" "$R/round-05/stage-18/shared/$(basename "$f")";done
for i in 12 15;do if [ "$i" = 12 ];then d=$CACHE12;m=$EP12;else d=$CACHE15;m=$EP15;fi
(cd "$d";sha256sum --quiet -c "$m/cells.sha256";wc -l "$m/cells.sha256")
done
python -c 'from inputs18 import *;testprobes();print("Seams and probes OK")'
