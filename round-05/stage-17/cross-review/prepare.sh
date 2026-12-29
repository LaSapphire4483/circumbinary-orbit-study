set -euo pipefail
mkdir -p "$F/stage-8/neon/src" "$L/lib"
h=round-05/stage-8/neon/src/hansen_s8_L20.h
git -C "$R" show "$T:$h" > "$S/$h"
sh "$EP12/compile.sh" -shared -fPIC -I"$EP12" "$C/src/lanes.c" -o "$L/ck.so"
cat > "$L/neon.c" <<'END'
#define run_cont_rk8_s17b run_cont_rk8_s15b
#include "rk8_s17b.c"
double eval_harm_s15b_d(double x,double y,double u,double v,double s,double b,int k,double dw,double *g){
   return eval_Hk_grad_d(x,y,u,v,s,b,k,dw,NULL,NULL,g);
}
END
sh "$EP12/compile.sh" -shared -fPIC -I"$N/src" "$L/neon.c" -o "$L/nk.so"
cp "$F/stage-15/cross-review"/{base,replay}.py "$L/lib/"
(cd "$H";mkdir -p "$L/handoff";cp starts.* design.py "$L/handoff";cd "$L/handoff";python design.py;for f in plan.csv perturbed.csv perturbed.bin;do cmp "$f" "$H/$f";done)
for f in starts.bin starts.csv plan.csv perturbed.bin perturbed.csv;do cmp "$C/inputs/$f" "$H/$f";done
(cd "$S";sha256sum --quiet -c "$C/records/task.sha256")
for i in 12 15;do if [ "$i" = 12 ];then d=$CACHE12;m=$EP12;else d=$CACHE15;m=$EP15;fi
(cd "$d";sha256sum --quiet -c "$m/cells.sha256";wc -l "$m/cells.sha256")
done
sh "$EP12/compile.sh" -shared -fPIC "$N/src/rk8_s17a.c" -o "$L/na.so"
