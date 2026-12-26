"""Post-hoc guard and sampling audit of the coarse 1e-12 late removal."""
import replay as r
from bridge import angles
np=r.np
src=(r.N/'src/canonical_11to2_v2.c').read_text()
def once(old,new):
    global src
    assert src.count(old)==1
    src=src.replace(old,new)
src='long guard_hits=0, rejected_bad=0, samples=0; double recent[30000][17];\n'+src
pat='if (inv_a <= 0.2 || u >= 0.1936) {'
once(pat,pat+' guard_hits++;')
pat='if (!isfinite(err)) {'
once(pat,pat+' rejected_bad++;')
pat='memcpy(y, ynew, (size_t)n_dim * sizeof(double));'
once(pat,pat+'''
            if(samples<30000 && t>=3900.0+samples*0.01){
                recent[samples][0]=t;
                memcpy(&recent[samples][1],y,16*sizeof(double));
                samples++;
            }
''')
here=r.here
orig=np.load(here/'replays/coarse_off_12.npz')
with r.tempfile.TemporaryDirectory() as tmp:
    a=r.Path(tmp)
    (a/'src.c').write_text(src)
    so=tmp+'/guard.so'
    r.subprocess.run(['gcc','-I'+str(r.N/'src'),'-O3','-march=native','-shared','-fPIC',str(a/'src.c'),'-lm','-o',so],check=True)
    lib=r.ct.CDLL(so)
    r.os.chdir(a)
    (a/'replays').mkdir()
    r.run(('coarse','off',1e-12,so))
    repeat=np.load(a/'replays/coarse_off_12.npz')
    same=all(np.array_equal(orig[k],repeat[k]) for k in ('states','ln','time'))
    hits,bad,n=[r.ct.c_long.in_dll(lib,k).value for k in ('guard_hits','rejected_bad','samples')]
    print('same',same,'guard_hits',hits,'nonfinite',bad,'samples',n,flush=True)
    out=np.ctypeslib.as_array((r.ct.c_double*(17*30000)).in_dll(lib,'recent')).reshape(-1,17)[:n].copy()
    r.os.chdir(here)
    np.savez_compressed('guard.npz',same=same,hits=hits,bad=bad,t=out[:,0]+1230*r.H,states=out[:,1:].reshape(-1,4,4))
