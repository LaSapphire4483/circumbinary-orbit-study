import replay as r
if __name__=='__main__':
    with r.tempfile.TemporaryDirectory() as tmp:
        so=tmp+'/neon.so'
        r.subprocess.run(['gcc','-O3','-march=native','-shared','-fPIC',str(r.N/'src/canonical_11to2_v2.c'),'-lm','-o',so],check=True)
        jobs=[(s,'off',1e-13,so) for s in ['coarse','fine'] if not r.Path(f'replays/{s}_off_13.npz').exists()]
        with r.get_context('fork').Pool(2) as pool:pool.map(r.run,jobs)
