from driver import *
def probes():
    so=library()
    for root0,total in [(P,336),(Z,528)]:
        subprocess.run(['sha256sum','--quiet','-c','MANIFEST.sha256'],cwd=root0,check=True)
        last=None
        for j,(seg,n,i,fr,*target) in enumerate(list(csv.reader((root0/'probes.csv').open()))[1:]):
            if last!=seg:g=grid(int(seg));last=seg
            u=np.empty(12);so.probe12(g.ctypes.data,int(i),float(fr),int(n),u.ctypes.data)
            assert u.tobytes()==np.array(list(map(float.fromhex,target))).tobytes()
        assert j+1==total
        print(total,'probes exact',total*12,flush=True)
    for f in ('anchors.bin','finer.bin'):
        assert (P/f).read_bytes()[-192:]==(Z/f).read_bytes()[:192]
