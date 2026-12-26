from run import *
libt=C.CDLL(str(Path('src/libtangent.so').resolve()))
libt.tblock.argtypes=[arr,C.c_double,C.c_int,C.c_int]
def tangent(name):
    data=np.load(d/(name+'.npz'))
    n=int(data['n']); f=float(data['factor']); kep=name=='kepler'
    scale=np.array([f,f,f**-.5,f**-.5])
    p=init(kep);p[4:6]=[A,0,0,0];p[6:]=p[3]
    def kick():
        if f!=1:
            center=p[:2].mean(axis=0)
            p[:2]=center+(p[:2]-center)*scale
    limit=float(Path('run.log').read_text().splitlines()[0].split()[1])+720
    assert time.time()<limit-90
    log=np.full((1500,2),np.nan); discrepancy=[]; base=data['states']
    for i in range(1500):
        assert time.time()<limit-5
        kick()
        assert libt.tblock(p,H/n,n,kep)==0
        kick()
        discrepancy.append(abs(p[:4]-base[i+1,:4]).max())
        for j,lag in enumerate([1,4]):
            if (i+1)%lag==0:
                g=np.linalg.norm(p[4+j]/units)
                assert np.isfinite(g) and g>0
                log[i,j]=np.log(g);p[4+j]/=g
    np.savez_compressed(d/('tangent_'+name+'.npz'),logs=log,deviation=discrepancy)
    print(name,max(discrepancy),np.nansum(log,axis=0)/T,flush=True)
if __name__=='__main__':
    print(time.time(),flush=True)
    with Pool(4) as w:w.map(tangent,['kepler','static','coarse','fine'])
    print(time.time(),flush=True)
