from first import *
from projection import series
def replay():
    lib=loadlib('rk')
    lib.stepper.argtypes=[A,I,D,A,A,A,I];lib.stepper.restype=I
    n=64000;arc=archive(9);p=np.vstack([arc[1381,:3],np.tile(arc[1381,3:],(5,1))])
    saved=np.load('part2/s1381_64000.npz')
    seq=np.empty((4*n,4,4));out=np.empty((n,8,4))
    for i in range(4):
        kick(p,H);rc=lib.stepper(p,n,H/n,C12,B12,out,1)
        assert not rc
        seq[n*i:n*(i+1)]=out[:,:4]
        kick(p,H)
        np.testing.assert_allclose(p[:4],saved['states'][i+1,:4],rtol=0,atol=1e-11)
    return seq
def avg(v,m):
    c=np.r_[0,v.cumsum()]
    return (c[m:]-c[:-m])/m
def main():
    q=replay()
    d=np.linalg.norm(q[:,1,:2]-q[:,0,:2],axis=1)
    e,a=measures(q);a=a[:,0];e=abs(e[:,0])
    data=[];dt=H/64000
    period=.30**1.5
    for stride in [4,1]:
        offset=stride-1
        for smooth in (False,True):
            n=round(period/(dt*stride)) if smooth else 1;n+=1-n%2
            f=lambda v:avg(v[offset::stride],n) if smooth else v[offset::stride]
            aa,ee,dd=map(f,(a,e,d))
            centers={k:dd*(k/2)**(2/3)for k in [10,11,12]}
            for center in (False,True):
                hw={}
                for k in centers:
                    base=centers[k]if center else aa
                    hw[k]=base*np.sqrt(16./3*abs(series(ee,dd/(2*base),k)))
                for k in (10,12):
                    ratio=(hw[k]+hw[11])/abs(centers[11]-centers[k])
                    norm=np.maximum(abs(aa-centers[11])/hw[11],abs(aa-centers[k])/hw[k])
                    peak=ratio.argmax()
                    row=dict(samples_segment=64000//stride,smooth=smooth,window=n,center=center,k=k,count=len(aa),
                             max_ratio=ratio.max(),frac_above=(ratio>1).mean(),joint=(norm<1).sum(),closest=norm.min(),
                             worst_a=aa[peak],e_at_peak=ee[peak],distance_at_peak=norm[peak])
                    data.append(row)
                    if not center and not smooth and stride==4:
                        z=np.load('part2/s1381_64000.npz')['stats'][:4,0]
                        j=6 if k==10 else 14
                        np.testing.assert_allclose(z[:,j].max(),row['max_ratio'],atol=2e-10)
                        assert z[:,j+5].sum()==row['joint']
    tab=pd.DataFrame(data)
    tab.to_csv('part2/geometry.csv',index=False)
    print(tab.round(6).to_string(index=False))
if __name__=='__main__':main()
