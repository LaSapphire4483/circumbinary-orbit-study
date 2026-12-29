"""Existing evidence only. Re-derive known numerical targets without any new propagation."""
from orbit import *
from itertools import product
from math import fsum,hypot,sqrt
r=Path(os.environ['T'])
def magnitude(z):return hypot(*[float(x)/v for x,v in zip(z,units)])
def rms(z):return sqrt(fsum(v*v for v in z)/len(z))
rows=[];signed=[]
for n in G:
    vals={}
    for seed in ['C128','N96']:
        with load(r/f'codex/data/Y_{seed}_{n}.npz') as f,load(r/f'neon/data/b_states/b16_Y_{seed}_fut{n}.npz') as q0:
            assert bits(f['state'][0],q0['planet_edges'][0])
            a=f['dense'][200:240]-q0['planet_dense'][200:240]
            vals[seed]=np.array([magnitude(x)for x in a.reshape(-1,4)]).reshape(2,20,256)
    for i in range(2):
        for m in (1,64,256):
            c,b=[v[i,:,256//m-1::256//m].flatten()for v in vals.values()]
            rows.append(dict(n=n,start=1700+20*i,stop=1720+20*i,m=m,c_rms=rms(c),n_rms=rms(b),rms_ratio=rms(c)/rms(b),
                c_end=c[-1],n_end=b[-1],end_ratio=c[-1]/b[-1],median_ratio=np.median(c)/np.median(b)))
    for arm,power in product('YD',[7,8]):
        with load(r/f'codex/supplement/pair_{arm}_{n}_{power}.npz') as f,load(r/f'codex/data/{arm}_C128_{n}.npz') as g:
            e=f['edges'];assert len(e)==21 and not f['stats'][:,:,1].any()
            center=g['state'][20]
            for j,label in [(0,'position'),(2,'momentum')]:
                x0=magnitude(e[0,j]-e[0,j+1]);xt=magnitude(e[20,j]-e[20,j+1])
                midpoint=magnitude((e[20,j]-center)+(e[20,j+1]-center))/xt
                signed.append(dict(arm=arm,n=n,power=power,direction=label,gain=xt/x0,mid=midpoint))
a=tab('archive_windows',rows);b=tab('archive_pairs',signed)
orig=pd.read_csv(r/'follow-up/ratios.csv')
for row in a.itertuples():
    t0=orig[(orig.n==row.n)&(orig.start==row.start)].iloc[0]
    assert abs(t0['rms_edge' if row.m==1 else 'rms'+str(row.m)]-row.rms_ratio)<1.e-12
    assert abs(t0.ratio_end-row.end_ratio)<1.e-12
p=b[b.direction=='momentum'];assert p.mid.max()<.1 and p[p.arm=='Y'].gain.max()<p[p.arm=='D'].gain.min()
assert b[b.direction=='position'].mid.max()>.1
print('Stage 16 windows, radial momentum counterexample and positional limit independently rescored')
