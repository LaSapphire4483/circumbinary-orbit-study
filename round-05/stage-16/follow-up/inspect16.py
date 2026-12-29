"""Exploratory re-reading of completed Stage 16 only. Run on a disposable copy."""
from pathlib import Path
import numpy as np, hashlib, sys, csv
from itertools import product
import pandas as pd
import os
S=Path(os.getenv('S','/workspace/stage16-review/snapshot/round-05/stage-16'))
Q=Path(os.getenv('Q','/workspace/stage16-review/review'))
def sha(x):return hashlib.sha256(x).hexdigest()
scale=np.array([.3,.3,2*np.pi/np.sqrt(.3),2*np.pi/np.sqrt(.3)])
def verify(man):
    return {s.split(maxsplit=1)[1].removeprefix('./'):s.split()[0] for s in man.read_text().splitlines() if s.strip()}
nc=verify(S/'neon/seal_final.txt');cc=verify(S/'codex/MANIFEST.sha256')
qc=verify(Q/'MANIFEST.sha256')
def source(team,arm,seed,n):
    if team=='C':
        f=S/f'codex/data/{arm}_{seed}_{n}.npz'
        h=cc[str(f.relative_to(S/'codex'))]
    else:
        f=S/f'neon/data/b_states/b16_{arm}_{seed}_fut{n}.npz'
        h=nc[str(f.relative_to(S.parents[1]))]
    assert sha(f.read_bytes())==h
    with np.load(f,allow_pickle=False) as z:
        if team=='C':
            x,y=z['state'],z['dense']
            assert int(z['n'])==n and int(z['stop'])==1900 and not z['stats'][:,1].any()
        else:
            x,y=z['planet_edges'],z['planet_dense']
            assert int(z['fut_steps'])==n and int(z['stop_seg'])==1900 and not z['total_guards']
        assert str(z['arm'])==arm and str(z['seed'])==seed and not z['timeout']
        assert x.shape==(401,4) and y.shape==(400,256,4) and x.dtype==np.dtype('<f8')
        assert x[1:].tobytes()==y[:,-1].tobytes()
    return x,y,h,str(f.relative_to(S))
def rms(a):return np.sqrt(np.mean(a*a))
def save(name,rows):
    t=pd.DataFrame(rows)
    t.to_csv(name+'.csv',index=False)
    return t
def main():
    for s in ['traces','matched']:assert sha((Q/f'{s}.csv').read_bytes())==qc[s+'.csv']
    traces=pd.read_csv(Q/'traces.csv',float_precision='round_trip')
    peaks=pd.read_csv(Q/'matched.csv',float_precision='round_trip')
    all_rows=[];periods=[];payload={};size=0
    for arm,seed,n in product('YD',('C96','C128','N96','N128'),(96000,128000)):
        a,b=[source(team,arm,seed,n)for team in 'CN']
        size+=2
        assert a[0][0].tobytes()==b[0][0].tobytes()
        if arm=='Y' and seed in ('C128','N96') and n==128000:
            for t,team in product((1720,1800),'CN'):
                x,y,h,origin=a if team=='C' else b
                state=x[t-1500]
                assert state.tobytes()==y[t-1501,-1].tobytes()
                payload[t,seed,team]=(state.copy(),origin,h)
        de=(a[0]-b[0])/scale;df=(a[1]-b[1])/scale
        gap=np.linalg.norm(de,axis=1)
        dense=np.linalg.norm(df,axis=2)
        assert np.array_equal(gap[1:],dense[:,-1])
        assert np.allclose(gap,np.hypot(np.hypot(*de[:,:2].T),np.hypot(*de[:,2:].T)),rtol=1e-14,atol=0)
        angle=traces.query('arm==@arm and seed==@seed and n==@n').sort_values('t')
        old=peaks.query('arm==@arm and seed==@seed and future==@n').iloc[0]
        assert np.array_equal(angle.t,np.arange(1500,1901))
        assert abs(gap.max()-old.distance)<1e-14 and abs(angle.gap.abs().max()-old['can'])<1e-11
        key=dict(arm=arm,seed=seed,steps=n)
        for j in range(401):
            all_rows.append(dict(**key,edge=1500+j,d=gap[j],dr=np.linalg.norm(de[j,:2]),dp=np.linalg.norm(de[j,2:]),angle_deg=abs(angle.gap.iat[j])))
        for i in range(0,400,20):
            block=dense[i:i+20]
            periods.append(dict(**key,start=i+1500,stop=i+1520,initial=gap[i],final=gap[i+20],rms_edge=rms(gap[i+1:i+21]),rms64=rms(block[:,3::4]),rms256=rms(block),median256=np.median(block),max256=block.max()))
    edges=save('paired_edges',all_rows);windows=save('blocks',periods)
    ports=[];block=bytearray()
    for t,seed,team in product((1720,1800),('C128','N96'),'CN'):
        state,origin,h=payload[t,seed,team];raw=state.tobytes()
        ports.append(dict(arm='Y',edge=t,seed=seed,through_edge_solver=team,steps_since_1500=128000,offset=len(block),
                    x=state[0].hex(),y=state[1].hex(),px=state[2].hex(),py=state[3].hex(),row_sha256=sha(raw),origin=origin,file_sha256=h))
        block.extend(raw)
    assert len(block)==256 and len({r['row_sha256'] for r in ports})==8
    Path('starts.bin').write_bytes(block);save('starts',ports)
    df=windows.query('arm=="Y" and seed in ["C128","N96"]').set_index(['seed','steps','start'])
    sub=[]
    for n,i in product([96000,128000],range(1500,1900,20)):
        c=df.loc['C128',n,i];z=df.loc['N96',n,i]
        sub.append(dict(n=n,start=i,stop=i+20,C_start=c.initial,N_start=z.initial,C_end=c.final,N_end=z.final,
                        ratio_end=c.final/z.final,rms_edge=c.rms_edge/z.rms_edge,rms64=c.rms64/z.rms64,rms256=c.rms256/z.rms256,median256=c.median256/z.median256))
    u=save('ratios',sub)
    print('Original archives',size,'matched pairs',len(edges)//401,'block comparisons',len(windows))
    print('Handoff sha256',sha(block))
    print(u.query('n==128000 and 1680<=start<=1780').round({'ratio_end':3,'rms_edge':3,'rms64':3,'rms256':3,'median256':3}).to_string(index=False))
    print(u.query('start==1720')[['n','ratio_end','rms_edge','rms64','rms256','median256']].to_string(index=False))
if __name__=='__main__':main()
