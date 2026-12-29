"""Re-derive the two short experiments and two long continuations on identical clocks."""
from measurements import *
def timings(a,side,n,theta,vel):
    outputs=[];stop=1299+len(theta)
    assert stop==(1500 if a in 'FX' else 1900)
    for label,x,off in [('raw',theta,0),('velocity',vel,0),('median',np.median(np.lib.stride_tricks.sliding_window_view(theta,3),axis=1),1),('persistent',theta[:-2].copy(),0)]:
        if label=='persistent':
            hit=np.lib.stride_tricks.sliding_window_view(abs(theta)>180,3).all(axis=1)
            raw=x.copy();x[~hit]=0
        else:raw=x
        ent,bk=crossings(x);j=1300+off
        r=dict(team=side,arm=a,n=n,clock=label,cut=j+len(x)-1,T=j+ent[0] if len(ent) else -1,sign=int(np.sign(x[ent[0]]))if len(ent) else 0,entries=' '.join(map(str,ent+j)),returns=' '.join(map(str,bk+j)),n_returns=len(bk),peak=max(abs(raw)),peak_edge=j+np.argmax(abs(raw)),last=raw[-1])
        outputs.append(r)
    return outputs
def fft(y,u,v):
    z=y[v:-v]-u
    z-=z.mean()
    w=np.hanning(len(z));amp=2*abs(np.fft.rfft(z*w))/w.sum();freq=np.fft.rfftfreq(len(z),d=H/32000);peaks=[]
    for i in np.argsort(amp)[::-1]:
        f=freq[i]
        if i and all(abs(f-r['freq'])>.08*max(f,r['freq']) for r in peaks):
            peaks.append(dict(rank=len(peaks)+1,freq=f,days=365.25/f,amp=amp[i],rms=z.std(),df=freq[1]))
            if len(peaks)==3:break
    return peaks
def score():
    ev=[];dur=[];rows=[];hashes=[];clock=[];spectra=[];bounds=[];motion=[];offset=[]
    for a,side,n in runs():
        s,l,m=spec[a];ini=s-1300;key=dict(team=side,arm=a,n=n)
        t,x,c,v,safe=armdata(a,side,n,False)
        e,d=get(a,side,n);o,od=get(a,side,n,True)
        assert equal(e[0],o[ini])
        if a in 'FX':
            assert equal(e,o[ini:ini+l+1]) and equal(d[:,m//64-1::m//64],od[ini:ini+l])
        hashes.append(dict(**key,start=s,end=s+l,steps=n*l,rate=m,anchors_ok=True,old_64_bitwise=True if a in 'FX'else 'n/a',initial_e=c[1][0],end_e=c[1][-1],end_a=c[2][-1],**safe))
        arch=load(L/f'old-{side}-{a}-{n}.npz')
        data={'t':t,'e':c[1],'a':c[2]};merged={}
        for tag,ab in [('canonical',c),('velocity',v)]:
            r,ec,ax,h=ab
            timing=arch[tag]
            # Derive boundary winding without taking any dense samples between boundaries.
            rawedge=unwrap(r[::m],timing[ini])
            series=unwrap(r,timing[ini])
            if a in 'FX':
                assert max(abs(rawedge-timing[ini:ini+l+1]))<1e-6
                merged[tag]=timing
            else:merged[tag]=np.r_[timing,rawedge[1:]]
            data[tag]=series;data['edge_'+tag]=merged[tag]
            wind=max(abs(rawedge-series[::m]))
            assert wind<1e-6
            for rate in ([64,2000,8000,16000,32000]if a in 'FX' else [64,256]):
                stride=m//rate
                tt=t[::stride]
                y=unwrap(r[::stride],timing[ini])
                com=max(abs(rawedge-y[::rate]));assert com<1e-6 and max(abs(y-series[::stride]))<1e-6
                for width in ([0,1,5]if a in 'FX' and rate>=2000 else [0]):
                    hx=int(np.floor(.5*width*P0*rate/H));w=2*hx+1
                    filt=smooth(y,w)
                    u=tt[hx:hx+len(filt)]
                    k=dict(**key,obs=tag,rate=rate,width=width)
                    sr=measure(u,filt,k,ev,dur)
                    slope=lambda xx,yy: np.polyfit((xx-xx[0])*H,yy,1)[0]
                    sr.update(points=w,max_wind=com,initial=u[0],raw_window=(y[-1]-y[0])/(H*l),filtered_net=(filt[-1]-filt[0])/(H*(u[-1]-u[0])),slope_first=slope(u[u<=s+1],filt[u<=s+1]),slope_last=slope(u[u>=s+l-1],filt[u>=s+l-1]))
                    rows.append(sr)
                    if rate==32000 and width==5:
                        for p in fft(y,filt,hx):spectra.append(dict(**key,obs=tag,**p))
                        data['avg5_'+tag]=filt
            if a in 'FX':
                for j in range(1,5):
                    ix=slice((j-1)*m+1,j*m+1)
                    motion.append(dict(**key,obs=tag,leg=s+j-1,e_mean=ec[ix].mean(),e_min=ec[ix].min(),e_max=ec[ix].max(),a_mean=ax[ix].mean(),a_min=ax[ix].min(),a_max=ax[ix].max(),
                           avg_deg=series[ix].mean(),inside=np.mean(abs(series[ix])<=180)))
                for rate in (64,2000,8000,16000,32000):
                    step=m//rate;vals=[]
                    for j in range(step):
                        oo,bb=crossings(series[j::step]);vals.append(len(bb))
                    offset.append(dict(**key,obs=tag,rate=rate,shifts=step,aligned=vals[0],min_returns=min(vals),max_returns=max(vals)))
        clock.extend(timings(a,side,n,merged['canonical'],merged['velocity']))
        for j,(a1,a2) in enumerate(zip(merged['canonical'],merged['velocity'])):
            bounds.append(dict(**key,edge=j+1300,can=a1,vel=a2))
        np.savez(L/f'B-{side}-{a}-{n}.npz',**data)
        print(a,side,n,'OK',flush=True)
    write('B-support',hashes);write('B-events',ev);write('B-visits',dur);write('B-cadence',rows);write('B-spectra',spectra);write('B-boundaries',bounds)
    write('B-motions',motion);write('B-clocks',clock);write('B-offsets',offset)
def effects():
    c=read('B-clocks.csv')
    tab=[]
    for (team,n,clock),g in c.groupby(['team','n','clock']):
        v=g.set_index('arm').loc[list('FXYD')]
        t=v['T'].to_numpy()
        for scope,cut in [('common14',min(v.cut)),('known_FX',min(v.cut[2:]))]:
            for name,w in [('X-F',[-1,1,0,0]),('Y-F',[-1,0,1,0]),('D-X',[0,-1,0,1]),('D-Y',[0,0,-1,1]),('I',[1,-1,-1,1])]:
                bad=(t<0)|(t>cut)
                signs=set(np.array(w)[bad])-{0}
                rel='?' if len(signs)>1 else ('<' if -1 in signs else '>' if 1 in signs else '=')
                x=np.dot(w,np.where(bad,cut,t)) if rel!='?' else np.nan
                tab.append(dict(team=team,n=n,clock=clock,scope=scope,cut=cut,contrast=name,relation=rel,segments=x,yr=x*H))
    write('B-contrasts',tab)
if __name__=='__main__':score();effects()
