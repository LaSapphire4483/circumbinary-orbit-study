"""Apply the frozen rules to all complete edge and segment histories."""
from maprun import *
from events import event,contrast,strong
import pandas as pd
from ctypes import c_double as D
class St(ct.Structure):
    _fields_=[(x,D) for x in 'xyuv']
field=ct.CDLL(str(Path('extra/extended.so').resolve())).field
field.argtypes=[St,D,D,I,ct.POINTER(St)];field.restype=D
def kinematic(x,width,idx):
    # The input is a single tracer with three massive bodies.
    q=x.copy()
    if idx<width:return q,0.
    arm=idx//width;coef=[0.,.5,1.,1.1][arm]
    for j,b in enumerate(q):
        if j==0:continue
        r=b[1,:2]-b[0,:2];ac=b[3]-(b[0]+b[1])*.5
        dv=St()
        v=field(St(*ac),r@r,np.arctan2(r[1],r[0]),10 if arm==3 else 11,ct.byref(dv))
        if not np.isfinite(v):return None,np.nan
        b[3,2:]+=(.5 if j==1 else 1.)*coef*np.array([dv.x,dv.y])
    return q,float(np.linalg.norm(q[:,3,2:]-x[:,3,2:],axis=1).max())
def save(x,name):
    a=pd.DataFrame(x)
    a.to_csv('results/'+name+'.csv',index=False)
    return a
rows=[];pairs=[];qc=[];series=[]
for f in sorted(Path('results').glob('p*.npz')):
    d=np.load(f)
    ph,arc,n=[int(d[k]) for k in ('phase','archive','n')]
    w=3 if arc else 1
    source,t=hist(ph,arc)
    q=d['states'];tm=d['edge'];m=d['metrics']
    assert np.array_equal(initial(source[1230]),q[0])
    name=dict(phase=ph,archive=arc,n=n)
    if len(q)<2:continue
    match=abs(q[:,:3+w]-source[1230:1230+len(q)]).max() if arc==n else np.nan
    if arc==n:assert match==0
    b=orb(q[:,1]-q[:,0])[0]
    qc.append(dict(**name,status=str(d['status']),nseg=len(m),matched_error=match,peak_binary_e=max(abs(b)),
        max_step_E=max(abs(d['checks'][:,0])),max_step_L=max(abs(d['checks'][:,1])),
        max_kick_dE=max(abs(d['checks'][:,2])),max_kick_dL=max(abs(d['checks'][:,3])),
        midpoint=float(d['midpoint']),failed=sum(d['failed']!=0),seconds=float(d['seconds'])))
    past=measures(source[:1230])[0]
    edgez,edgea=measures(q)
    te=np.r_[t[:1230],tm]
    ts=np.r_[t[:1230],tm[0],(tm[1:]+tm[:-1])/2]
    smooth=m[:,:,0]+1j*m[:,:,1]
    local=[]
    arms=['direct','half','off','sham']
    for j in range(4*w):
        info=dict(**name,member=['ref','plus','minus'][j%w],arm=arms[j//w])
        k=int(d['last'][j]-1230)
        z=np.r_[past[:,j%w],edgez[:k+1,j]]
        s=np.r_[z[:1231],smooth[:k,j]]
        raw,amp0,peak=event(z,te[:len(z)])
        sm,_,ps=event(s,ts[:len(s)])
        valid=(amp0<140 and (np.isnan(raw) or raw>tm[0]))
        cur,vm=kinematic(q[:k+1,[0,1,2,3+j]],w,j)
        if cur is None:kin=np.nan
        else:kin=event(np.r_[z[:1230],measures(cur)[0][:,0]],te[:len(z)])[0]
        first=min(k,28)
        if first>2:
            rot=smooth[:first]
            r0=np.polyfit(ts[1231:1231+first],np.unwrap(np.angle(rot[:,[j,j%w]]),axis=0),1)[0]
            pre=(r0[0]-r0[1])/cal['n_out']*100
            da=(m[:first,j,2].mean()/m[:first,j%w,2].mean()-1)*100
        else:pre=da=np.nan
        item=dict(**info,valid=valid,reference_amplitude=amp0,cut=tm[k],complete=k==270,fail=int(d['failed'][j]),
            raw=raw,smooth=sm,velocity=kin,velocity_checked=cur is not None,correction=vm,
            peak_outer=peak,smooth_peak=ps,peak_e=max(m[:k,j,3],default=np.nan),
            final_e=abs(z[-1]),final_smooth=abs(s[-1]),pre_pct=pre,da_pct=da)
        rows.append(item);local.append(item)
        for i in range(0,k+1):
            series.append(dict(**info,t=tm[i],x=edgez[i,j].real,y=edgez[i,j].imag,a=edgea[i,j],smooth_x=(s[1230+i].real if i else np.nan),smooth_y=(s[1230+i].imag if i else np.nan)))
    for j in range(w):
        base,half,off,sham=local[j::w]
        cut=min(base['cut'],off['cut'])
        out=dict(**name,member=base['member'],eligible=base['valid'],cut=cut,complete=base['complete'] and off['complete'],base=base['raw'],off=off['raw'],half=half['raw'],sham=sham['raw'])
        kk=round(cut/H)-1230
        for mode in ['raw','smooth','velocity']:
            last=cut if mode!='smooth' or kk==0 else (tm[kk-1]+tm[kk])/2
            kind,x=contrast(base[mode],off[mode],last)
            eligible=base['valid'] and (mode!='velocity' or off['velocity_checked'])
            if not eligible:kind,x='excluded',np.nan
            out[mode+'_kind']=kind;out[mode+'_delay']=x;out[mode+'_strong']=strong(kind,x)
        out['strong']=out['raw_strong'] and out['smooth_strong'] and out['complete']
        out['specific']=out['strong'] and sham['complete'] and np.isfinite(out['sham']) and abs(out['sham']-out['base'])<out['raw_delay']
        pairs.append(out)
r=save(rows,'events');p=save(pairs,'pairs');c=save(qc,'checks')
save(series,'track')
print('jobs, seconds sum',len(c),round(c.seconds.sum(),2),'guards',c.failed.sum())
print('maxima',c[['peak_binary_e','max_step_E','max_step_L','midpoint']].max().to_dict())
print('eligible refs')
print(p.query('member=="ref"')[['phase','archive','n','eligible','complete','base','off','half','sham','raw_kind','raw_delay','strong','specific']].round(1).to_string(index=False))
print('class disagreements raw vs smoothed',sum(r.raw.isna()!=r.smooth.isna()),'vs velocity',sum(r.velocity_checked&(r.raw.isna()!=r.velocity.isna())))
print('max early drift',r.pre_pct.abs().max(),r.da_pct.abs().max())
print('max event time difference',abs(r.raw-r.smooth).max(),abs(r.raw-r.velocity).max())
print('primary')
print(p[p.archive>0].groupby(['phase','member']).agg({'eligible':'sum','complete':'sum','strong':'sum','specific':'sum','off':'count','half':'count','sham':'count','base':'count'}))
