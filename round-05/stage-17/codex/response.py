"""Directional finite differences in inertial scaled coordinates. Endpoints are primary."""
from score import *
from kepler import clouds
import itertools
coord=['x','y','px','py']
amp=(1.e-8,1.e-7)
model='Y'
def norm(a):return np.linalg.norm(a,axis=-1)
def safe(a,b):
    with np.errstate(invalid='ignore',divide='ignore'):return np.where(b>0,a/b,np.nan)
def get_raw():
    d={}
    for r in rows:
        if int(r['start'])!=1720:continue
        with load('data/'+r['id']+'.npz') as f:
            dat=f['dense'][:20];x=f['state'][0]
            assert bits(x,readinput(r))
            d[r['study'],int(r['offset'])//32,int(r['steps_per_segment'])]=np.vstack([x,dat.reshape(-1,4)])
    return d
def reader():
    meta=list(csv.DictReader(open('inputs/perturbed.csv')))
    assert len(meta)==64
    return {(int(r['base_offset'])//32,r['axis'],float(r['epsilon']),int(r['sign'])):int(r['offset'])//32 for r in meta}
def run():
    meta=reader();d=get_raw();kep=clouds()
    axes=[];matrix=[];rows0=[];dense=[]
    for n in G+[0]:
        def read0(study,idx):
            if n:return d[study,idx,n]
            return kep[idx+(4 if study=='B2' else 0)]
        for hist,base in [('C128',0),('N96',2)]:
            c=read0('B1',base);b=read0('B1',base+1)
            delta=(c[0]-b[0])/units;l0=norm(delta);v=delta/l0
            assert l0>0
            for idx,eps in itertools.product((base,base+1),amp):
                src='CN'[idx-base];ref=read0('B1',idx)
                signed=[(read0('B2',meta[idx,axis,eps,-1]),read0('B2',meta[idx,axis,eps,1])) for axis in coord]
                length=min([len(c),len(b)]+[len(x) for pair in signed for x in pair])
                times=1720+np.arange(length)/(256 if n else 1);ie=np.arange(0,length,256 if n else 1)
                cols=[];mid=[];signal=[]
                key=dict(model='Y' if n else 'Kepler',seed=hist,source=src,n=n,eps=eps)
                for k,(minus,plus) in enumerate(signed):
                    yp=plus[:length];ym=minus[:length]
                    gap=(yp-ym)/units;step=gap[0,k]
                    assert step>0 and np.count_nonzero(gap[0])==1 and abs(step/(2*eps)-1)<5.e-8
                    column=gap/step;cols.append(column)
                    md=norm(((yp-ref[:length])+(ym-ref[:length]))/units);den=norm(gap)
                    rat=safe(md,den);mid.append(rat);signal.append(den)
                    for j in ie:
                        axes.append(dict(**key,t=times[j],axis=coord[k],actual=float(step),gain=float(norm(column[j])),gap=float(den[j]),midpoint=float(rat[j])))
                M=np.array(np.stack(cols,axis=2),dtype=float)
                assert np.array_equal(M[0],np.eye(4))
                sv=np.linalg.svd(M,compute_uv=False)
                S=np.linalg.norm(M,axis=(1,2))*.5;w=M@np.asarray(v,dtype=float);G0=norm(w)
                A=safe(G0,S);diff=(c[:length]-b[:length])/units
                pred=M@np.asarray(delta,dtype=float);res=norm(pred-diff);dd=norm(diff)
                rel=safe(res,dd)
                worst=np.max(mid,axis=0);minsig=np.min(signal,axis=0)
                assert np.nanmax(A)<=2.00000000001
                assert np.allclose(S,np.sqrt((sv**2).sum(axis=1))/2,rtol=1.e-12)
                frame=pd.DataFrame(dict(**key,t=times,S=S,G=G0,A=A,sigma=sv[:,0],mid=worst.astype(float),min_signal=minsig.astype(float),
                      initial=float(l0),actual_d=dd.astype(float),actual_gain=(dd/l0).astype(float),abs_res=res.astype(float),rel_res=rel.astype(float)))
                if n:dense.append(frame[['seed','source','n','eps','t','S','G','A','sigma','mid','rel_res']])
                rows0.append(frame.iloc[ie].copy())
                for j in ie:
                    matrix.append(dict(**key,t=times[j],**{f'M{h}{l}':M[j,h,l] for h in range(4) for l in range(4)},
                        **{'delta'+str(h):float(delta[h]) for h in range(4)},**{'actual'+str(h):float(diff[j,h]) for h in range(4)},
                        **{'pred'+str(h):float(pred[j,h]) for h in range(4)},**{'sigma'+str(h+1):sv[j,h] for h in range(4)}))
    tab('axis_checks',axes);tab('matrices',matrix)
    frame=pd.concat(rows0,ignore_index=True)
    fcols=['model','seed','source','t']
    g=frame.groupby(fcols)
    for col in ['S','G']:
        frame[col+'_spread']=g[col].transform('max')/g[col].transform('min')
        for by,key0 in (('eps','grid'),('n','size')):
            g1=frame.groupby(fcols+[by])[col]
            frame[col+'_'+key0]=g1.transform('max')/g1.transform('min')
    frame['cells']=g['G'].transform('size')
    frame['mids_worst']=g['mid'].transform('max')
    frame['resolved']=(frame.cells==np.where(frame.model=='Y',4,2))&(frame.mids_worst<=.1)&(frame.S_spread<=1.10)&(frame.G_spread<=1.10)&(g['min_signal'].transform('min')>1e-12)&(g['actual_d'].transform('min')>1e-12)
    frame['closure']=frame.resolved&(frame.rel_res<=.2)
    frame.to_csv('gains.csv',index=False)
    pd.concat(dense,ignore_index=True).to_csv('dense_gains.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    keys=['model','source','n','eps','t']
    pair=frame[frame.seed=='C128'].merge(frame[frame.seed=='N96'],on=keys,suffixes=('_c','_n'),validate='one_to_one')
    for col in ['S','G','A','sigma','actual_gain']:
        pair[col+'_ratio']=pair[col+'_c']/pair[col+'_n']
    pair['both_resolved']=pair.resolved_c & pair.resolved_n;pair['both_closure']=pair.closure_c & pair.closure_n
    pair['direction_case']=pair.both_closure & pair.S_ratio.between(.8,1.25)&(pair.A_ratio>2)
    assert np.allclose(pair.S_ratio*pair.A_ratio,pair.G_ratio,rtol=1.e-12,equal_nan=True)
    pair.to_csv('paired_gains.csv',index=False)
    pair[pair.t==1740].to_csv('endpoint.csv',index=False)
    print('Directional audit completed',len(frame),'edges,',len(axes),'axial observations')
if __name__=='__main__':run()
