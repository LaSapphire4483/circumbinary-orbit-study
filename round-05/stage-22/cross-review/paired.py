"""Match archives before any comparison. Use the same Codex observer on both sets of raw matrices and direct columns."""
import io,contextlib,os,sys
from pathlib import Path
CD,ND,PRE,OD,WD,SHARED,ROOT=[Path(os.environ[k]) for k in ('C','N','N21','O','W','E','R')]
os.environ['P']=os.environ['U']
sys.path.insert(0,str(CD))
import controls as ctls,score,roots
from controls import read,save,ab,point,windows,inputs,spec,units,same,sha,norm,np,pd
def hashfields(data):
    x=read('native.csv')
    out=[]
    for r in x[x.stage==22].itertuples():
        with np.load(io.BytesIO(data[r.run]),allow_pickle=False) as a:
            for field in ('y_edges','M_edges','D_edges','y_dense','M_dense','D_dense','seg_audit'):
                assert getattr(r,field)==sha(a[field].tobytes()),(field,r.run)
        out.append(r.run)
    print(len(out),'Stage 22 kernel reruns, 7 fields each identical')
    assert len(x[x.stage==21])==6 and len(out)==12
def hydrate(data):
    out=[];db={'C':{},'N':{}}
    log=read(ND/'data/b_runlog.csv').set_index('run')
    old=read(ND/'data/b_old_start_bitwise_refs.csv').set_index('run')
    os.chdir(CD)
    try:
        inputs();jj=ctls.jobs22()
        assert set(log.index)==set(data)=={j['run'] for j in jj.values()}
        for (tag,arm,n),job in jj.items():
            name=job['run'];row=log.loc[name]; x=point(tag)
            assert sha(data[name])==row.npz_sha256 and int(job['rc'])==row.guard_reason==0 and row.total_steps==int(job['steps'])==20*n
            assert row.peak_e<=.44 and float(job['emax'])<=.44 and row.peak_bin_ratio<=.21 and float(job['hmax'])<=.21
            y,m,d=db['C'][tag,arm,n]=ctls.records(job)
            with np.load(io.BytesIO(data[name]),allow_pickle=False) as a:
                r={k:a[k] for k in a.files}
            for k in ('id','run','n','reference','arm','remove'):assert str(r[k])==job[k],(k,name)
            for k in ('alpha_hex','beta_hex','tick','history','provider','center'):assert str(r[k])==spec[tag][k],(k,name)
            assert str(r['start_sha256'])==spec[tag]['sha256']
            assert int(r['total_guards'])==int(r['guard_reason'])==0 and int(r['completed_segs'])==20 and int(r['total_steps'])==20*n
            audit=r['seg_audit'];assert (audit[:,4]==n).all()
            assert np.allclose([np.sqrt(audit[:,0].max()),audit[:,1].max(),audit[:,2].min(),audit[:,3].max()],[row.peak_e,row.peak_bin_ratio,row.min_a,row.max_a],atol=1e-14,rtol=0) and 0<row.min_a<row.max_a<5
            def stitch(k):
                e=r[k+'_edges'];a=r[k+'_dense']
                assert a.shape[:2]==(20,256) and same(a[:,-1],e[1:]) and np.isfinite(a).all()
                return np.vstack([e[:1],a.reshape((-1,)+a.shape[2:])])
            z,M,D=db['N'][tag,arm,n]=tuple(stitch(k) for k in ['y','M','D'])
            assert same(z[0],x[0]) and same(y[0],x[0]) and same(M[0],np.eye(4)) and same(m[0],np.eye(4))
            assert max(abs(D[0]-x[4:]).max(),abs(d[0]-x[4:]).max())<3e-16
            refbits={};ref=job['reference']
            if ref:
                oo=old.loc[name];path=ROOT/oo.old_file if 'stage-20' in oo.old_file else PRE/f'data/runs/{ref}.npz'
                assert sha(path.read_bytes())==oo.old_file_sha256
                with np.load(path) as a:
                    for field,arr,key in [('y',z[1:],'y'),('M',M[1:],'M'),('xi',D[1:,0],'DT')]:
                        diff=np.count_nonzero(arr.view('u8')!=a[field+'_dense'].reshape(arr.shape).view('u8'))
                        assert diff==oo[key+'_diff_bits']
                        refbits[key+'_changed']=diff
            def frac(a,b):return np.linalg.norm((a-b).reshape(len(a),-1),axis=1)/np.linalg.norm(b.reshape(len(b),-1),axis=1)
            row=dict(run=name,id=tag,n=n,remove=arm,steps_each=n*20,samples=len(z),valid_to=1740,ref=ref,C_identical=int(job['exact'])if ref else None,N_identical=int(not any(refbits.values()))if ref else None,**refbits)
            for key,arr in [('y',norm((z-y)/units)),('M',frac(M,m))]+[(k,frac(D[:,i],d[:,i])) for i,k in enumerate('TWJF')]:
                row[key+'_max']=arr.max();row[key+'_at']=1720+arr.argmax()/256;row[key+'_1740']=arr[-1]
            out.append(row)
    finally:os.chdir(OD)
    tab=save('B_raw_pairs',out)
    print('compared',tab.steps_each.sum(),tab.samples.sum(),tab[['C_identical','N_identical']].sum().values,tab.filter(regex='_max$').max().to_dict())
    return db
def common(db):
    for label in ['C','N']:
        path=WD/label;path.mkdir(exist_ok=True);os.chdir(path)
        try:
            score.jobs22=lambda:{k:k for k in db[label]};score.records=lambda key:db[label][key]
            obs,q=score.score();h=score.combine(obs)
            print(label,len(obs),len(h),q[['condition','sym','colmax']].max().to_dict(),flush=True)
            if label=='C':
                for name in ('observations','contrast','flags','factorial','quality'):
                    assert (path/(name+'.csv')).read_bytes()==(CD/(name+'.csv')).read_bytes(),name
            with open('roots.log','w')as log,contextlib.redirect_stdout(log):roots.solve()
            if label=='C':assert (path/'boundaries.csv').read_bytes()==(CD/'boundaries.csv').read_bytes()
        finally:os.chdir(OD)
