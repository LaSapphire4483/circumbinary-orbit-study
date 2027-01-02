from run import *
def records(j):
    path=Path('raw')/(j['run']+'.npz')
    assert sha(path.read_bytes())==j['file']
    with np.load(path) as a:
        tab=a['samples']
        if int(j['exact']):
            tab=np.concatenate((old(j['reference'])[:len(tab)],tab),axis=2)
        audit=a['audit'];s=a['initial']
        assert same(s,initial22(j['id'])) and int(j['stop'])==1720+len(tab)
        assert a['rc']==int(j['rc']) and int(audit[:,4].sum())==int(j['steps'])
        assert sha(tab.tobytes())==j['samples'] and np.isfinite(tab).all()
        x=np.concatenate((s[None],tab.reshape(-1,9,4)))
    M=(x[:,1:5]/units).transpose(0,2,1)
    d=x[:,5:]/units
    return x[:,0].copy(),M,d
def rms(a):return np.linalg.norm(a)/np.sqrt(len(a))
def rel(a,b):return np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-80)
def sig(x,y):
    if not np.isfinite(x+y) or not (x*y>0 and abs(y)>max(1e-6,5*abs(x-y))):return 0
    return int(np.sign(y))
def jobs22():
    rows=list(csv.DictReader(open('runs.csv')))
    assert len(rows)==len(jobs) and {k['run'] for k in rows}=={k['run']for k in jobs}
    for j in jobs:
        r=next(t for t in rows if t['run']==j['run'])
        assert all(r[k]==v for k,v in j.items())
    return {(r['id'],int(r['remove']),int(r['n'])):r for r in rows}
if __name__=='__main__':
    a=jobs22()
    for j in a.values():records(j)
    print('Verified all raw states, 8 columns and historical components')
