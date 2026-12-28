"""Verify the pre-existing Stage 12 planet handoffs. Only 1301 is shared."""
from pathlib import Path
import csv,hashlib,io,struct,sys
import numpy as np

D=Path(__file__).resolve().parent
S=D.parents[1]/'stage-12'
ROOT=S.parents[1]
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def manifest(base,file,expected):
    assert digest(file)==expected,file
    return {(base/key).resolve():sha for sha,key in (line.split(None,1) for line in file.read_text().splitlines())}
def make():
    seals=manifest(S/'codex',S/'codex/MANIFEST.sha256','074e2059f3e110ee93ab1764d2511072f5deb3175ed69f3ab2aae7c90f20f6d8')
    seals.update(manifest(ROOT,S/'neon/seal_final.txt','786d8d93daa20db3ee4514e6e2418fed00b170853bef89e1d146816ed345801d'))
    buf=io.StringIO();w=csv.writer(buf,lineterminator='\n')
    w.writerow(['id','n','source','addition','edge','x','y','px','py','sha256_le4d','file','sha256_file'])
    binary=bytearray()
    initial=None
    for n in [96000,128000]:
        for source in ['C','N']:
            for add in ['P','K']:
                mode='ord' if add=='P' else 'kahan'
                p=S/(f'codex/data/{add}_{n}.npz' if source=='C' else f'neon/data/b_states/b_w10_rk8_d_{mode}_epdbl_{n}.npz')
                sha=digest(p)
                assert seals[p]==sha,p
                with np.load(p,allow_pickle=False) as z:
                    if source=='C':
                        assert int(z['n'])==n and str(z['name'])==add and not z['state'][:2,:,1].any()
                        assert tuple(z['records'][0,:2])==(n,0)
                        k=z['state'][:2,:,0];last=z['dense'][0,-1,:,0]
                    else:
                        assert int(z['n_steps_seg'])==n and int(z['use_kahan'])==int(add=='K')
                        assert str(z['bg_label'])=='ep_double' and str(z['solver'])=='rk8_d'
                        assert float(z['dx0_AU'])==0 and float(z['dw10'])==-1 and z['seg_guards'][0]==0
                        k=z['planet_edges'][:2];last=z['planet_dense'][0,-1]
                assert k.shape==(2,4) and k.dtype==np.dtype('<f8') and np.isfinite(k).all()
                if initial is None:initial=k[0].tobytes()
                assert initial==k[0].tobytes()
                raw=k[1].tobytes();words=[float(x).hex() for x in k[1]]
                assert raw==last.tobytes()==struct.pack('<4d',*map(float.fromhex,words))
                w.writerow([f'{source}{add}_{n}',n,source,add,1301,*words,hashlib.sha256(raw).hexdigest(),p.relative_to(ROOT).as_posix(),sha])
                binary.extend(raw)
    return {'states.csv':buf.getvalue().encode(),'states.bin':bytes(binary)}
if __name__=='__main__':
    for name,content in make().items():
        p=D/name
        if sys.argv[1:]==['--create']:
            with p.open('xb') as f:f.write(content)
        else:
            assert not sys.argv[1:] and p.read_bytes()==content,name
        print(name,len(content),hashlib.sha256(content).hexdigest())
