"""Finite perturbations, preregistered in supplement/design.md. Run from codex/."""
from driver import *
base=Path('supplement')
units=np.array([.3,.3,2*np.pi/np.sqrt(.3),2*np.pi/np.sqrt(.3)])
def initial(arm,power):
    bg=np.fromfile(Z/'anchors.bin',dtype='<f8',count=24).reshape(3,4,2)[:,:,0]
    mid=read(arm)[1]
    r=mid[:2]-.5*(bg[0,:2]+bg[1,:2])
    direction=r/np.linalg.norm(r)
    d=np.zeros((2,4));d[0,:2]=d[1,2:]=direction
    return mid+np.repeat(d,2,axis=0)*np.array([1,-1,1,-1])[:,None]*10.**(-power)*units
def run():
    so=library();tic=time.monotonic()
    for power in [8,7]:
        for n in G:
            for arm in 'YD':
                p=initial(arm,power);edges=[p.copy()];stats=[];used=[]
                expire=False
                for j in range(20):
                    if time.monotonic()-tic>=1200:
                        expire=True;break
                    g=grid(1500+j)
                    # Identical arithmetic, only the right edge is retained.
                    y,r=segment(so,g,n,arm,p,1);stats.append(r);used.append(hashes[1500+j])
                    if np.any(r[:,1]):break
                    edges.append(p.copy())
                with (base/f'pair_{arm}_{n}_{power}.npz').open('xb') as f:
                    np.savez_compressed(f,arm=arm,n=n,power=power,edges=edges,stats=np.asarray(stats).reshape(-1,4,3),back=used,timeout=expire)
                print(arm,n,power,'finished',round(time.monotonic()-tic,2),flush=True)
if __name__=='__main__':run()
