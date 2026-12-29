"""Post hoc use of the original 256-per-segment RMS definition with matched Codex continuation."""
from orbit import *
def check():
    out=[]
    for epoch in [1720,1800]:
        for n in G:
            for first,stop in [(epoch,epoch+20),(epoch,1900),(1800,1900)]:
                if any(r['start']==first and r['stop']==stop and r['epoch']==epoch and r['n']==n for r in out):continue
                val=dict(epoch=epoch,n=n,start=first,stop=stop)
                for seed in ('C128','N96'):
                    def y(src):
                        with load(f'data/{seed}_{epoch}_{src}_base_{n}.npz')as u:return u['dense'][first-epoch:stop-epoch]
                    d=np.linalg.norm((y('C')-y('N'))/units,axis=-1)
                    assert d.shape==(stop-first,256)
                    for grid in (1,64,256):
                        z=d[:,256//grid-1::256//grid]
                        val[seed+'_'+str(grid)]=np.sqrt((z*z).mean())
                for grid in ('1','64','256'):val['ratio_'+grid]=val['C128_'+grid]/val['N96_'+grid]
                out.append(val)
    f=tab('diag/windows',out);print(f[['epoch','n','start','stop','ratio_1','ratio_64','ratio_256']].round(5).to_string(index=False))
if __name__=='__main__':check()
