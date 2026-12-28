"""Verify pinned inputs and the two seals without editing the frozen directories."""
from pathlib import Path
import hashlib,zipfile,subprocess as sp,os
A=Path(__file__).resolve().parent; S=A.parent; D=S.parents[1]
R=Path('/workspace/project-r05')
C,N=S/'codex',S/'neon'
B=S.parent/'stage-13';O=S.parent/'stage-12';P=O/'shared'
cache=Path(os.environ.get('CACHE12','/workspace/r12-tmp/cells'))
v='b2c4e25e7f32cb512b95e29a138e7e9526fe22da'
c='f5d842f694be5bd27604ad7acef95875464ff444'
t='1c0b83430a6a802db9f8a3decf2b6d5161495279'
g='4fc7101bf377836184c3b3da185cdf1a8e3dc7d3'
e='000178551c697b1a21dbeb848aca9b652df75955'
def sha(x):return hashlib.sha256(x).hexdigest()
def verify(base,file,all_at=None):
    paths=set()
    for line in file.read_text().splitlines():
        s,p=line.split(None,1); f=(base/p).resolve()
        assert not f.is_symlink() and f.is_relative_to(D) and f not in paths and sha(f.read_bytes())==s
        paths.add(f)
    if all_at:
        assert paths=={p for p in all_at.rglob('*') if p.is_file() and p!=file}
    print(file.relative_to(D),len(paths),'pass',sha(file.read_bytes()))
def git(*args,r=R):
    return sp.check_output(['git','-C',str(r),*map(str,args)])
def main():
    loc=Path('/workspace/r14-private')
    z=Path('/workspace/Codex-R05-Stage14-sealed.zip')
    assert sha(z.read_bytes())=='1d312dd092f32a48cc31a1e32d934bab190eb71fcc78b257bc2ae9c30ced5308'
    with zipfile.ZipFile(z) as f:
        assert f.comment.decode()==c and not f.testzip()
        for n in f.namelist():
            if not n.endswith('/'): assert (D/n).read_bytes()==f.read(n)==git('show',c+':'+n,r=loc)
    print(c,'Codex full archived zip and private tree matched')
    verify(C,C/'MANIFEST.sha256',C)
    for file in ('raw.sha256','inputs.sha256','records/tables.sha256'):verify(C,C/file)
    path=N.relative_to(D)
    chain=git('rev-list','--reverse',t+'..'+v,'--',path).decode().split()
    assert len(chain)==4 and chain[-1]==v
    for rev,mark in zip(chain,('seal_A_prereg.txt','seal_A_final.txt','seal_B_prereg.txt','seal_final.txt')):
        f=N/mark
        assert git('show',rev+':'+str(path/mark))==f.read_bytes()
        for s in f.read_text().splitlines():
            h,p=s.split(None,1);assert p.startswith(str(path)+'/') and sha(git('show',rev+':'+p))==h
        print(rev,mark,'historical pass')
        verify(D,f,N if rev==v else None)
    for r,paths in [(g,[B,O/'neon',O/'codex',S.parent/'stage-8/neon/src/hansen_s8_L20.h',S.parent/'stage-7/neon/data/p2_states/pre1230_own_p09.npz',S.parent/'stage-8/neon/data/p2_states/p2_p09_L20_w11_1000_tol13.npz']),(e,[P]),(t,[D/'TASK-05-14.md',D/'TASK-05-14.en.md'])]:
        for folder in paths:
            for p in ([folder] if folder.is_file() else folder.rglob('*')):
                if p.is_file():
                    raw=p.read_bytes()
                    blob=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
                    assert blob==git('rev-parse',r+':'+str(p.relative_to(D))).decode().strip()
            assert not git('diff','--name-only',r,v,'--',folder.relative_to(D))
        print(r,'published inputs unchanged')
    for a in (B,O):
        verify(D,a/'neon/seal_final.txt',a/'neon')
        for b in (a/'codex',a/'shared'):verify(b,b/'MANIFEST.sha256',b)
    verify(B/'cross-review',B/'cross-review/MANIFEST.sha256',B/'cross-review')
    count=0
    for j,line in enumerate((P/'cells.sha256').read_text().splitlines()):
        h,w=line.split();assert w==f'{1300+j}.cells' and sha((cache/w).read_bytes())==h
        count+=1
    assert count==200
    print(count,'blocks matched')
if __name__=='__main__':main()
