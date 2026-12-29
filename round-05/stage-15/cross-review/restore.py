import os,subprocess,zipfile,hashlib,stat
from pathlib import Path
e=os.environ
P=Path(e['P'])
def git(*args):return subprocess.check_output(['git','-C',e['R'],*args])
assert hashlib.sha256(Path(e['Z']).read_bytes()).hexdigest()==e['ZH']
def copy(part,data):
    assert part and part[0]!='/' and '..' not in Path(part).parts
    file=P/part
    file.parent.mkdir(exist_ok=True,parents=True)
    with file.open('xb') as out:out.write(data)
def restore(ref,*dirs):
    files=git('ls-tree','-rz',e[ref],'--',*dirs).strip(b'\0').split(b'\0')
    for record in files:
        info,name=record.split(b'\t',1);mode,t,oid=info.split()
        assert t==b'blob' and mode in (b'100644',b'100755')
        name=name.decode()
        assert any(name==d or name.startswith(d+'/') for d in dirs)
        data=git('cat-file','blob',oid)
        copy(name,data)
    print(ref,e[ref],len(files))
restore('T','TASK-05-15.md')
restore('V','round-05/stage-15/neon')
restore('G','round-05/stage-14/codex','round-05/stage-14/neon','round-05/stage-14/cross-review')
restore('E','round-05/stage-12/shared')
restore('B','round-05/stage-15/shared')
with zipfile.ZipFile(e['Z']) as z:
    assert z.comment.decode()==e['U'] and z.testzip()==None
    k=0
    for f in z.infolist():
        if f.is_dir():continue
        assert f.filename.startswith('round-05/stage-15/codex/') and not stat.S_ISLNK(f.external_attr>>16)
        copy(f.filename,z.read(f))
        k+=1
    print('U',e['U'],k)
