"""Check embedded tables and plots as well as the immutable file manifests."""
import hashlib,re,subprocess,base64,os
from pathlib import Path
def main():
    for name in ('registration.sha256','raw.sha256','MANIFEST.sha256'):
        subprocess.run(['sha256sum','--quiet','-c',name],check=True)
    root=Path('.')
    manifest=Path('MANIFEST.sha256').read_text().splitlines()
    files={s.split(maxsplit=1)[1] for s in manifest}
    assert len(files)==len(manifest)
    actual={p.as_posix()for p in root.rglob('*')if p.is_file() and '__pycache__' not in p.parts and p.name!='MANIFEST.sha256' and p.suffix not in ('.so','.pyc')}
    assert actual==files,actual^files
    for lang in ['zh','en']:
        body=Path('report.'+lang+'.html').read_text()
        links=re.findall(r'download="([^"]+)" href="data:[^;]+;base64,([^"]+)"',body)
        assert len(links)>=15
        for name,value in links:
            f=[x for x in files if Path(x).name==name]
            assert len(f)==1 and base64.b64decode(value,validate=True)==Path(f[0]).read_bytes(),name
        images=re.findall(r'src="data:image/png;base64,([^"]+)"',body)
        assert len(images)==2
        for label,encoded in zip(['gain','trace'],images):
            assert base64.b64decode(encoded,validate=True)==Path(f'figures/{label}.{lang}.png').read_bytes()
        print(lang,len(links),'embedded files, both figures verified')
    print('Verified',len(files),'files plus final manifest')
if __name__=='__main__':main()
