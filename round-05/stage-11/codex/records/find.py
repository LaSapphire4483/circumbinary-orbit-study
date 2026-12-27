from urllib import parse,request
from pathlib import Path
import json,concurrent.futures,re,datetime,hashlib
queries=['planetary mean motion resonance capture migration rate history phase forcing review','circumbinary evection orbital resonance variation migration time dependence','行星 共振俘获 迁移 历史 初相 双星 动力学','planetary resonances nonadiabatic capture dependence phase rate of change']
urls=['https://api.crossref.org/works?rows=4&query.bibliographic='+parse.quote(x) for x in queries]
urls+=['https://api.openalex.org/works?per_page=4&search='+parse.quote(q)for q in queries[:3]]
urls+=['https://arxiv.org/abs/'+s for s in ['1308.0607','1602.04751','1012.3079']]
urls+=['https://ui.adsabs.harvard.edu/abs/2013MNRAS.435.2187M/abstract']
urls+=['https://api.crossref.org/works/'+n for n in ['10.1093/mnras/stt1438','10.1093/mnras/stw890','10.1111/j.1365-2966.2011.18201.x']]
def get(u):
    row=dict(url=u,time=datetime.datetime.now().astimezone().isoformat())
    try:
        with request.urlopen(u,timeout=8) as r:
            x=r.read();row.update(code=r.status,hash=hashlib.sha256(x).hexdigest())
        if 'crossref' in u:
            z=json.loads(x)['message']
            row['hits']=[{k:v.get(k) for k in ['title','DOI','issued','update-to','is-referenced-by-count','relation']}|{'authors':[a.get('family') for a in v.get('author',[])][:6]} for v in z.get('items',[z])]
        elif 'openalex' in u:row['hits']=[{k:v.get(k)for k in ('title','doi','is_retracted')} for v in json.loads(x)['results']]
        else:
            row['title']=re.findall('<title>(.*?)</title>',x.decode(),re.S)[:1];row['doi']=re.findall(r'10\.[0-9]{4,6}/[^<"\s]+',x.decode())[:1]
    except Exception as e:row['error']=str(e)
    return row
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(4) as ex:a=list(ex.map(get,urls))
    Path('records/search.json').write_text(json.dumps(a,ensure_ascii=False,indent=2))
    for k,r in enumerate(a): print(k,str(r.get('hits',r.get('title',r.get('error'))))[:153].strip(),r.get('doi','') or '-')
