from urllib import request,parse
import json,concurrent.futures,datetime
from pathlib import Path
q=['环双星行星 高阶平均运动共振 邻近共振 重叠','circumbinary planet mean motion resonances overlap migration Sutherland Kratter','circumbinary planets resonance overlap high order perturbation multiplets','circumbinary evection resonance external companion Xu Lai']
urls=['https://api.crossref.org/works?rows=4&query.bibliographic='+parse.quote(x) for x in q]+['https://api.openalex.org/works?per_page=4&search='+parse.quote(q[2]),'https://ui.adsabs.harvard.edu/abs/2013MNRAS.435.2187M/abstract','https://arxiv.org/abs/1308.0607','https://arxiv.org/abs/1602.04751','https://api.crossref.org/works/10.1093/mnras/stt1438','https://api.crossref.org/works/10.1093/mnras/stw890']
def get(u):
    row=dict(url=u,time=datetime.datetime.now().astimezone().isoformat())
    try:
        with request.urlopen(u,timeout=9) as r:x=r.read();row.update(code=r.status)
        if 'crossref' in u:
            z=json.loads(x)['message']
            row['hits']=[{k:v.get(k) for k in ['title','DOI','issued','update-to']} for v in z.get('items',[z])]
        elif 'openalex' in u:row['hits']=[v.get('title')for v in json.loads(x)['results']]
        else:
            import re
            row['title']=re.findall('<title>(.*?)</title>',x.decode(),re.S)[:1]
    except Exception as e:row['error']=str(e)
    return row
with concurrent.futures.ThreadPoolExecutor(4) as ex:a=list(ex.map(get,urls))
Path('notes/search.json').write_text(json.dumps(a,ensure_ascii=False,indent=2))
for k,r in enumerate(a): print(k,str(r.get('hits',r.get('title',r.get('error'))))[:410])
