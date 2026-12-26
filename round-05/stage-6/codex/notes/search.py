import urllib.request as req,concurrent.futures,re,json,datetime
from urllib.parse import quote
queries=['环双星行星 高阶 平均运动共振 共振重叠','Mardling 2013 disturbing function hierarchical general coplanar three-body systems','circumbinary resonance overlap migration evection multiplet Sutherland Kratter','circumbinary planet evection resonance shrinkage binary external perturber','Hansen coefficients exact disturbing function expansion Laskar Boue']
urls=['https://api.crossref.org/works?rows=4&query.bibliographic='+quote(q) for q in queries]+['https://api.openalex.org/works?per_page=4&search='+quote(queries[2]),'https://ui.adsabs.harvard.edu/abs/2013MNRAS.435.2187M/abstract','https://arxiv.org/abs/1308.0607','https://arxiv.org/pdf/1308.0607','https://arxiv.org/abs/1008.2947']
def lookup(url):
 d=dict(url=url,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
 try:
  res=req.urlopen(url,timeout=10);d["status"]=res.status;data=res.read()
  if 'crossref' in url:
   d['data']=[{k:q.get(k) for k in ['DOI','title','issued','author','relation','update-to']} for q in json.loads(data)['message']['items']]
  elif 'arxiv.org/pdf' in url:
   import hashlib
   assert data[:4]==b'%PDF'
   d['sha256']=hashlib.sha256(data).hexdigest()
   open('/tmp/s6-mardling.pdf','wb').write(data)
  elif 'openalex' in url:d['data']=[{'title':r['title'],'DOI':r['doi']} for r in json.loads(data)['results']]
  else:d['title']=re.search(r'<title>(.*?)</title>',data.decode(),re.S)[1]
 except Exception as e:d['error']=str(e)
 return d
with concurrent.futures.ThreadPoolExecutor(5) as pool:r=list(pool.map(lookup,urls))
json.dump(dict(queries=queries,results=r),open('notes/search.json','w'),ensure_ascii=False,indent=1)
for item in r:print(item.get('status'),item.get('title'),item.get('error','')[:60],[(a.get('title'),a.get('DOI')) for a in item.get('data',[])[:2]])
