import urllib.request as url, urllib.parse as parse, json,re,concurrent.futures as futures,datetime
queries=['有限时间李雅普诺夫指数 变分方程 引力多体 舍入误差','Lyapunov characteristic exponents Skokos review numerical computation','Second-order variational equations for N-body simulations','roundoff two nearby trajectories finite time Lyapunov two-particle method']
links=['https://api.crossref.org/works?rows=3&query.bibliographic='+parse.quote(q) for q in queries]+['https://arxiv.org/abs/1603.03424','https://arxiv.org/abs/0811.0882','https://ui.adsabs.harvard.edu/abs/2016MNRAS.459.2275R/abstract','https://api.openalex.org/works?per_page=3&search='+parse.quote(queries[0]),'https://api.crossref.org/works/10.1007/BF02128237','https://api.crossref.org/works/10.1007/BF02128236','https://api.crossref.org/works/10.1016/0375-9601(90)90092-3']
def check(link):
 d={'url':link,'time':datetime.datetime.now().astimezone().isoformat()}
 try:
  with url.urlopen(link,timeout=9) as r:s=r.read().decode()
  if 'crossref.org' in link:
   a=json.loads(s)['message'];d['articles']=[{k:x.get(k) for k in ['title','author','issued','DOI','update-to','relation']} for x in a.get('items',[a])]
  elif 'arxiv.org' in link:
   d['abstract']=re.sub(r'\s+',' ',re.sub('<.*?>','',re.search('<blockquote.*?</blockquote>',s,re.S)[0]))
   d['title']=re.search('<title>(.*?)</title>',s,re.S)[1]
  elif 'openalex.org' in link:d['titles']=[x['title'] for x in json.loads(s)['results']]
  else:d['title']=re.search('<title>(.*?)</title>',s,re.S)[1]
 except Exception as e:d['failure']=str(e)
 return d
with futures.ThreadPoolExecutor(4) as w: data=list(w.map(check,links))
json.dump({'queries':queries,'results':data},open('notes/check.json','w'),ensure_ascii=False,indent=1)
for x in data:print(x.get('failure') or x.get('title') or x.get('titles') or [(y['title'],y['DOI']) for y in x.get('articles',[])])
