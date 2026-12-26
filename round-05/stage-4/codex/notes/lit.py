import json,urllib.request,urllib.parse,concurrent.futures
qs=['Yoshida construction higher order symplectic integrators 1990','Benettin Lyapunov characteristic exponents smooth dynamical systems numerical application 1980','环双星行星 共振 轨道 混沌 李雅普诺夫指数','circumbinary planets periapse precession eccentricity estimator']
def query(q):
 try:
  url='https://api.openalex.org/works?'+urllib.parse.urlencode({'search':q,'per_page':4})
  a=json.load(urllib.request.urlopen(url,timeout=9))
  return [{'title':x['title'],'doi':x['doi'],'year':x['publication_year']} for x in a['results']]
 except Exception as e:return str(e)
with concurrent.futures.ThreadPoolExecutor(4) as p:res=dict(zip(qs,p.map(query,qs)))
json.dump(res,open('notes/lit.json','w'),ensure_ascii=False,indent=2)
for k,w in res.items():print(k,w[:1] if isinstance(w,list) else w)
