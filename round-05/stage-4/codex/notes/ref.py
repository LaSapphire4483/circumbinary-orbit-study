import json,urllib.request,urllib.parse,concurrent.futures
doi=['10.1016/0375-9601(90)90092-3','10.1007/BF02128237','10.1007/BF02128236','10.1093/mnras/stv1257','10.3847/1538-3881/abcbfb']
def one(q):
 try:
  x=json.load(urllib.request.urlopen('https://api.crossref.org/works/'+q,timeout=8))['message']
  return {k:x.get(k) for k in ['title','container-title','DOI','page','issued']}
 except Exception as e:return str(e)
with concurrent.futures.ThreadPoolExecutor(3) as pool:res=dict(zip(doi,pool.map(one,doi)))
print(res)
json.dump(res,open('notes/ref.json','w'),ensure_ascii=False,indent=2)
