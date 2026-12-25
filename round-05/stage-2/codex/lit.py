import urllib.request,urllib.parse,json,concurrent.futures
def search(q):
 try:
  rec=json.load(urllib.request.urlopen('https://api.openalex.org/works?'+urllib.parse.urlencode(dict(search=q,per_page=5)),timeout=10))
  return [dict(title=r['title'],doi=r['doi'],year=r['publication_year']) for r in rec['results']]
 except Exception as exc:return str(exc)
qs=['circumbinary guiding center free eccentricity orbital elements estimation','circumbinary mean motion resonance libration precession 11:2','环双星行星 平运动共振 自由偏心率']
with concurrent.futures.ThreadPoolExecutor(3) as p:res=dict(zip(qs,p.map(search,qs)))
json.dump(res,open('notes/search.json','w'),ensure_ascii=False,indent=2)
print(res)
