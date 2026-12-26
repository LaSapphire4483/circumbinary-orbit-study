import json,urllib.request as req,urllib.parse as parse,datetime,time
items=['https://api.crossref.org/works/10.1093/mnras/stt1438','https://api.crossref.org/works?rows=3&query.bibliographic='+parse.quote('binary evection resonance capture circumbinary migration external companion'), 'https://api.crossref.org/works?rows=3&query.bibliographic='+parse.quote('Sutherland Kratter circumbinary mean motion resonance overlap') ]
out=[]
for url in items:
 rec=dict(url=url,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
 try:
  with req.urlopen(url,timeout=10) as f:
   data=json.load(f)['message'];rec['papers']=[{k:a.get(k)for k in ['title','DOI','issued','author','update-to','relation','volume','journal-issue']} for a in data.get('items',[data])]
  print([(p['title'],p['DOI']) for p in rec['papers']])
 except Exception as e:
  rec['error']=str(e);print(e)
 out.append(rec);time.sleep(1)
json.dump(out,open('notes/sources.json','w'),ensure_ascii=False,indent=2)
