from find import *
def follow(doi):
    row=get('https://api.crossref.org/works/'+doi)
    u='https://api.openalex.org/works/https://doi.org/'+doi
    try:
        with request.urlopen(u,timeout=8)as r:z=json.loads(r.read())
        row.update(oa_query=u,open_url=z['open_access'].get('oa_url'),retracted=z['is_retracted'],versions=[q.get('landing_page_url') for q in z.get('locations',[])][:4])
    except Exception as e:row.update(oa_query=u,open_error=str(e))
    return row
with concurrent.futures.ThreadPoolExecutor(3) as ex:
    a=list(ex.map(follow,['10.1051/0004-6361/202244902','10.1093/mnras/stac090','10.1093/mnras/stw890']))
Path('notes/follow.json').write_text(json.dumps(a,ensure_ascii=False,indent=2))
for r in a:print(r.get('hits',r.get('error')),r.get('versions',r.get('open_error')))
