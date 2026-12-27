"""Shared Stage 10 treatments. Use only after both teams' final seals are verified."""
from pathlib import Path
import csv,io,zipfile,hashlib,sys
from itertools import product
import json

ROOT=Path(__file__).resolve().parent
SEALED=None
SHA='8b12774f1ce3a5335cdb123b695653c2809f6d865030f392a595c1a37397dd99'
PREFIX='round-05/stage-10/codex/'
CASES={1360:['base','full'],1300:['base','step0','step25','step50','step75','step100','ramp25','ramp50','ramp75','full']}
LOOKAHEAD={'raw':0,'med':1,'persist':2,'velocity':0}
def codex():
    read=lambda name:(ROOT.parent/'codex'/name).read_bytes()
    for line in read('MANIFEST.sha256').decode().splitlines():
        digest,path=line.split('  ',1)
        assert hashlib.sha256(read(path)).hexdigest()==digest
    table={}
    for path in ('part1/events.csv','part2/events.csv','sensitivity/events.csv'):
        for row in csv.DictReader(io.StringIO(read(path).decode())):
            key=int(row['start']),row['arm'],row['n']
            if key[1] not in CASES[key[0]]:continue
            if key in table:
                assert all(table[key][k]==row[k] for k in [*LOOKAHEAD,'stop','direction','return_edges'])
            else:table[key]=row
    return table,json.loads(read('inputs/v1_calibration.json'))['t_end']/1500
def contrast(c,n,cut):
    a,b=0<=c<=cut,0<=n<=cut
    if a and b:return 'observed',n-c
    if a:return 'strict_lower',cut-c
    if b:return 'strict_upper',n-cut
    return 'unresolved',None
def write(path,fields,rows):
    with open(path,'w',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=fields)
        w.writeheader();w.writerows(rows)
def template():
    write(ROOT/'stage10-template.csv',['start','arm','setting','stop',*LOOKAHEAD,'direction','return_edges','source'],
        [dict(start=s,arm=k) for s,arms in CASES.items() for k in arms])
def compare(path):
    ctab,h=codex()
    with open(path,newline='') as fp:ns=list(csv.DictReader(fp))
    out=[];seen=set()
    for n in ns:
        start,arm=int(n['start']),n['arm']
        assert arm in CASES[start] and n['setting'] and n['source']
        key=(start,arm,n['setting'])
        assert key not in seen
        seen.add(key)
        for (s,k,res),c in ctab.items():
            if (s,k)!=(start,arm): continue
            for clock,delay in LOOKAHEAD.items():
                last=min(int(c['stop']),int(n['stop']))-delay
                if n[clock]=='':
                    relation,value='unavailable',None
                else:
                    a,b=int(c[clock]),int(n[clock])
                    assert b==-1 or start<=b<=int(n['stop'])
                    relation,value=contrast(a,b,last)
                out.append(dict(start=s,arm=k,codex_n=res,neon_setting=n['setting'],clock=clock,cut=last,relation=relation,
                    delta_edges=value,delta_yr=value*h if value is not None else '',neon_source=n['source']))
    assert out
    write('paired-stage10.csv',list(out[0]),out)
if __name__=='__main__':
    if sys.argv[1:]==['--check']:
        template()
        for c,n,expected in [(5,6,('observed',1)),(4,-1,('strict_lower',6)),(-1,3,('strict_upper',-7)),
                             (-1,-1,('unresolved',None)),(11,4,('strict_upper',-6)),(8,11,('strict_lower',2))]:
            assert contrast(c,n,10)==expected
        tab,h=codex()
        assert {(s,k)for s,k,_ in tab}=={(s,k) for s in CASES for k in CASES[s]}
        print('Codex manifest and common treatment coverage verified. Synthetic cutoff cases passed.')
    elif len(sys.argv)==3 and sys.argv[1]=='--both-verified':compare(sys.argv[2])
    else:raise SystemExit('Use --check or --both-verified validated-table.csv')
