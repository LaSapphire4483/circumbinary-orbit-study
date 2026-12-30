"""Do not erase the default parser comparison. Show the provenance of each final array match."""
import csv
def load(path):
    f=csv.DictReader(open(path))
    return {(x['center'],x['n'],x['label']):x for x in f}
base=load('native20.csv');test=load('roundtrip20.csv')
keys={(str(j),str(n),lab)for j in range(4)for n in (96000,128000)for lab in ('L0','L05','L1','twopath')}
affected={k for k in keys if (k[0] in '23' and k[2]=='L0')or(k[0]!='0'and k[2]=='twopath')}
assert set(base)==keys and set(test)==affected
rows=[]
for key in sorted(keys):
    a=base[key];b=test.get(key,a)
    assert a['steps']==b['steps'] and a['arrays']==b['arrays']
    assert int(b['different'])==0 and int(b['guards'])==0 and float(b['maxabs'])==0
    choice='round_trip'if key in test else 'default_unaffected'
    rows.append(dict(center=a['center'],history=a['seed'],source=a['source'],n=a['n'],tag=a['label'],steps=b['steps'],arrays=b['arrays'],
                     default_different=a['different'],default_max_abs=a['maxabs'],final_parser=choice,bit_differences=b['different'],guards=b['guards']))
print('Runs',len(rows),'array matches',sum(int(r['arrays'])for r in rows),'default-parser differences in',sum(int(r['default_different'])>0 for r in rows),'runs')
for coupled in (False,True):print('coupled',coupled,'steps',sum(int(r['steps'])for r in rows if (r['tag']=='twopath')==coupled))
with open('replay_summary.csv','w') as f:
    out=csv.DictWriter(f,rows[0]);out.writeheader();out.writerows(rows)
