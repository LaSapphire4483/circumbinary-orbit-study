"""Replay identical states in REBOUND 4.4.10 using long-window WHFast and IAS15."""
import angles
from angles import np,mu,math,Pool,csv,write
def newjob(row):
    b=.099606;v=math.sqrt(mu/b)
    u=np.array([[-b/2,0.,0.,-v/2],[b/2,0.,0.,v/2],[float(row['x']),0.,float(row['vx']),float(row['vy'])]])
    angles.initial=lambda *args:(u,abs(float(row['rel_a'])),float(row['err_e']))
    r=angles.runbranch((row['seed']+row['fit'],b,float(row['e']),0,row['ias_bool']))
    return dict(seed=row['seed'],fit=row['fit'],**r)
if __name__=='__main__':
    with open('data/states.csv') as f:jobs=[dict(row,ias_bool=ias) for row in csv.DictReader(f) if row['seed']=='Neon' or row['fit']=='refit' for ias in (False,True)]
    with Pool(4) as pool:results=pool.map(newjob,jobs)
    write('cross',results)
    for r in results:print(r['key'],r['ok'],*[round(r[k],6) for k in ['e_long','ag_long','g','residual_W','span_deg','span_alt_deg','rev']])
