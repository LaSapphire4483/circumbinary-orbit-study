"""Post hoc portability test: rerun all affected cases with correctly rounded shared constants."""
import replay20 as runner
from common import *
import concurrent.futures as cf
runner.coeff=lambda j,mode:coeff(j,'C')
if __name__=='__main__':
    jobs=[(j,n,0) for n in grids for j in (2,3)]+[(j,n,3)for n in grids for j in (1,2,3)]
    with cf.ThreadPoolExecutor(max_workers=2)as pool, open('roundtrip20.csv','w')as h:
        for k,row in enumerate(pool.map(runner.run,jobs)):
            if not k:w=csv.DictWriter(h,row.keys());w.writeheader()
            w.writerow(row);h.flush();print(time.strftime('%FT%T'),k,row,flush=True)
