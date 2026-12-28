from pathlib import Path
import sys,os
sys.path.insert(0,str(Path.cwd()))
from analyze import *
def tests():
    c=np.linspace(0,1,100001);frac=(1-np.cos(np.pi*c))/2
    assert frac[0]==0 and frac[-1]==1 and abs(frac[50000]-.5)<1e-14 and abs(np.trapezoid(frac,c)-.5)<1e-14
    for n in (96000,128000):assert n%64==0 and .45*n==9*n//20 and .55*n-11*n//20<1e-8
    checked=0
    ref=P.parent.parent/'stage-11'
    for path in (ref/'cross-review/extra').glob('*.npz'):
        z=np.load(path)
        if int(z['start'])!=1300:continue
        row,_=clock(z['states'])
        prior=pd.read_csv(ref/'cross-review/extra/events.csv')
        r=prior[(prior.arm==str(z['name']))&(prior.n==int(z['n']))].iloc[0]
        assert (row['T'],row['sign'],row['med'],row['pers'],row['returns'])==(r.raw,r.direction,r.med,r.persist,r.returns)
        checked+=1
    assert checked==12
    print('12 archived pre-existing event records pass independent clock checks. Ramp geometry verified.')
if __name__=='__main__':tests()
