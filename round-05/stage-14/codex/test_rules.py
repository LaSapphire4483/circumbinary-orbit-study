"""Artificial clocks, censoring, signs, multiple passages and threshold checks."""
from analyze import *
def test_bounds():
    cut=1500
    for w,expected in zip(weights.values(),(5,11,-2,4,6)):
        assert effect([1400,1405,1398,1409],w,cut)==('=',expected)
    assert effect([1400,1405,1398,-1],weights['I'],cut)==('>',97)
    assert effect([1400,-1,1398,1499],weights['I'],cut)==('<',1)
    assert effect([-1,-1,1398,1499],weights['I'],cut)[0]=='?'
    assert effect([1498,1500,-1,-1],weights['X-F'],1499)==('>',1)
    assert effect([1500,1498,-1,-1],weights['X-F'],1499)==('<',-1)
    assert first(np.array([-1,1,1.01,-9]),1)==1302
    print('simple, interaction and censored contrasts passed')
def test_clock():
    # Replace only the observable for threshold unit tests.
    import analyze as a
    old,check=a.outer,a.observe
    d=np.r_[np.zeros(1300),0,180,181,180,182,183,184,140,0,-150,-182,-151]
    a.outer=lambda q:(1302,d)
    a.observe=lambda q,h:(1302,1304,1303,3)
    try:
        row,_=a.clock(a.past[1300:1312])
        assert row['crossings']=='1302 1304 1310' and row['back']=='1303 1307 1311'
        assert row['sign']==1 and row['pers_cross']=='1304' and row['pers_back']=='1305'
        assert row['med_cross']=='1303' and row['med_back']=='1307'
    finally:a.outer,a.observe=old,check
    print('strict comparisons, persistence, median and all returns passed')
if __name__=='__main__':test_bounds();test_clock()
