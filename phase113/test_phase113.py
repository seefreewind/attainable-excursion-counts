import csv,random
from fractions import Fraction
import pytest
from adaptive import adaptive_spectrum,exact_spectrum,np
import check

def fast(l,u,p,q,a=1):
    return adaptive_spectrum(*[np.array(z,dtype=float) for z in (l,u,p,q)],float(a))

def test_closed_form():
    for p in range(1,65):
        for q in range(1,65):
            assert fast([1,1],[1,1],[p],[q])==(1,1+(p*q-1)//(2*(p+q)))

def test_reverse_oracle(monkeypatch):
    monkeypatch.setattr(check,'exact_spectrum',fast)
    check.reverse_test()

def test_remainder_and_zero():
    assert fast([1,1],[1,1],[5],[20])==(1,2)
    for x,count in [(np.nextafter(5.,6.),3),(np.nextafter(5.,4.),2)]:
        assert fast([1,1],[1,1],[x],[20])==(1,count)
    for x,count in [(-1.,1),(np.nextafter(-1.,-2.),2)]:
        z=[1,x,x,1]
        assert fast(z,z,[0,0,3],[3,0,0])==(count,count)
    assert fast([0],[1],[],[])==(0,1)
    with pytest.raises(ValueError):fast([0,2],[0,3],[1],[1])
    with pytest.raises(ValueError):fast([0,0],[1,1],[-1],[1])

def test_escalation():
    l=np.full(3,-3.)
    p=np.array([8.,4.])
    q=np.array([12.,12.])
    z,path=adaptive_spectrum(l,-l,p,q,1.,report=True)
    assert z==exact_spectrum(l,-l,p,q,1.)==(0,4) and path=='tie/tie/rational'
    for k,expected in [(100,'range/116'),(123,'range/range/rational')]:
        v=np.array([2.**-k])
        assert adaptive_spectrum(v,v,v[:0],v[:0],1.,report=True)==((0,0),expected)
    assert adaptive_spectrum([1,1],[1,1],[5+Fraction(1,2**100)],[20],1)==(1,3)

def test_random_scales():
    rng=random.Random(113002)
    for _ in range(2500):
        scale=2.**rng.randrange(-65,18)
        a=rng.choice([1.,1.25,1.5])*scale
        n=rng.randrange(1,8)
        z=np.array([rng.uniform(-3,3) for _ in range(n+1)])*scale
        def widths(m):return np.array([rng.uniform(0,6) for _ in range(m)])*scale
        dz=np.diff(z)
        args=z-widths(n+1),z+widths(n+1),np.maximum(dz,0)+widths(n),np.maximum(-dz,0)+widths(n),a
        assert adaptive_spectrum(*args)==exact_spectrum(*args)

def test_archive():
    rows=list(csv.DictReader(open('results.csv')))
    ref={(x['case'],x['b'],x['mode']):(x['minimum'],x['maximum'])
         for x in csv.DictReader(open('../phase112/replay.csv'))}
    assert len(rows)==len(ref)==384
    assert {(x['case'],x['b'],x['mode']):(x['minimum'],x['maximum']) for x in rows}==ref
