import sys,csv,itertools,random
from fractions import Fraction as F
import numpy as np
from critical import thresholds
sys.path.insert(0,'../phase112')
from exact import exact_spectrum

def test_boundary():
    assert thresholds([0,0],[24],[24],4)==[(F(12),True),(F(4),False),(F(12,5),False),(F(12,7),False)]
    assert thresholds([2,-2,2],[0,4],[4,0],2)[1]==(2,False)
    assert thresholds([2,-3,2],[0,5],[5,0],2)[1]==(2,True)
    assert thresholds([1,1],[0],[0],2)==[(1,True),(0,False)]

def test_cross():
    rng=random.Random(117)
    data=[([x,y],[p],[q]) for x,y,p,q in itertools.product(range(-2,3),range(-2,3),range(6),range(6)) if -q<=y-x<=p]
    single=len(data)
    for _ in range(500):
        x=[rng.randrange(-4,5) for _ in range(rng.randrange(3,8))]
        ds=[b-a for a,b in zip(x,x[1:])]
        data.append((x,[max(0,d)+rng.randrange(6) for d in ds],[max(0,-d)+rng.randrange(6) for d in ds]))
    total=0
    for x,p,q in data:
        cuts=thresholds(x,p,q,4)
        probes={F(1)}
        for b,_ in cuts:
            if b:probes.update((b*F(999,1000),b,b*F(1001,1000)))
        for t in sorted(probes):
            expected=min(4,exact_spectrum(x,x,p,q,t)[1])
            assert sum(t<b or (t==b and c) for b,c in cuts)==expected,(x,p,q,t,cuts,expected)
            total+=1
    print(single,len(data)-single,total)

def replay():
    out=[]
    with open('paths.csv') as f:paths=list(csv.DictReader(f))
    with np.load('samples.npz') as data:
        for name in ('L15','L16'):
            x,y,p,q=data[name]
            v=np.r_[x,y[-1]]
            g=[r for r in paths if r['case']==name]
            cuts=thresholds(v,p,q,len(g)+1)
            assert cuts[-2]==(F(g[-1]['max_count_critical']),True)
            assert cuts[-1][0]<F(.005)
            if name=="L16":
                t3,t4=cuts[2][0],cuts[3][0]
                assert t3>t4 and exact_spectrum(v,v,p,q,(t3+t4)/2)[1]==3
            for (upper,_),(lower,_) in zip(cuts,cuts[1:]):
                t=(upper+lower)/2
                assert exact_spectrum(v,v,p,q,t)[1]==sum(b>=t for b,_ in cuts)
            for j,(t,c) in enumerate(cuts,1):
                out.append([name,j,str(t),int(c),f'{float(t):.12f}'])
                assert (exact_spectrum(v,v,p,q,t)[1]>=j)==c
    with open('critical.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['case','target','supremum','attained','display']);w.writerows(out)
if __name__=='__main__':
    test_boundary();test_cross();replay()
