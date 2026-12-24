"""Independent audit by enumerating visit blocks and projecting inequalities."""
from interval_cut import prepare,cutoff,F
from critical import thresholds
from itertools import combinations_with_replacement as allocations
import random

def eliminate(rows):
    # Each row represents ax + ... <= b (strict if last flag true).
    out={r[1:] for r in rows if not r[0]}
    for l in rows:
        if l[0]>=0:continue
        for u in rows:
            if u[0]<=0:continue
            coeff=tuple(u[0]*x-l[0]*y for x,y in zip(l[1:-1],u[1:-1]))
            out.add(coeff+(l[-1] or u[-1],))
    return out

def project(l,u,p,q,m):
    n=len(p)
    ans=(F(0),False)
    for ids in allocations(range(n),2*m-1):
        rows={(1,0,u[0],False),(-1,0,-l[0],False)}
        s=1
        for i,(r,h) in enumerate(zip(p,q)):
            rows={(x,0,c,d,t) for x,c,d,t in rows}
            rows.update([(0,1,0,u[i+1],False),(0,-1,0,-l[i+1],False),
                         (-1,1,0,r,False),(1,-1,0,h,False)])
            k=ids.count(i)
            D=r+h or 1
            def facet(a,b,c,strict):
                rows.add((D*a+r-h,D*b-r+h,D*c,2*r*h,strict))
            if k==1:facet(-s,-s,2,s<0)
            if k>=2:
                z=s if k%2 else -s
                for a in (-1,1):
                    for b in (-1,1):
                        facet(a,b,2*(k-1)-a*s-b*z,k-1+a*(s<0)+b*(z<0)>0)
            if k%2:s=-s
            rows=eliminate(rows)
        constraints=eliminate(rows)
        if any(d<0 or (d==0 and (c or t)) for c,d,t in constraints):continue
        ans=max(ans,min((F(d,c),not t) for c,d,t in constraints if c>0))
    return ans

def test_shared():
    data=([-2]*3,[2]*3,[1,4],[1,1])
    assert cutoff(prepare(*data),2)==project(*data,2)==(F(4,5),False)
    assert cutoff(prepare([-1,0],[1,0],[0],[0]),1)==(0,False)
    try:prepare([0,2],[0,3],[1],[0])
    except ValueError:pass
    else:raise AssertionError

def test_projection():
    rng=random.Random(118)
    counts=[0,0,0]
    for _ in range(300):
        n=rng.randint(1,3)
        v=[rng.randint(-4,4) for _ in range(n+1)]
        l=[x-rng.randrange(4) for x in v]
        u=[x+rng.randrange(4) for x in v]
        p=[max(0,y-x)+rng.randrange(5) for x,y in zip(v,v[1:])]
        q=[max(0,x-y)+rng.randrange(5) for x,y in zip(v,v[1:])]
        for m in (1,2,3):
            t,c=cutoff(prepare(l,u,p,q),m)
            assert (t,c)==project(l,u,p,q,m),(l,u,p,q,m,t,c)
            counts[0 if not t else 1+int(c)]+=1
    print('empty, open, closed',counts)

def test_points():
    rng=random.Random(118)
    for _ in range(300):
        v=[rng.randrange(-5,6) for _ in range(5)]
        p=[max(0,y-x)+rng.randrange(4) for x,y in zip(v,v[1:])]
        q=[max(0,x-y)+rng.randrange(4) for x,y in zip(v,v[1:])]
        d=prepare(v,v,p,q)
        for i,z in enumerate(thresholds(v,p,q,4),1):
            assert cutoff(d,i)==z

def test_integer_promotion():
    import numpy as np
    v=np.array([0,0],dtype=np.int64)
    rate=np.array([2**32],dtype=np.int64)
    assert thresholds(v,rate,rate,1)==[(2**31,True)]
    assert cutoff(prepare(v,v,rate,rate),1)==(2**31,True)
    v=[np.int64(2**40),F(1,2**30)]
    p,q=[0],[np.int64(2**40)]
    assert thresholds(v,p,q,1)==[(2**40,True)]
    assert cutoff(prepare(v,v,p,q),1)==(2**40,True)
