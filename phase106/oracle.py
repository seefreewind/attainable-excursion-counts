"""Rational latest-reachable recursion on unit time segments."""
from fractions import Fraction as F
from itertools import accumulate
import random
from direction import np,maximum
def latest(l,u,p,q,a=1):
    clocks=[list(accumulate(r,initial=0)) for r in (p,q)]
    def eval_at(R,x):
        j=min(int(x),len(l)-2)
        return R[j]+(x-j)*(R[j+1]-R[j])
    end=None
    count=0
    for k in range(3+sum(p)+sum(q)):
        high=k%2==0
        z=u if high else [-y for y in l]
        R=clocks[int(high)]
        times=[]
        for j,(v,w) in enumerate(zip(z,z[1:])):
            pts={F(j),F(j+1)}
            if v!=w:pts.add(F(j)+F(a-v,w-v))
            if end is not None:
                lim=eval_at(R,end)-2*a
                if R[j+1]>R[j]:pts.add(F(j)+(lim-R[j])/(R[j+1]-R[j]))
            pts=sorted(x for x in pts if j<=x<=j+1)
            def valid(x):
                value=v+(w-v)*(x-j)
                return (value>=a if high else value>a) and (end is None or eval_at(R,x)<lim)
            times.extend(x for x in pts if valid(x))
            times.extend(y for x,y in zip(pts,pts[1:]) if valid((x+y)/2))
        if not times:return count
        end=max(times)
        if high:count+=1
    raise AssertionError
def check(n=1000):
    rng=random.Random(106)
    errors=[]
    for i in range(n):
        l=[rng.randint(-4,2) for _ in range(5)]
        u=[rng.randint(v,4) for v in l]
        rates=[[max(0,d*(l[j+1]-l[j]),d*(u[j+1]-u[j]))+rng.randint(0,2) for j in range(4)] for d in (1,-1)]
        expected=latest(l,u,*rates)
        observed=maximum(np.arange(5,dtype=float),np.array(l),np.array(u),1,*rates)
        if expected!=observed:errors.append((i,l,u,rates,expected,observed))
    return errors
if __name__=='__main__':
    errors=check()
    print(len(errors),errors[:3])
