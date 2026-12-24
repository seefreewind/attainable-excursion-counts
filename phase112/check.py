from fractions import Fraction as F
from itertools import accumulate,product
from pathlib import Path
import csv,random
from legacy import fixed
from exact import exact_spectrum
src=Path('../phase106/oracle.py').read_text()
exec(src[src.index('def latest'):src.index('def check')].replace('range(3+sum(p)+sum(q))','range(int(3+sum(p)+sum(q)))'))
def reverse_test(n=1000):
    rng=random.Random(112001)
    for _ in range(n):
        z=[rng.randrange(-3,4) for _ in range(4)]
        l=[v-rng.randrange(4) for v in z]
        u=[v+rng.randrange(4) for v in z]
        p=[max(0,b-a)+rng.randrange(4) for a,b in zip(z,z[1:])]
        q=[max(0,a-b)+rng.randrange(4) for a,b in zip(z,z[1:])]
        P,Q=[list(accumulate(v,initial=0)) for v in (p,q)]
        cost=lambda i,j:max(P[j]-P[i],Q[i]-Q[j])
        L=[max(l[j]-cost(i,j) for j in range(4)) for i in range(4)]
        U=[min(u[j]+cost(j,i) for j in range(4)) for i in range(4)]
        lo=[L[0]];hi=[U[0]];a=[];b=[]
        for j,(r,s) in enumerate(zip(p,q)):
            pts={F(0),F(1)}
            if r+s:pts.update([F(L[j]-L[j+1]+r,r+s),F(U[j+1]-U[j]+s,r+s)])
            t=F(0)
            for x in sorted(pts)[1:]:
                lo.append(max(L[j]-s*x,L[j+1]-r*(1-x)))
                hi.append(min(U[j]+r*x,U[j+1]+s*(1-x)))
                a.append(r*(x-t));b.append(s*(x-t));t=x
        m,M=exact_spectrum(l,u,p,q,1)
        assert M==latest(lo,hi,a,b)
        assert (m,M)==exact_spectrum(l[::-1],u[::-1],q[::-1],p[::-1],1)
        # Enumerate all feasible integer knot values; clamping gives an integer minimizer.
        mn=5
        for v in product(*(range(x,y+1) for x,y in zip(L,U))):
            if any(not -q[i]<=v[i+1]-v[i]<=p[i] for i in range(3)):continue
            active=False;count=0
            for x in v:
                if x<-1:active=False
                if x>=1 and not active:active=True;count+=1
            mn=min(mn,count)
        assert m==mn
def grid():
    bad=[]
    for p,q in product(range(1,65),repeat=2):
        expected=1+(p*q-1)//(2*(p+q))
        assert exact_spectrum([1,1],[1,1],[p],[q],1)==(1,expected)
        m,M=fixed(1,p,q,1)
        if (m,M)!=(1,expected):bad.append([p,q,M,expected])
    with open('ties.csv','w') as f:
        w=csv.writer(f);w.writerow(['p','q','legacy','exact']);w.writerows(bad)
    print('historical errors',len(bad))
if __name__=='__main__':
    grid();reverse_test();print('reverse 1000 passed')
