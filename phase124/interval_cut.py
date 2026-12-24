"""Exact parametric search for a target number of highs on interval knots."""
from fractions import Fraction as F
from math import lcm
from critical import ratio

def prepare(l,u,p,q):
    if len(l)!=len(u) or len(p)!=len(q) or len(l)!=len(p)+1:
        raise ValueError('length')
    blocks=[[F(*ratio(x)) for x in w] for w in (l,u,p,q)]
    unit=lcm(*(x.denominator for w in blocks for x in w))
    L,U,P,Q=[[int(x*unit) for x in w] for w in blocks]
    for i,(r,s) in enumerate(zip(P,Q)):
        if min(r,s)<0:raise ValueError('negative rate')
        L[i+1]=max(L[i+1],L[i]-s)
        U[i+1]=min(U[i+1],U[i]+r)
    for i in reversed(range(len(P))):
        L[i]=max(L[i],L[i+1]-P[i])
        U[i]=min(U[i],U[i+1]+Q[i])
    if any(x>y for x,y in zip(L,U)):raise ValueError('infeasible')
    return unit,L,U,P,Q

def cutoff(data,m,stats=None,*,warmup=None):
    if m<1 or int(m)!=m:raise ValueError('target')
    unit,L,U,P,Q=data
    if not P:
        return (F(U[0],unit),True) if m==1 and U[0]>0 else (F(0),False)
    def decide(t,weak):
        # Work in units 1/(unit * t.denominator).
        a,d=t.numerator,t.denominator
        need=None;high=True;count=0
        for i in range(len(P)):
            while True:
                x,y,r,s=(U[i],U[i+1],P[i],Q[i]) if high else (-L[i],-L[i+1],Q[i],P[i])
                x*=d;y*=d;r*=d;s*=d
                strict=not high and not weak
                if x+r<a or y+s<a or (strict and (x+r==a or y+s==a)):break
                left=0 if x>=a else F(a-x,r)
                right=1 if y>=a else 1-F(a-y,s)
                if left>right or (strict and left==right):break
                if need is not None:
                    if r*right<need or (not weak and r*right==need):break
                    if r*left<need:left=F(need,r)
                count+=int(high)
                if count>=m:return True
                high=not high
                need=2*a+s*left
            if need is not None:need-=r
        return False

    # (slope, intercept) in integer signal units. Trace the branch immediately
    # above the supremum, or immediately above zero for an empty target.
    lo=F(0);hi=F(max(0,max(U)+max(P))+1);calls=0
    if warmup is None:warmup=20 if len(P)>1000 else 0
    if warmup:
        for _ in range(warmup):
            mid=(lo+hi)/2;calls+=1
            if decide(mid,True):lo=mid
            else:hi=mid
    def positive(c,b):
        nonlocal lo,hi,calls
        if c==0:return b>0
        z=F(-b,c)
        if lo<z<hi:
            calls+=1
            if decide(z,True):lo=z
            else:hi=z
        return (z<=lo)==(c>0)
    high=True;count=0;need=None
    for i in range(len(P)):
        while True:
            x,y,r,s=(U[i],U[i+1],P[i],Q[i]) if high else (-L[i],-L[i+1],Q[i],P[i])
            if positive(1,-x-r) or positive(1,-y-s):break
            # Compare left and right boundaries. For nonconstant affine
            # comparisons there is no equality inside the final open cell.
            left=(0,0) if not positive(1,-x) else (F(1,r),F(-x,r))
            right=(0,1) if not positive(1,-y) else (F(-1,s),F(y+s,s))
            a,b=left;g,h=right
            if positive(a-g,b-h):break
            if need is not None:
                c,e=need
                if positive(c-r*g,e-r*h):break
                if positive(c-r*a,e-r*b):a,b=F(c,r),F(e,r)
            count+=int(high)
            if count>=m:raise AssertionError("feasible above supremum")
            high=not high
            need=(2+s*a,s*b)
        if need is not None:need=(need[0],need[1]-r)
    if stats is not None:stats['queries']=calls
    return lo/unit,bool(lo) and decide(lo,False)
