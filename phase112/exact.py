"""Exact on the supplied integers, rational numbers or binary floating inputs."""
from fractions import Fraction as F
from math import lcm
from numbers import Integral

def rational(x):
    if isinstance(x,Integral):return int(x),1
    return x.as_integer_ratio()

def scale(blocks):
    pairs=[[rational(x) for x in xs] for xs in blocks]
    s=1
    for xs in pairs:
        for _,v in xs:
            if s%v:s=lcm(s,v)
    return [[n*(s//v) for n,v in xs] for xs in pairs]

def exact_spectrum(l,u,p,q,a=.005):
    L,U,P,Q,(a,)=scale((l,u,p,q,[a]))
    n=len(P)
    if a<=0 or len(Q)!=n or len(L)!=n+1 or len(U)!=n+1 or any(v<0 for v in P+Q):
        raise ValueError('invalid input')
    for i in range(n):
        L[i+1]=max(L[i+1],L[i]-Q[i])
        U[i+1]=min(U[i+1],U[i]+P[i])
    for i in reversed(range(n)):
        L[i]=max(L[i],L[i+1]-P[i])
        U[i]=min(U[i],U[i+1]+Q[i])
    m=0;seen=False
    for x,y in zip(L,U):
        if x>y:raise ValueError('infeasible')
        if y < -a:seen=False
        if not seen and x>=a:m+=1;seen=True
    if not n:return m,int(U[0]>=a)
    # Remainder of the required strict budget at each step start.
    need=None
    high=True
    M=0
    for i,(rise,fall) in enumerate(zip(P,Q)):
        while True:
            # Both inequalities are closed for a high, open for a reset.
            if high:
                x,y,r,s=U[i],U[i+1],rise,fall
            else:
                x,y,r,s=-L[i],-L[i+1],fall,rise
            if (need is not None and r<=need) or x+r<a or y+s<a:break
            if not high and (x+r<=a or y+s<=a):break
            left=0 if x>=a else F(a-x,r)
            right=1 if y>=a else 1-F(a-y,s)
            if left>right or (not high and left==right):break
            if need is not None:
                if r*right<=need:break
                if r*left<need:left=F(need,r)
            M+=int(high)
            high=not high
            need=2*a+s*left
        if need is not None:
            need-=rise if high else fall
    return m,M
