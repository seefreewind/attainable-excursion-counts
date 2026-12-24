"""Threshold cuts (supremum, attained) for at least j excursions on fixed samples."""
from fractions import Fraction as F
from math import lcm

def ratio(x):
    # Fraction(np.int64(...)) can preserve a fixed-width numerator.
    a,b=x.as_integer_ratio() if hasattr(x,'as_integer_ratio') else F(x).as_integer_ratio()
    return int(a),int(b)

EMPTY=(F(0),False)

def local(x,y,p,q,n):
    # Integer units shared across this gap. V=W/D is the variation budget.
    if min(p,q)<0 or not -q<=y-x<=p:raise ValueError('infeasible gap')
    D=p+q or 1
    W=2*p*q+(p-q)*(y-x)
    X,Y=D*x,D*y
    def cap(s,k):
        if k==1:
            t=F(W+s*(X+Y),2*D)
            return (t,s==1) if t>0 else EMPTY
        z=s if k%2 else -s
        best=None
        for u in (-1,1):
            for v in (-1,1):
                slope=2*(k-1)-u*s-v*z
                eps=k-1+u*(s<0)+v*(z<0)
                slack=W-u*X-v*Y
                if slack<0 or (slack==0 and (slope or eps)):return EMPTY
                if slope:
                    val=(F(slack,D*slope),eps==0)
                    best=val if best is None else min(best,val)
        return best
    blocks=[]
    for s in (1,-1):
        a=[]
        for k in range(1,n+1):
            t=cap(s,k)
            if t==EMPTY:break
            a.append(t)
        blocks.append(a)
    return blocks

def thresholds(samples,rise,fall,m):
    if m<1 or not len(rise) or len(samples)!=len(rise)+1 or len(fall)!=len(rise):
        raise ValueError('require positive count and at least one gap')
    n=2*m-1
    dp=[EMPTY]*(n+1)
    for args in zip(samples,samples[1:],rise,fall):
        vals=[ratio(a) for a in args]
        unit=lcm(*(d for _,d in vals))
        blocks=local(*(a*(unit//d) for a,d in vals),n)
        nxt=dp.copy()
        for i in range(n):
            if i and dp[i]==EMPTY:break
            for k,(v,closed) in enumerate(blocks[i%2][:n-i],1):
                candidate=(v/unit,closed)
                if i:candidate=min(candidate,dp[i])
                nxt[i+k]=max(nxt[i+k],candidate)
        dp=nxt
    return dp[1::2]
