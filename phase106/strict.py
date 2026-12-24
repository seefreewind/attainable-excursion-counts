"""Exact rational queue on the knot index axis. Uses encoded binary inputs."""
from fractions import Fraction
from itertools import accumulate
from bisect import bisect_right
def exact_max(l,u,a,rise,fall):
    F=lambda x:Fraction(float(x))
    a=F(a)
    def parts(x,strict):
        result=[]
        for i in range(len(x)-1):
            v,w=F(x[i]),F(x[i+1])
            if max(v,w)<a or (strict and max(v,w)==a):continue
            left=i+(a-v)/(w-v) if v<a else i
            right=i+(a-v)/(w-v) if w<a else i+1
            result.append((left,right))
        return result
    win=[parts([-v for v in l],True),parts(u,False)]
    if not win[1]:return 0
    acc=[list(accumulate(map(F,z),initial=Fraction(0))) for z in (fall,rise)]
    def at(R,t):
        j=int(t)
        if j==t:return R[j]
        return R[j]+(t-j)*(R[j+1]-R[j])
    b=win[1][0][0];i=[0,0];side=0;n=1
    while True:
        R=acc[side];s=win[side];c=at(R,b)+2*a
        while i[side]<len(s) and at(R,s[i[side]][1])<=c:i[side]+=1
        if i[side]==len(s):return n
        lft=s[i[side]][0]
        j=bisect_right(R,c)-1
        b=max(lft,j+(c-R[j])/(R[j+1]-R[j]))
        n+=side;side=1-side
