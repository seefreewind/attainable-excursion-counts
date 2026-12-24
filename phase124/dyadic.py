"""Eliminate midpoints on exact common integer units of supplied half steps."""
from exact import scale, exact_spectrum

def project(l,u,p,q,a=.005):
    L,U,P,Q,(a,)=scale((l,u,p,q,[a]))
    if (a<=0 or len(P)%2 or len(P)!=len(Q) or len(L)!=len(U)
        or len(L)!=len(P)+1 or P[::2]!=P[1::2] or Q[::2]!=Q[1::2]
        or any(x<0 for x in P+Q) or any(x>y for x,y in zip(L,U))):
        raise ValueError('invalid half steps')
    lo,hi,r,s=[L[0]],[U[0]],[],[]
    for i in range(0,len(P),2):
        h,k=P[i],Q[i]
        x,y=L[i]-2*k,U[i]+2*h
        c,d=L[i+1],U[i+1]
        v,w=L[i+2],U[i+2]
        if x<=-a<=y or x<=a<=y:
            lo.append(c);hi.append(d);r.append(h);s.append(k)
        else:
            lo[-1]=max(lo[-1],c-h);hi[-1]=min(hi[-1],d+k)
            v,w=max(v,c-k),min(w,d+h)
            h*=2;k*=2
        lo.append(v);hi.append(w);r.append(h);s.append(k)
    return lo,hi,r,s,a

def regression():
    e=2.**-52
    d,x=1+e,1+2*e
    args=([1,0,d,d,d],[2,2,x,d,d],[0]*4,[.5-e]*2+[e/2]*2,2)
    assert exact_spectrum(*args)==exact_spectrum(*project(*args))==(0,0)
    assert d+e/2==x
    assert exact_spectrum([1,0,d,d],[2,2,d+e/2,d],[0]*3,[.5-e,.5-e,e],2)==(0,1)
