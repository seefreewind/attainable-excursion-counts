from pathlib import Path
import os,sys,numpy as np
p=Path(__file__).resolve().parent
old=Path(os.environ.get('DIRECTION_DATA',p.parent/'phase104'))
sys.path.insert(0,str(old))
from replay import rows,save
from clusters import envelopes

def ranges(t,x,b,strict=False):
    edges=np.flatnonzero(np.diff(x>b if strict else x>=b,prepend=False,append=False))
    def root(j):
        if x[j]==b:return t[j]
        if x[j+1]==b:return t[j+1]
        return t[j]+(t[j+1]-t[j])*((b-x[j])/(x[j+1]-x[j]))
    return [(root(i-1) if i else t[0],root(j-1) if j<len(t) else t[-1]) for i,j in edges.reshape(-1,2)]

def least(t,l,u,a):
    high=ranges(t,l,a);i=n=0
    for left,right in ranges(t,u,-a):
        while i<len(high) and high[i][1]<left:i+=1
        n+=int(i<len(high) and high[i][0]<=right)
    return n

def value(t,R,x):
    i=t.searchsorted(x)
    if i==0 or t[i]==x:return R[i]
    return R[i-1]+(R[i]-R[i-1])*((x-t[i-1])/(t[i]-t[i-1]))

def maximum(t,l,u,a,rise,fall):
    # The two envelopes must already satisfy the increment constraints.
    # Common monotone reparametrization prevents loss of resolution on short steps.
    from strict import exact_max
    t=np.arange(len(t),dtype=np.longdouble)
    high=ranges(t,u,a)
    if not high:return 0
    low=ranges(t,-l,a,True)
    b=high[0][0];count=1;side=0
    lists=(low,high);idx=[0,0]
    clocks=[np.r_[np.longdouble(0),np.cumsum(w,dtype=np.longdouble)] for w in (fall,rise)]
    while True:
        R=clocks[side];target=value(t,R,b)+2*a
        windows=lists[side]
        tol=1e-12*(1+abs(target))
        while idx[side]<len(windows):
            endval=value(t,R,windows[idx[side]][1])
            if abs(endval-target)<=tol:return exact_max(l,u,a,rise,fall)
            if endval>target:break
            idx[side]+=1
        if idx[side]==len(windows):return count
        left,right=windows[idx[side]]
        if value(t,R,left)>target:nxt=left
        else:
            j=R.searchsorted(target,side='right')
            if min(target-R[j-1],R[j]-target)<=tol:
                return exact_max(l,u,a,rise,fall)
            nxt=t[j-1]+(t[j]-t[j-1])*((target-R[j-1])/(R[j]-R[j-1]))
        assert nxt>b and nxt<=right
        b=nxt;count+=side;side=1-side

def ramp_check(z,T):
    t,x=z.T;positive=negative=0.
    for cycle in range(3):
        for start,length,polarity in [(.1,.25,1),(.35,.55,-1)]:
            for phase,sign in [(start,polarity),(start+length*5/6,-polarity)]:
                lo=(cycle+phase)*T;hi=lo+length*T/6
                a,b=t.searchsorted([lo,hi])
                w=np.diff(np.r_[np.interp(lo,t,x),x[a:b],np.interp(hi,t,x)])*sign
                positive+=np.maximum(w,0).sum()
                negative+=np.maximum(-w,0).sum()
    return dict(sameForbidden=negative,oppositeForbidden=positive)
def run():
    out=[];checks={}
    series={(d['id'],d['model']):int(d['count']) for d in rows(old/'stats.csv') if d['a']=='0.005'}
    for r in rows(p.parent/'phase105/local.csv'):
        k=r['id'];m,n=r['pair'].split('-')
        x,y=[np.load(old/'tmp'/(k+label+'.npy')) for label in (m,n)]
        T=x[-1,0]/3
        for label,z in ((m,x),(n,y)):
            if (k,label) not in checks:checks[k,label]=dict(id=k,model=label,**ramp_check(z,T))
        t,l,u=envelopes(x,y)
        v,w=[np.diff(np.interp(t,*z.T)) for z in (x,y)]
        sym=np.maximum(abs(v),abs(w));up=np.maximum(0,np.maximum(v,w));down=np.maximum(0,np.maximum(-v,-w))
        a=.005
        mn=least(t,l,u,a)
        M=maximum(t,l,u,a,sym,sym)
        S=maximum(t,l,u,a,np.where(up>0,sym,0),np.where(down>0,sym,0))
        D=maximum(t,l,u,a,up,down)
        assert (mn,M)==(int(r['lower']),int(r['upper'])),(k,m,n,mn,M,r)
        c,d=series[k,m],series[k,n]
        assert mn<=min(c,d)<=max(c,d)<=D<=S<=M
        out.append(dict(id=k,pair=r['pair'],first=c,second=d,lower=mn,symmetric=M,sign=S,directed=D,oldWidth=M-mn,signWidth=S-mn,newWidth=D-mn,
            same=sum(checks[k,j]['sameForbidden'] for j in (m,n)),opposite=sum(checks[k,j]['oppositeForbidden'] for j in (m,n))))
        if len(out)%16==0:print(len(out),flush=True)
    save('pairs.csv',out);save('ramps.csv',list(checks.values()))
    totals=[]
    for f in 'ZS':
        for pair in sorted(set(x['pair'] for x in out)):
            g=[x for x in out if x['id'][0]==f and x['pair']==pair]
            b=[x for x in g if x['oldWidth']]
            totals.append(dict(group=f,pair=pair,n=len(g),previouslyAmbiguous=len(b),differentCounts=sum(x['first']!=x['second'] for x in g),
            signResolved=sum(x['signWidth']==0 for x in b),directedResolved=sum(x['newWidth']==0 for x in b),
            newUnique=sum(x['newWidth']==0 for x in g),maxWidth=max(x['newWidth'] for x in g),
            **{k:np.median([x[k] for x in b]) if b else '' for k in ['oldWidth','signWidth','newWidth']}))
    save('summary.csv',totals)
if __name__=='__main__':run()
