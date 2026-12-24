import sys,csv,subprocess
import numpy as np
sys.path[:0]=['tmp','../phase106','../phase107']
from queue108 import maximum,least
from evaluate import save,counts

def upper(u,p,q):
    P=np.r_[np.longdouble(0),np.cumsum(p,dtype=np.longdouble)]
    Q=np.r_[np.longdouble(0),np.cumsum(q,dtype=np.longdouble)]
    return np.minimum(u,np.minimum(P+np.minimum.accumulate(u-P),
                         np.minimum.accumulate((u+Q)[::-1])[::-1]-Q))

def refine(l,u,p,q):
    L=-upper(-l,q,p)
    U=upper(u,p,q)
    assert np.max(L-U)<1e-12
    total=p+q
    def split(d):
        return np.clip(np.divide(d,total,out=np.zeros_like(L[1:]),where=total>0),0,1)
    a=split(L[:-1]-L[1:]+p)
    b=split(U[1:]-U[:-1]+q)
    s=np.stack([np.zeros_like(a),np.minimum(a,b),np.maximum(a,b),np.ones_like(a)],axis=1)
    dt=np.diff(s)
    mask=dt>0
    t=s[:,:-1]
    lo=np.maximum(L[:-1,None]-q[:,None]*t,L[1:,None]-p[:,None]*(1-t))
    hi=np.minimum(U[:-1,None]+p[:,None]*t,U[1:,None]+q[:,None]*(1-t))
    return np.r_[lo[mask],L[-1]],np.r_[hi[mask],U[-1]],(dt*p[:,None])[mask],(dt*q[:,None])[mask]

def spectrum(l,u,p,q,a=.005):
    L,U,P,Q=refine(l,u,p,q)
    t=np.arange(len(L),dtype=np.longdouble)
    return least(t,L,U,a),maximum(t,L,U,a,P,Q)

def trial(c,old):
    data=' '.join(['32','F',*list(c.values())[1:],'8','1','.38','1'])
    z=subprocess.run(['./run'],cwd='tmp',input=data,text=True,capture_output=True)
    if z.returncode:raise RuntimeError((c,z.stderr[-200:]))
    v=np.fromfile('tmp/steps.bin').reshape(-1,20).T
    x,y=v[:2];low,high=v[-2:]
    assert len(y)==int(z.stderr.split()[-1]) and np.array_equal(x[1:],y[:-1])
    assert np.isfinite(v).all()
    for j,b in enumerate([10,12,14,'C']):
        l,u,d,e=v[2+j*4:6+j*4]
        margin=min(np.min(low-d),np.min(e-high))
        assert margin>=0 and np.all((l<=y)&(y<=u)),(c,b,margin)
        l,u=np.r_[x[0],l],np.r_[x[0],u]
        p=np.maximum(e,0);q=np.maximum(-d,0);r=np.maximum(p,q)
        old_p=np.maximum(u[1:]-l[:-1],0)
        old_q=np.maximum(u[:-1]-l[1:],0)
        old_r=np.maximum(old_p,old_q)
        def fail(P,Q):return np.maximum(high-P,-low-Q)
        bad=fail(old_p,old_q)
        sym=fail(old_r,old_r)
        prev=old[c['id'],str(b)]
        assert prev['steps']==str(len(x)) and abs(float(prev['width'])-max(u-l))<1e-14
        D=spectrum(l,u,p,q)
        S=spectrum(l,u,r,r)
        assert D==spectrum(l[::-1],u[::-1],q[::-1],p[::-1])
        assert S==spectrum(l[::-1],u[::-1],r[::-1],r[::-1])
        assert S[0]<=D[0]<=D[1]<=S[1]
        m=int(np.argmax(bad))
        yield dict(case=c['id'],b=b,steps=len(x),margin=margin,old_D_fail=sum(bad>1e-12),
                   old_S_fail=sum(sym>1e-12),max_excess=bad[m],step=m,old_p=old_p[m],old_q=old_q[m],
                   sample_min=low[m],sample_max=high[m],new_min=d[m],new_max=e[m],
                   monotone=int(sum((d>=0)|(e<=0))),Smin=S[0],Smax=S[1],Dmin=D[0],Dmax=D[1],
                   PLobserved=prev['observed'])

if __name__=='__main__':
    old={(z['case'],z['bits']):z for z in csv.DictReader(open('../phase108/records.csv'))}
    old.update({(z['case'],'C'):dict(steps=z['steps'],width=z['max_width'],observed=z['clusters']) for z in csv.DictReader(open('../phase107/results.csv')) if z['mode']=='C'})
    rows=[]
    for name in ('cases','stress_cases','historical'):
        for c in csv.DictReader(open('../phase107/'+name+'.csv')):
            rows.extend(trial(c,old))
            save('records',rows)
    stats=[]
    for g in 'VWS':
        for b in [10,12,14,'C']:
            z=[x for x in rows if x['case'][0]==g and x['b']==b]
            def width(x,m):return x[m+'max']-x[m+'min']
            row=dict(group=g,b=b,records=len(z),
                **{k:sum(x[k] for x in z) for k in ['steps','old_D_fail','old_S_fail','monotone']},
                S=sum(width(x,'S')==0 for x in z),D=sum(width(x,'D')==0 for x in z),
                shrink=sum(width(x,'D')<width(x,'S') for x in z))
            stats.append(row)
            print(*row.values())
    save('summary',stats)
