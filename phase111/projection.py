"""Post-primary comparison: eliminate inactive midpoints exactly."""
import itertools
from bench import inputs,readtrace,prepare,save,csv,np,spectrum,clock

def reduce_boxes(l,u,p,q,keep):
    # Input is fully split. p,q already contain half budgets.
    assert np.array_equal(p[::2],p[1::2]) and np.array_equal(q[::2],q[1::2])
    left=l[::2].copy();right=u[::2].copy()
    lo=l[1::2];hi=u[1::2]
    left[:-1]=np.maximum(left[:-1],lo-p[::2])
    left[1:]=np.maximum(left[1:],lo-q[::2])
    right[:-1]=np.minimum(right[:-1],hi+q[::2])
    right[1:]=np.minimum(right[1:],hi+p[::2])
    assert np.all(left<=right)
    idx=np.flatnonzero(keep)
    def join(x):
        y=x[::2].copy()*2
        y[idx]=x[::2][idx]
        return np.insert(y,idx,y[idx])
    return np.insert(left,idx+1,lo[idx]),np.insert(right,idx+1,hi[idx]),join(p),join(q)

def projected(raw,k,B):
    l,u,p,q=prepare(raw,k,B,'full')
    lo=l[:-1:2]-2*q[::2];hi=u[:-1:2]+2*p[::2]
    keep=((lo<=-.005)&(hi>=-.005))|((lo<=.005)&(hi>=.005))
    return reduce_boxes(l,u,p,q,keep)

def sample(c,b,old):
    k,B=float(c['K']),float(c['B'])
    raw=readtrace(c,b)
    def count(m):
        return spectrum(*(projected(raw,k,B) if m=='project' else prepare(raw,k,B,m)))
    ans={m:count(m) for m in ('project','band','full')}
    assert ans['project']==ans['full']
    for m in ('full','band'):
        assert ans[m]==tuple(int(old[m+'_'+side]) for side in ('min','max'))
    l,u,p,q=projected(raw,k,B)
    assert len(p)==len(raw)+int(old['selected'])
    assert spectrum(l[::-1],u[::-1],q[::-1],p[::-1])==ans['full']
    times={m:[] for m in ans}
    for order in itertools.permutations(ans):
        for m in order:
            t=clock();z=count(m);times[m].append(1000*(clock()-t))
            assert z==ans[m]
    return dict(case=c['id'],b=b,minimum=ans['project'][0],maximum=ans['project'][1],
                **{m+'_ms':np.median(v) for m,v in times.items()})

if __name__=='__main__':
    old={(r['case'],int(r['b'])):r for r in csv.DictReader(open('results.csv'))}
    assert len(old)==96
    z=[sample(c,b,old[c['id'],b]) for b in (12,10) for c in inputs()]
    save('projected',z)
