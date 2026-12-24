import sys
sys.path[:0]=['../phase113','../phase112','../phase111']
# Use this workspace's library, not any existing binary from earlier phases.
from pathlib import Path
source=Path('../phase113/adaptive.py').read_text().replace("root/'tmp/filter.so'","Path('tmp/filter.so').resolve()")
from types import ModuleType
ad=ModuleType('local_adaptive')
ad.__file__=str(Path('../phase113/adaptive.py').resolve())
exec(source,ad.__dict__)
import legacy
from bench import prepare,readtrace,save,csv,np,sig,validate
from evaluate import counts
from dyadic import project, regression, exact_spectrum
def main():
    regression()
    anchors=[]
    ref={(r['case'],int(r['b']),r['mode']):r for r in csv.DictReader(open('../phase113/results.csv'))}
    cases=[c for file in ['cases','stress_cases','local'] for c in csv.DictReader(open('../phase111/'+file+'.csv'))]
    rows=[]
    for b in (12,10):
        for c in cases:
            raw=readtrace(c,b)
            k,B=float(c['K']),float(c['B'])
            validate(raw,k,B)
            z=np.r_[sig(*raw[0,:2],k,B),raw[:,-1]]
            assert not (z==0).any()
            for mode in ('base','full'):
                l,u,p,q=prepare(raw,k,B,mode)
                r=np.maximum(p,q)
                D=ad.adaptive_spectrum(l,u,p,q)
                S=ad.adaptive_spectrum(l,u,r,r)
                assert S==ad.adaptive_spectrum(l[::-1],u[::-1],r[::-1],r[::-1])
                if mode=='full':
                    reduced=project(l,u,p,q)
                    assert exact_spectrum(*reduced)==D
                    kept=len(reduced[2])-len(raw)
                else: kept=0
                stride=2 if mode=='full' else 1
                obs=sig(raw[:,0],raw[:,1],k,B)
                assert np.all(l[:-1:stride]<=obs) and np.all(obs<=u[:-1:stride])
                l[:-1:stride]=u[:-1:stride]=obs
                ds=ad.adaptive_spectrum(l,u,p,q)
                ss=ad.adaptive_spectrum(l,u,r,r)
                assert S[0]<=ss[0]<=ds[0]<=ds[1]<=ss[1]<=S[1]
                assert D[0]<=ds[0]<=ds[1]<=D[1]
                l[-1]=u[-1]=raw[-1,-1]
                if mode=='full':
                    A,Q,ba,bq,ca,cq=raw[:,:6].T
                    mid=sig(A+.375*ba+.125*ca,Q+.375*bq+.125*cq,k,B)
                    assert np.all(l[1::2]<=mid) and np.all(mid<=u[1::2])
                    l[1::2]=u[1::2]=mid
                replay=ad.adaptive_spectrum(l,u,p,q)
                assert ds[0]<=replay[0]<=replay[1]<=ds[1]
                anchors.append(dict(case=c['id'],b=b,mode=mode,kept=kept,Smin=ss[0],Smax=ss[1],Dmin=ds[0],Dmax=ds[1],replay_min=replay[0],replay_max=replay[1]))
                prev=ref[c['id'],b,mode]
                assert D==(int(prev['minimum']),int(prev['maximum']))
                assert S[0]<=D[0]<=D[1]<=S[1]
                rows.append(dict(case=c['id'],b=b,mode=mode,steps=len(raw),zero=int(sum(z[:-1]*z[1:]<0)),linear=counts(z,z)[0],Smin=S[0],Smax=S[1],Dmin=D[0],Dmax=D[1]))
    save('controls',rows)
    save('anchors',anchors)
    for b in (12,10):
        for mode in ('base','full'):
            v=[r for r in rows if r['b']==b and r['mode']==mode]
            print(b,mode,sum(x['Smin']==x['Smax'] for x in v),sum(x['Dmin']==x['Dmax'] for x in v),sum((x['Smin'],x['Smax'])!=(x['Dmin'],x['Dmax']) for x in v))
if __name__=='__main__':main()
