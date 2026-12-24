import csv,platform,time,subprocess
from adaptive import adaptive_spectrum,exact_spectrum,sys,np,root
import legacy
sys.path.append('../phase111')
from bench import prepare,readtrace,save
from projection import projected
from study import spectrum as legacy_spectrum

def benchmark():
    cases=[c for name in ['cases','stress_cases','local'] for c in csv.DictReader(open('../phase111/'+name+'.csv'))]
    refs={(v['case'],int(v['b']),v['mode']):(int(v['minimum']),int(v['maximum'])) for v in csv.DictReader(open('../phase112/replay.csv'))}
    rows=[]
    for b in (12,10):
        for c in cases:
            args=(readtrace(c,b),float(c['K']),float(c['B']))
            for mode in ('base','band','full','project'):
                data=projected(*args) if mode=='project' else prepare(*args,mode)
                l,u,p,q=data
                ref=refs[c['id'],b,mode]
                z,path=adaptive_spectrum(*data,report=True)
                assert z==ref==adaptive_spectrum(l[::-1],u[::-1],q[::-1],p[::-1]),(c,b,mode,z,ref)
                def measure(f,n):
                    t=[]
                    for _ in range(n):
                        start=time.perf_counter_ns()
                        result=f(*data)
                        t.append((time.perf_counter_ns()-start)*1.e-6)
                        assert result==ref,(c,b,mode,result,ref)
                    return np.median(t)
                adaptive=measure(adaptive_spectrum,5)
                old=measure(legacy_spectrum,1)
                exact=measure(exact_spectrum,1)
                rows.append(dict(case=c['id'],b=b,mode=mode,steps=len(p),minimum=z[0],maximum=z[1],
                    path=path,adaptive_ms=adaptive,reference_ms=exact,legacy_ms=old,ratio=exact/adaptive))
            save('results',rows)
    assert len(rows)==len(refs)==384

if __name__=='__main__':
    (root/'runtime.txt').write_text(str((platform.platform(),sys.version,np.__version__,subprocess.check_output(['c++','--version'],text=True))))
    benchmark()
