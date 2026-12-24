"""Adaptive count spectrum. Only native binary64 vectors take the fast path."""
import ctypes as ct
import sys
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'phase112'))
from exact import exact_spectrum

lib=ct.CDLL(str(root/'tmp/filter.so'))
lib.solve.argtypes=[ct.c_int]+[ct.c_void_p]*4+[ct.c_double,ct.c_int,ct.POINTER(ct.c_int64)]
lib.solve.restype=ct.c_int

def adaptive_spectrum(l,u,p,q,a=.005,*,report=False):
    args=(l,u,p,q)
    route=[]
    if type(a) in (float,np.float64) and all(type(x) is np.ndarray and x.ndim==1 and x.dtype==np.float64 for x in args):
        n=len(p)
        if len(l)!=n+1 or len(u)!=n+1 or len(q)!=n:raise ValueError('input lengths')
        arrays=[np.require(x,requirements=['A','C']) for x in args]
        ptrs=[x.ctypes.data for x in arrays]
        out=(ct.c_int64*2)()
        if n<2**31-1:
            for bits in (96,116):
                status=lib.solve(n,*ptrs,a,bits,out)
                if status==3:raise ValueError('infeasible')
                if not status:
                    result=tuple(out)
                    route.append(str(bits))
                    return (result,'/'.join(route)) if report else result
                route.append({1:'range',2:'tie',4:'work'}[status])
                if status==4:break
    result=exact_spectrum(*args,a)
    return (result,'/'.join(route+['rational'])) if report else result
