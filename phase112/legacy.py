from pathlib import Path
import sys
sys.path[:0]=['tmp','../phase106','../phase107','../phase109']
d=Path('../phase106/direction.py').read_text()
Path('tmp/queue108.py').write_text('import numpy as np\n'+d[d.index('def ranges'):d.index('def ramp_check')])
from study import spectrum,np
def fixed(x,p,q,a):
    v=np.array([x,x],float)
    return spectrum(v,v,np.array([float(p)]),np.array([float(q)]),float(a))
