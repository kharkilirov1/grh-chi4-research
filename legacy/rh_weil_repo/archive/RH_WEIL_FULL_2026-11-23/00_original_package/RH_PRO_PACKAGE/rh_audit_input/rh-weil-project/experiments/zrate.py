import mpmath
import rh_weil_prolate_hp as E
G1=mpmath.mpf("14.134725141734693790457251983562470270784257115699")
def err(c,band,dps):
    mpmath.mp.dps=dps
    d=E.assemble(c,band,dps); xi,poles=d["xi"],d["poles"]
    g=lambda z: sum(xi[n]/(z-poles[n]) for n in range(len(xi)))
    return abs(mpmath.findroot(g, mpmath.mpf("14.1347"))-G1)
import math
data={}
for c in [5,6,7,8,9]:
    e=err(c,40,55); data[c]=float(mpmath.log10(e))
    print(f"c={c}: log10|err| = {data[c]:.3f}")
# fit slope for d=1 (vs c) and d=5 (vs c^{1/5})
import numpy as np
cs=np.array(sorted(data)); ys=np.array([data[c] for c in cs])
for d in [1,2,5]:
    x=cs**(1.0/d); A=np.vstack([x,np.ones_like(x)]).T
    sl,ic=np.linalg.lstsq(A,ys,rcond=None)[0]
    resid=np.sqrt(np.mean((ys-(sl*x+ic))**2))
    print(f" d={d}: slope={sl:.3f} dex per c^(1/{d}), rms_resid={resid:.3f} dex")
