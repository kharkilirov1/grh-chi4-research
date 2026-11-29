"""Diagnostic only: continuous moment-ratio symbol, regularized at zero.

No zero-location assumption.  Results are exploratory, not interval certificates.
"""
from pathlib import Path
from functools import lru_cache
import json
import mpmath as mp

mp.mp.dps = 45
RHO = mp.mpf('.2')
J = 32

@lru_cache(maxsize=None)
def kernel(u):
    x = mp.exp(2*u)
    return 2*mp.exp(mp.mpf('1.5')*u)*sum(
        (-1)**j*(2*j+1)*mp.exp(-mp.pi/4*(2*j+1)**2*x)
        for j in range(12))

coefs = mp.taylor(kernel, 0, 2*J)
coefs = coefs[::2]

@lru_cache(maxsize=None)
def moment(p):
    near = sum(c*RHO**(2*p+2*j+1)/(2*p+2*j+1)
               for j,c in enumerate(coefs))
    far = mp.quad(lambda u: mp.exp(2*p*mp.log(u))*kernel(u),
                  [RHO,mp.mpf('.5'),1,mp.mpf('1.5'),2,3])
    return near+far

def symbol(p):
    return (4*p-2)*moment(p-1)/moment(p)

results = []
for x in [0,mp.mpf('.25'),mp.mpf('.75'),1,2,5,
          mp.mpf('-.25'),mp.mpf('-.75'),mp.mpf('-1.25'),
          mp.mpf('-1.75'),mp.mpf('-2.25'),mp.mpf('-3.25'),mp.mpf('-5.25')]:
    for y in [mp.mpf('.1'),mp.mpf('.5'),1,2,4,8,12,20,30]:
        z=mp.mpc(x,y)
        value=symbol(z)
        entry={'z_re':str(x),'z_im':str(y),
               'phi_re':str(mp.re(value)),'phi_im':str(mp.im(value))}
        results.append(entry)
        print('z',str(z),'Im phi',mp.nstr(mp.im(value),16),flush=True)
        if mp.im(value)<0:
            print('PICK SIGN FAILURE',json.dumps(entry),flush=True)
Path(__file__).with_name('pick_probe_results.json').write_text(json.dumps({
    'rigorous':False,'precision':mp.mp.dps,'rho':str(RHO),'even_taylor_terms':J+1,
    'results':results},indent=2)+'\n')
